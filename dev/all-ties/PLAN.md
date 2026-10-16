# Plan: report all (near-)tied alignments in `bwa mem` (`-J`)

Status: APPROVED 2026-10-16. Implement in a fresh session.
Proposed branch: `all-ties` (the user creates/approves it; do not work on `master`, never push).

## Goal

Today `bwa mem` writes one primary per read; equal-score alternatives appear only in `XA`
(and only when <=5 of them). Add an option that writes every hit whose score is within a
margin of its group's best hit as a **separate secondary record (flag 0x100)**, tagged so
ties can be told apart from ordinary secondaries.

Without `-J`, output must stay **byte-identical** to the unmodified binary (except `@PG`).

## Agreed user-facing behaviour

- `-J INT[,INT]` = `margin[,cap]`.
  - margin >= 0: a secondary is *tied* if `group_best_score - its_score <= margin`. `-J 0` = exact ties.
  - cap: max records written per tie group, primary included. Default 0 = unlimited
    (`-c`, default 500, already bounds it).
- Tied secondaries are written as normal secondary records: flag 0x100, MAPQ 0, `SEQ`/`QUAL` `*`
  (existing `-a` behaviour), no `XS`.
- New tags, written only when `-J` is on, on every non-ALT record that heads or belongs to a tie group:
  - `XJ:i:N`: number of hits in the group within the margin, primary included, counted
    **before** the cap (so `XJ` > number of records written means the cap truncated). A unique hit has `XJ:i:1`.
  - `XD:i:d`: score of the group's reported primary minus this record's `AS`. It is 0 on the primary.
    In paired-end (paired branch) it can be **negative**; see Step 3.
- Ordinary (non-tied) secondaries are **not** written, unless `-a` is also given. With `-a -J`,
  every secondary is written and only tied ones carry `XJ`/`XD`. `-J` no longer means "`-J` overrides `-a`".
- `XA` is not generated when `-J` is on (same as `-a`).
- Chimeric reads: each primary/supplementary part is its own group with its own `XJ`.
- Paired-end = "Option A": each end reports its own ties; all of an end's records use the
  other end's reported primary as mate. Pair-level ties are out of scope.
- ALT contigs: tie logic covers primary-assembly hits only. ALT records are emitted exactly as today, without tags.
- User clarified: no switch to clear 0x100 on ties ("turn off secondary" = ordinary secondaries
  stay off, which is the default). Downstream, users select ties with e.g. `samtools view -e '[XJ]>1'`.

## Code facts the implementer needs

- `mem_mark_primary_se` (`bwamem.c:547`) sorts hits by score (then hash) and sets
  `a[i].secondary` = index of the primary that shadows hit `i` (query overlap >= `mask_level`).
  Parents in `secondary` are always primaries (the `z` list in `mem_mark_primary_se_core`), so in
  SE the parent is the best of its group. ALT secondaries get `secondary = INT_MAX`. `secondary_all` is the
  XA-oriented grouping; without ALT hits it equals `secondary` (`bwamem.c:580`).
- `mem_reg2sam` (`bwamem.c:1033`) is the SE/unpaired writer. The filter is at lines 1048-1050, and XA is generated at 1041.
- `mem_reg2aln` (`bwamem.c:1120ff`) memsets the `mem_aln_t`; it sets 0x100 and MAPQ 0 only when `ar->secondary >= 0`.
- `mem_aln2sam` (`bwamem.c:851`) writes tags at about lines 931-970 (`NM MD MC MQ AS XS RG SA pa XA ...`).
- `mem_sam_pe` (`bwamem_pair.c:276`): the paired branch (311-394) writes only `h[i]` (plus ALT `g[i]`) via the
  fixed array `aa[2][2]`. The `no_pairing` branch calls `mem_reg2sam`, so Step 2 covers it automatically.
  In the paired branch the chosen hit `z[i]` may have been an SE secondary: line 336 sets its
  `secondary = -2`, and lines 350-359 re-root `secondary_all` so that the old parent and its group point to
  `z[i]` (only when the parent is non-ALT, `k < n_pri`).
- `mem_opt_t` is `calloc`ed in `mem_opt_init` (`bwamem.c:77`), so new fields appended at the end default to 0.
- Free getopt letter: `J` (`fastmap.c:159`). Free flag bit: `0x4000` (`bwamem.h:50` is `0x2000`).
- Existing tags: bwa mem does not use `XJ` or `XD`.

## Steps

### Step 1: option, flag, struct fields (Sonnet)
- `bwamem.h`:
  - `#define MEM_F_TIES 0x4000`.
  - Append `int tie_margin, max_tie_hits;` to `mem_opt_t`.
  - Append `int n_tie, tie_diff;` to `mem_aln_t`, with a comment: `n_tie` is 0 when there is no tie info, so nothing is printed.
- `fastmap.c`:
  - Add `J:` to the getopt string. Parse `INT[,INT]` like `-h` (strtol): margin, optional cap.
  - Set `MEM_F_TIES`. Reject a negative margin or cap with an error.
  - Help line next to `-a`, e.g.
    `-J INT[,INT]  output secondary hits scoring within INT of the best as tied (tags XJ/XD); 2nd INT caps records per hit [0=no cap]; consider raising -c for repeats`
- `mem_aln2sam`: right after the `XS` line, add
  `if (p->n_tie > 0) { kputsn("\tXJ:i:",6,str); kputw(p->n_tie,str); kputsn("\tXD:i:",6,str); kputw(p->tie_diff,str); }`.
  This must print nothing when `n_tie == 0`, which keeps legacy output identical.

### Step 2: SE / unpaired writer `mem_reg2sam` (Sonnet)
When `opt->flag & MEM_F_TIES`:
- Skip `mem_gen_alt`: change the condition to `!(opt->flag & (MEM_F_ALL|MEM_F_TIES))`.
- Pre-pass over `a->a[0..n)`. Define `is_tie(p)`: `!p->is_alt && 0 <= p->secondary < INT_MAX &&
  p->score >= opt->T && p->score >= a[p->secondary].score * opt->drop_ratio &&
  a[p->secondary].score - p->score <= opt->tie_margin`.
  - `cnt[r]` = 1 + the number of tied hits whose parent is `r`, for each non-ALT primary `r` (`secondary < 0`) with `score >= T`.
  - Use calloc'd `int` arrays of size `n` for `cnt` and the per-group emitted counter. Free them at the end.
- Main loop. Replace the filter at lines 1049-1050 so that a non-ALT secondary is emitted iff
  `MEM_F_ALL` (old rules, including the drop_ratio line) OR (`is_tie(p)` AND `emitted[parent] < cap`, or `cap == 0`).
  - The primary itself counts toward the cap: the group starts with `emitted = 1`.
  - Hits are in score order, so the cap keeps the best ones.
  - ALT hits behave exactly as before.
- Tags:
  - On primaries/supplementaries (non-ALT, `secondary < 0`): `q->n_tie = cnt[k]`, `q->tie_diff = 0`.
  - On tied secondaries: `q->n_tie = cnt[parent]`, `q->tie_diff = a[parent].score - p->score`.
  - Non-tied secondaries written because of `-a`: no tags.
- Everything else is unchanged: supplementary flag logic, mapq capping, `q->sub = -1` for secondaries.
- Without `MEM_F_TIES` the function must behave exactly as before. Keep the new code under `if`s.

### Step 3: paired branch of `mem_sam_pe` (Opus; index re-rooting is subtle)
When `MEM_F_TIES` is set:
- Skip XA (line 360): change the condition to `!(opt->flag & (MEM_F_ALL|MEM_F_TIES))`.
- Replace the fixed `aa[2][2]` with a growable `kvec_t(mem_aln_t)` per end, or a sized malloc. Order the records as:
  `h[i]`, then ALT `g[i]` if present, then the tied secondaries.
- The tie group of end `i` (after the re-rooting at 350-359) is `{ j != z[i] : a[i].a[j].secondary_all == z[i], !is_alt, score >= T }`.
  Because of the re-rooting, this includes the old SE parent when `z[i]` was a secondary.
  - Tied iff `a[i].a[z[i]].score - a[i].a[j].score <= margin`. This is a one-sided margin, so members scoring
    **higher** than `z[i]` are always included: the pairing picked a lower-scoring hit consistent with the mate.
  - `XJ` = 1 + number of tied members (uncapped). The cap applies to emitted records as in Step 2.
  - `XD = a[z].score - a[j].score`, which is negative for those higher-scoring members. Document this in the help/changelog.
  - With `-a -J`: also emit non-tied group members, untagged.
- For each emitted member: `t = mem_reg2aln(...)`, then **force** `t.flag |= 0x100 | 0x40<<i | extra_flag`,
  `t.mapq = 0`, `t.sub = -1`, `t.XA = 0`, and set `n_tie`/`tie_diff`. The force matters because the old SE parent has
  `secondary == -1`, so `mem_reg2aln` would otherwise give it a primary flag and a real MAPQ.
- `h[i]` gets `n_tie = XJ` and `tie_diff = 0`. Mate for all of end `i`'s records = `&h[!i]` (existing call).
- Free all the cigars. Without `MEM_F_TIES`, output must be byte-identical (including when `-a` is set).
- If the group cannot be determined safely (an ALT parent with `k >= n_pri`), fall back to emitting just `h[i]` with
  `XJ:i:1`. Note this in the changelog.

### Step 4: tests on mendel (Sonnet)
Rules: build on mendel only (never copy a binary from this machine). Scratch in `~/bwa-ties/` on mendel, never
`/data`. Remote shell is zsh, so run scripts with `bash`. Use `prlimit --as` for memory, <= 16 threads. Check `uptime` / load
before starting. Compare timings only between the two binaries on mendel.
1. Ship the source to mendel, e.g. `git bundle` or rsync of tracked files. Build `bwa.orig` from `d82444c` and `bwa.new` from
   the branch, plus `make asan=1` of the branch. Also check that `make bwamem-lite` still builds.
2. Synthetic reference, built with a small Python script with a fixed seed:
   - 2 Mb random sequence over a few contigs.
   - A 400 bp segment planted exactly 2x, 3x and 10x.
   - A segment with 2 copies, one of which has 1 mismatch (score diff 5 with defaults a=1,b=4).
   - One segment spanning a contig boundary.
   - Simulate error-free SE reads (150 bp) from the repeats and from unique sequence, plus PE reads (2x150, insert about 400)
     with one end in a repeat and the other unique. Use wgsim if present, otherwise the Python script.
3. Regression: `bwa.orig` vs `bwa.new` **without** `-J` must give identical output after stripping `@PG`, for SE, PE, `-a`,
   `-5`, `-M`, `-t 8`. Also run on a real sample if one is available on mendel: a few 100k reads against a real genome
   index that already exists there. Do not build a human index just for this.
4. Behaviour checks, with a small awk or Python validator, for `-J 0`, `-J 5`, `-J 0,2`, `-a -J 0`, SE and PE:
   - Every secondary has `XJ`/`XD`, unless `-a` is set.
   - SE: `0 <= XD <= margin`, and the primary has `XD:i:0`.
   - Records per group == `min(XJ, cap)` (or `XJ` when there is no cap).
   - Secondaries have MAPQ 0 and 0x100. There is exactly one non-0x100/0x800 record per read (per end).
   - Expected counts: 2x/3x/10x repeats give `XJ` = 2/3/10. The mismatch copy appears with `-J 5` (`XD:i:5`) but not with `-J 0`.
   - PE: the mate fields of all an end's records point to the other end's primary.
   - `samtools quickcheck`, `samtools flagstat`, and `samtools view -e '[XJ]>1' | wc -l` behave sensibly.
5. Run the ASan binary on the synthetic set with `-J 0`, `-J 5,2` and `-a -J 0`, SE and PE. It must be clean.
6. Timing sanity check of `bwa.orig` vs `bwa.new -J 0` on the same data on mendel.

### Step 5: wrap-up (Sonnet)
- Write `dev/all-ties/CHANGELOG.md`: what changed, the decisions above, the test results, and known limits:
  - `-c` seed subsampling can miss copies.
  - 95% redundancy merging can drop near-overlapping tandem copies.
  - Pair-level ties are not reported.
  - ALT handling.
  - `XD` can be negative in paired mode.
- Report to the user. Commit on the branch, ending the message with the session attribution lines. Do not push.

## Known limits (tell the user)
- Copies of seeds with more than `-c` (500) occurrences are subsampled, so high-copy repeats can be incomplete. Raise `-c` at a speed cost.
- Hits overlapping >95% on the same contig are merged by `mem_sort_dedup_patch`, so shifted tandem copies can collapse.
- "Tied" is by `AS` only. Tied hits can differ in CIGAR and `NM`.
