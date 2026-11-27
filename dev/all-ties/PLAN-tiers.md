# Plan: lower tie tiers for `bwa mem -J` (`-J margin[,cap[,floor]]`)

Status: APPROVED 2026-11-27. Implement in a fresh session on branch `ties-tiers` (off `all-ties`). Never push.
Builds on `dev/all-ties/PLAN.md` and `CHANGELOG.md` (read both first).

## Goal

Today `-J` writes only secondaries within `margin` of the group's primary. Copies at 80 and 80 under a
unique 100 are dropped even though they tie each other. Add an optional 3rd `-J` field, `floor`, so that
secondaries are also clustered into lower tiers down to `primary - floor`, and tiers with >= 2 members are written.

Hard requirements:
- Without `-J`: output byte-identical to the unmodified binary (except `@PG`).
- `-J` with `floor` = 0 (the default): output byte-identical to the current `all-ties` HEAD binary.

## Agreed behaviour

- `-J INT[,INT[,INT]]` = `margin[,cap[,floor]]`. `floor` >= 0, default 0 (= today's behaviour, tier 0 only).
  Same strict parsing as now: empty, non-numeric, negative, trailing garbage -> error.
- Tiers within one group (primary `r` plus the non-ALT secondaries whose parent is `r`):
  - Tier 0 = today's tie group: `r` plus secondaries with `r.score - score <= margin`.
  - Remaining eligible secondaries, in descending score order, form further tiers. A tier is **anchored at its own
    best score** and takes members with `tier_best - score <= margin`. No chaining.
  - Eligible = non-ALT, `score >= T`, `score >= r.score * drop_ratio` (existing rule), and `r.score - score <= floor`.
    `floor` therefore sits on top of `-T` and `-D`; a `floor` beyond what `-D` allows has no effect.
- Lower tiers (k >= 1) are written only if they have >= 2 members. Unique worse hits stay hidden (unless `-a`, as now).
- Tags, **only when `floor` > 0** (so existing `-J` output does not change), on every non-ALT record of a group:
  - `XJ:i:N` = size of the record's own tier, counted before the cap.
  - `XD:i:d` = group's reported primary `AS` minus this `AS` (as now; can be negative in the paired branch).
  - `XT:i:k` = tier number, 0 = best tier (the primary's tier). **Singleton tiers count**: `XT:i:2` is the third distinct
    score level even if levels 1 is a singleton and not written.
- `cap` applies **per tier** (tier 0 includes the primary). `0` = unlimited.
- `-a` interplay, ALT handling, chimeric groups, paired-end "Option A" (each end tiers independently, all records of an
  end use the other end's primary as mate): unchanged from the current plan.
- Paired branch: group members scoring **above** the reported hit `z` stay in tier 0 (negative `XD`), as now. Lower tiers
  are built relative to `a[z]`.

## Code facts

- Current `-J` code: `bwamem.c` `is_tie_hit` + `mem_reg2sam` (per-primary `cnt[]`, `emitted[]`); `bwamem_pair.c`
  `is_pe_tie` + the `MEM_F_TIES` block in `mem_sam_pe`; `fastmap.c:~203` parsing and `:~325` help; `mem_aln2sam` tag output.
- `mem_alnreg_t.secondary` points at the group's primary; non-ALT hits are believed to be in descending score order
  after `mem_mark_primary_se`. **Verify this first**; if it does not hold in the SE writer or the PE group
  (`secondary_all == z`), sort a local copy of the candidates by score descending (ties: index) before tiering.
- `mem_opt_t` is calloc'ed, so a new trailing field defaults to 0. `mem_aln_t` is memset by `mem_reg2aln`.

## Steps and model assignment

### Step 1: option, fields, tag output (Sonnet)
- `bwamem.h`: `mem_opt_t` gets `int tie_floor;` (trailing). `mem_aln_t` gets `int tier;` next to `n_tie`/`tie_diff`.
- `fastmap.c`: parse the 3rd field with the same validation; update the `-J` help text (mention `floor` and `XT`).
- `mem_aln2sam`: after the `XJ`/`XD` print, `if (p->n_tie > 0 && opt->tie_floor > 0) { "\tXT:i:" tier }`.

### Step 2: tier helper + SE/unpaired writer `mem_reg2sam` (Sonnet)
- One static helper in `bwamem.c` (declare in `bwamem.h` or `extern` it in `bwamem_pair.c`, as `mem_mark_primary_se` is):
  input = candidate hits of a group (indices, descending score), root score, margin, floor; output = per candidate its tier
  index and its tier size (and a tier-head id usable for the per-tier emitted counter). Pure function, easy to unit-check.
- `mem_reg2sam`: replace the per-primary `cnt`/`emitted` with per-hit tier info; the cap counter is per (group, tier).
  Primary and supplementary records head their own group: `XJ` = tier-0 size, `XT:i:0`, `XD:i:0`.
- With `floor` = 0 the new code path must reduce exactly to the current behaviour.

### Step 3: paired branch `mem_sam_pe` (Opus)
- Reuse the helper for the lower tiers of the group rooted at `z[i]`. Keep: tier 0 includes all group members above `r`
  (one-sided margin), re-rooting rules, ALT-parent fallback (`h[i]` alone, `XJ:i:1 XD:i:0`, plus `XT:i:0` when `floor` > 0),
  the `n_aa`/CIGAR ownership scheme (h[], g[] freed separately from the `-J` records), per-tier cap, and `-a -J` untagged extras.

### Step 4: tests (Sonnet), on mendel in `~/bwa-ties/` (rules 12-13: check load, use `prlimit --as`, <= 48 cores, detached/babysit only if long; these are tiny)
- Extend `dev/all-ties/tests/gen.py`: a segment with one exact copy + two copies with the **same** mismatch count at different
  positions (equal lower score, tier 1), plus a segment with a further three equal copies at a still lower level (tier 2), and a
  singleton intermediate level to exercise "singleton tiers count". Both SE reads and PE pairs (a PE case where an end's
  reported hit is not its best).
- Extend `validate.py`: tier sizes vs `XJ`, `XT` numbering, `XD` values, `floor` cutoff, per-tier cap, no lower-tier singleton
  written, `-a -J` untagged extras, mate fields.
- Regression (`regress.sh` style): (a) no `-J`: new == `bwa.orig` (`d82444c`) on all existing cases; (b) `-J m[,c]` without floor:
  new == `all-ties` HEAD binary (`bwa.tie1`, build from `1655ab4`) byte for byte, SE and PE, ALT index too.
- ASan (`asan=1` build): `-J 0,0,20`, `-J 5,2,30`, `-a -J 0,0,20`, `-P`, `-S`, `-p`, ALT index. No reports.
- Builds on mendel only (micromamba zlib env as in `build.sh`). Never copy a pasteur binary.

### Step 5: docs and commit (Sonnet)
- Write `dev/all-ties/CHANGELOG-tiers.md` (what changed, decisions beyond the plan, test results, known limits).
- Update the README fork note for `-J` (the third field and `XT`).
- Commit on `ties-tiers` with the attribution lines. Do not push. Then report to the user.

## Stop condition

Stop and report after Step 5, or earlier if the "byte-identical with `floor` = 0" check fails and the fix is not obvious
after one attempt (checkpoint into the changelog and ask).

## Prompt for the implementation session

> You are in /home/ciccolella/code/bwa on branch `ties-tiers`. Read `dev/all-ties/PLAN-tiers.md` (approved plan), then
> `dev/all-ties/PLAN.md` and `CHANGELOG.md` for the existing `-J` feature. Implement Steps 1-5 of PLAN-tiers.md in order,
> using the model assigned to each step (spawn subagents or switch model accordingly). Build and test on genml-mendel only,
> follow my global CLAUDE.md rules, commit locally, never push, and report at the end.
