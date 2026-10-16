# Changelog: `bwa mem -J` (report all tied alignments)

Branch `all-ties`, based on master `d82444c`. Plan: `dev/all-ties/PLAN.md`. Not pushed.

## What changed

New option `-J INT[,INT]` = `margin[,cap]`.

- A secondary hit is *tied* if `group_best_score - its_score <= margin` (`-J 0` = exact ties).
- Tied secondaries are written as normal secondary records: flag 0x100, MAPQ 0, `SEQ`/`QUAL` `*`, no `XS`.
- `cap` (default 0 = unlimited) is the max records written per tie group, primary included.
- New tags, only when `-J` is on, on every non-ALT record that heads or belongs to a tie group:
  - `XJ:i:N`: hits in the group within the margin, primary included, counted **before** the cap. `XJ` above the number of records written means the cap truncated the group. A unique hit has `XJ:i:1`.
  - `XD:i:d`: score of the group's reported primary minus this record's `AS`. It is 0 on the primary.
- Ordinary (non-tied) secondaries are not written unless `-a` is also given. With `-a -J`, all secondaries are written and only tied ones carry `XJ`/`XD`.
- `XA` is not generated when `-J` is on (same as `-a`).
- Chimeric reads: each primary/supplementary part is its own group with its own `XJ`.
- Paired-end: each end reports its own ties. All of an end's records use the other end's reported primary as mate. Pair-level ties are not reported.
- ALT contigs: tie logic covers primary-assembly hits only. ALT records are emitted as before, without tags.
- Select ties downstream with e.g. `samtools view -e '[XJ]>1'`.

Without `-J`, output is byte-identical to the original binary, except `@PG`.

### Files
- `bwamem.h`: `MEM_F_TIES` (0x4000), `mem_opt_t.{tie_margin,max_tie_hits}`, `mem_aln_t.{n_tie,tie_diff}` (`n_tie==0` means no tie info, nothing printed).
- `fastmap.c`: `-J` parsing and help text. Parsing is stricter than `-h`: empty, non-numeric, negative or trailing-garbage values are an error.
- `bwamem.c`: `XJ`/`XD` output in `mem_aln2sam`; the `is_tie_hit` helper; tie logic in `mem_reg2sam` (the SE and unpaired writer, also used by the `no_pairing`, `-P`, `-S` and `-p` routes).
- `bwamem_pair.c`: the paired branch of `mem_sam_pe`. `aa[2][2]` became a per-end `kvec_t`, with a new `is_pe_tie` helper and the tie block.
- `dev/all-ties/tests/`: the synthetic-data generator, validator and run scripts used below.

### Decisions beyond the plan
- `-J` parsing rejects malformed values instead of ignoring them like `-h` does.
- The `drop_ratio` rule (`score >= best * -D`) also applies to the tie test, in SE and PE. It only matters for huge margins.
- Paired branch, fallback: if the reported hit's parent is an ALT hit, the group cannot be rebuilt safely. Only `h[i]` is written, with `XJ:i:1 XD:i:0`.
- Paired branch: a non-ALT hit whose parent is ALT is not part of the reported hit's group, so it is never reported as a tie.
- With `-a -J`, non-tied group members over the cap are still written (untagged), because `-a` writes everything.
- `-J` ignores the `-5` reordering: that case never reaches the paired branch.

## Tests (all on mendel, `~/bwa-ties/`, scripts in `dev/all-ties/tests/`)

Setup: `bwa.orig` from `d82444c`, `bwa.new` from the branch, plus an `asan=1` build of the branch. `make bwamem-lite` also builds. Mendel has no system zlib headers, so builds use a small micromamba zlib env (`build.sh`, plus `-lrt`).
Data: a 2 Mb random reference (3 contigs, fixed seed) with planted repeats: a 400 bp segment 2x, 3x and 10x, a 2-copy segment with one mismatch (score diff 5), and a segment split across the c1/c2 boundary. Error-free reads: 870 SE reads, 2300 PE pairs, plus 20 pairs with a read covering the mismatch (`PM`) and 20 chimeric pairs forcing the pairing onto the lower-scoring copy (`PN`).

1. **Regression** (`regress.sh`): `bwa.orig` and `bwa.new` without `-J` give identical output (no `@PG`) in all 16 cases: SE and PE with default, `-a`, `-5`, `-M`, `-t 8`, `-Y`, `-P`, `-S`, `-h 1`. Also identical on an ALT-aware index (c3 marked ALT) for SE/PE with and without `-a`.
2. **Behaviour** (`behav.sh` + `validate.py`) for `-J 0`, `-J 5`, `-J 0,2`, `-a -J 0`, SE and PE: all pass.
   - One primary per read/end.
   - Every secondary has 0x100, MAPQ 0 and `XJ`/`XD`, except under `-a`.
   - SE: `0 <= XD <= margin`, the primary has `XD:i:0`, and records per group are `min(XJ, cap)`.
   - Mate fields of all of an end's records point to the other end's primary.
   - Repeats give `XJ` = 2/3/10 (SE and the PE repeat end). The mismatch copy gives `XJ:i:2 XD:i:5` with `-J 5` and `XJ:i:1` with `-J 0`.
   - PE `PN` pairs with `-J 0`: the old SE parent is written as 0x100 (flag 355/419) with `XD:i:-5` and MAPQ 0, and the chosen lower copy keeps `XJ:i:2 XD:i:0`.
   - `-J 0,1` writes only the primary, with `XJ` still the full count.
   - `-P` and `-S` (the `no_pairing` routes) also pass the validator.
   - `samtools quickcheck` is OK; `flagstat` and `view -e '[XJ]>1'` give sensible counts.
3. **ASan** on `-J 0`, `-J 5,2`, `-a -J 0`, `-J 0 -5/-M/-Y`, and `-P`, `-S`, `-p` (interleaved): no ASan or leak reports, SE and PE. Also clean on the ALT index. The ASan runs were done *without* `prlimit --as`, because ASan cannot reserve its shadow memory under an address-space limit. The data sets are tiny.
4. **Timing** (`-t 4`, same machine): the data set is too small to measure anything (about 0.08 s for orig, new and new `-J 0`, no visible difference).
5. **Not done:** a regression run on a real genome index. None exists on mendel (only a vg `.gbz`), and the plan said not to build a human index.

## Known limits
- Seeds with more than `-c` (500) occurrences are subsampled, so high-copy repeats can be incomplete. Raise `-c` at a speed cost.
- Hits overlapping more than 95% on the same contig are merged by `mem_sort_dedup_patch`, so shifted tandem copies can collapse.
- "Tied" is by `AS` only. Tied hits can differ in CIGAR and `NM`.
- Pair-level ties are not reported (Option A).
- ALT: hits on ALT contigs get no tags and no ties. With ALT contigs, a primary-assembly hit shadowed by an ALT hit is not reported as a tie.
- `XD` can be **negative** in paired mode: the pairing may pick a lower-scoring copy because it is consistent with the mate. Group members scoring higher than the reported hit are always included (one-sided margin) and have `XD < 0`.
- Records at index > 0 print soft clips as `H` and the mate's `MC` with `H`. This is existing `mem_aln2sam` behaviour for secondaries, inherited by tied records.
