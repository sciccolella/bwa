# Changelog: `bwa mem -J` lower tie tiers (`floor`)

Branch `ties-tiers`, based on `all-ties` `1655ab4`. Plan: `dev/all-ties/PLAN-tiers.md`. Not pushed.

## What changed

`-J` takes an optional third field: `-J margin[,cap[,floor]]`. `floor` defaults to 0, which is the previous behaviour.

- With `floor` > 0, the non-ALT secondaries of each group are clustered into **tiers** down to `primary - floor`.
  - Tier 0 is the old tie group: the primary plus secondaries with `primary - score <= margin`.
  - The remaining eligible secondaries, in descending score order, form lower tiers. A tier is anchored at its own best score and takes hits within `margin` of it (no chaining). Tiers are numbered 1, 2, ... **Singleton tiers count** toward the number.
  - Lower tiers are written only if they have at least 2 hits. Unique worse hits stay hidden (unless `-a`, as before).
- Eligibility also needs `score >= T` and `score >= primary * -D` (the existing rule). So `floor` sits on top of `-T` and `-D`.
- `cap` now applies **per tier** (tier 0 includes the primary). It used to apply per group, which is the same thing when `floor` = 0.
- Tags, when `floor` > 0: `XJ` = size of the record's own tier, counted before the cap; `XD` = reported primary `AS` minus this `AS` (unchanged); `XT:i:k` = tier number. `XT` is printed only when `floor` > 0, so existing `-J` output does not change.
- Paired-end: lower tiers are built relative to the reported hit of each end. Group members scoring above it stay in tier 0 (negative `XD`), as before.

Without `-J`, output is byte-identical to the original binary (except `@PG`). With `-J` and `floor` = 0, output is byte-identical to the `all-ties` binary.

### Files
- `bwamem.h`: `mem_opt_t.tie_floor`, `mem_aln_t.tier`.
- `fastmap.c`: parses the third field (same strictness: negative, non-numeric, trailing garbage, extra fields -> error), help text.
- `bwamem.c`: the new `mem_tie_tiers()` helper (pure function: sorts the group's candidates by score and returns tier index, tier size and a tier-head key); `mem_reg2sam` now keeps per-hit tier arrays instead of per-primary `cnt`/`emitted`; `XT` output in `mem_aln2sam`. `is_tie_hit` is gone (the helper replaces it).
- `bwamem_pair.c`: the `-J` block of `mem_sam_pe` uses the helper; `is_pe_tie` is gone.
- `dev/all-ties/tests/`: `gen_tiers.py`, `validate_tiers.py`, `tiers.sh`, `regress_tiers.sh`, `asan_tiers.sh`.

### Decisions beyond the plan
- Eligible hits are those within `max(margin, floor)` of the root, so a `floor` smaller than `margin` cannot shrink tier 0.
- The helper sorts its candidates itself (stable insertion sort, a no-op when they are already ordered), so nothing depends on the hits' array order.
- The cap counter is keyed per tier by the index of the tier's first hit; tier 0 is keyed by the primary.
- The paired branch's "ALT parent: write the hit alone" fallback now also has `XT:i:0` when `floor` > 0.
- Parsing quirk, inherited: `-J 1,,2` is accepted (empty cap field = default), because the strtol of an empty field returns 0.

## Tests (mendel, `~/bwa-ties/`)

Binaries: `bwa.orig` (`d82444c`), `bwa.tie1` (`all-ties` HEAD), `bwa.tiers` and an ASan build of this branch. The builds are clean except the old `fread`/`ftruncate` warnings.

1. **Regression** (`regress_tiers.sh`), on the plain index and on the ALT index: **26/26 identical** each. 11 cases without `-J` (SE and PE, default, `-a`, `-5`, `-M`, `-P`, `-S`, `-t 8`) vs `bwa.orig`; 15 cases with `-J` and no floor (including `,0` as an explicit floor of 0, `-a`, `-5`, `-P`, `-S`, caps) vs `bwa.tie1`.
2. **Tier behaviour** (`tiers.sh` + `validate_tiers.py`) on a new data set from `gen_tiers.py`. A best copy A of a 400 bp segment plus copies with k mismatches (each costs 5): T1 has score diffs 0 | 5 | 15x2 | 30x3, T2 has 0 | 10x2, T3 has 0 | 20x12 | 40x4. SE reads come from A. PE ends come from A, with the mate placed after A (reported hit is the best), or after the 1-mismatch copy in T1B (reported hit is below A, so tier 0 holds hits with negative `XD`). The validator compares every `(XD, XJ, XT)` multiset with an independent model of the tiering.
   - 13 SE and 9 PE parameter sets: margins 0, 5, 15; floors 0, 10, 14, 15, 30, 40, 100; caps 0, 1, 2, 3; plus `-a -J`. All OK after the validator fix below.
   - Covered: the floor cutoff (14 excludes the diff-15 tier, 15 includes it), singleton numbering (T1's diff-5 level hides but still takes `XT:1` at margin 0, so the diff-15 tier is `XT:2`), per-tier cap, `XJ` counted before the cap, the unique mate end (`XJ:1`, no tagged secondaries), and no `XT` when `floor` = 0.
3. **ASan/LSan** (`asan_tiers.sh`): 33 runs, SE and PE, floors and caps, `-a`, `-5`, `-M -Y`, `-P`, `-S`, `-p`, on both data sets and on the ALT index. No reports. Option errors: `-J 1,2,3,4`, `-J 1,2,-3`, `-J 1,2,x`, `-J 1,2,` and `-J ''` are rejected.

### Validator fix
With `-a -J`, the unique mate end of a PE pair also gets untagged 0x100 records (36 bp mate-rescue hits at each copy). This is the existing "`-a` writes the other group members untagged" rule, and `bwa.tie1` gives byte-identical output, so it is not new. `validate_tiers.py` now requires only `XJ:1` and no tagged secondaries on that end under `-a`.

## Known limits
- `-D` (default 0.5) drops weaker chains before any tie logic runs, and it also drops hits below `best * -D`. A deep `floor` reaches nothing deeper than `-D` allows: with the default, the 6- and 8-mismatch copies in the test data never appear. The tests use `-D 0.1`. `bwa mem -a -D 0.1` shows them; the original binary behaves the same way.
- Everything in `CHANGELOG.md` under "Known limits" still applies (seed occurrence cap `-c`, the 95% overlap merge, tie by `AS` only, pair-level ties not reported, ALT hits untagged, negative `XD` in paired mode).
- No timing run: the test data is too small to measure, as before. No regression on a real genome index (none on mendel).
