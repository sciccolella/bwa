# Plan: `bwa mem -Z`, strict no-clipping

Status: APPROVED 2026-12-23. Implement in a fresh session on branch `no-clip` (cut from `ties-tiers` at `683545d`). Never push.

## Goal

With `-Z`, no record has `S` or `H` in any CIGAR (column 6, `SA:Z`, `XA:Z`/`XB:Z`, `MC:Z`). A hit that cannot be aligned
over the full read is dropped; a read with no full-length hit is reported as unmapped. Without `-Z`, output is unchanged.

## Why `-L` is not enough

A huge `-L` still clips when the read overhangs a contig end, when the end-to-end score is <= 0, when z-drop stops the
extension, in chimeric (supplementary) pieces, and in mate rescue. BWA also keeps the *local* score (`AS`) when it does
extend to the end, unless the local extension was chosen.

## Changes

`-Z` is unused in `bwa mem`. Add `MEM_F_NOCLIP` (`0x8000`) in `bwamem.h`, the option and help text in `fastmap.c`.
Every behavior change below is gated on the flag.

1. **Extension** (`mem_chain2aln`, `bwamem.c`): always take the to-end extension when it exists, whatever `-L` says.
   "Exists" means `gscore > 0` (`ksw_extend2` returns -1 when the band never reached the query end, 0 when no live cell did).
   Z-drop still applies, so an extension may fail to reach the end.
2. **Score**: the region's `score` and `truesc` are the end-to-end score after *both* extensions, so `-T`, primary marking,
   MAPQ, `-J` tiers and `AS`/`XD` all use one number. SAM `AS` must equal the region score.
3. **Filter** (`mem_align1_core`): drop regions with `qb != 0 || qe != l_query` (and score <= 0) *after*
   `mem_sort_dedup_patch`, so two pieces around a large indel can still be patched into one full-length hit. Inside
   `mem_sort_dedup_patch`, when two hits are redundant, the full-length one wins over a partial one, whatever the scores.
4. **Mate rescue** (`mem_matesw`, `bwamem_pair.c`): `ksw_align2` is local, so extend each rescued hit to both read ends
   (`ksw_extend2` from the ends of the local alignment, fetching enough extra reference) and drop it if either end cannot
   be reached. The local core stays fixed. The `AS` of the rescued hit is the end-to-end score.
5. **Supplementary records**: split alignments disappear because every surviving hit covers the whole read. ALT hits are
   still written with flag `0x800`, with a full-length CIGAR.

## Implementation notes (do not skip)

- **Right extension `h0`**: keep `h0 = sc0` (the left *local* score) as today, so cells do not die spuriously. The sum
  `truesc(left) + gscore(right) - sc0` is the end-to-end score. Then set `a->score = a->truesc`. If the result is <= 0,
  drop the region.
- **Band retry loop**: `MAX_BAND_TRY` stops when the *local* `a->score` stops changing. Under `-Z` also compare `gscore`,
  otherwise a to-end path that needs a wider band (indel near a read end) is silently lost.
- **`csub` of rescued hits** is `ksw_align2`'s local `score2`. Against a lower end-to-end score, `raw_mapq(score - csub)`
  pushes MAPQ to 0. Under `-Z` recompute it in the same currency, for example
  `max(0, score2 - (local_score - score))`, and check the other MAPQ inputs.
- **Invariant**: `mem_reg2aln` is the only place clips are created (`qb != 0 || qe != l_query`). Under `-Z` that branch
  must never be taken; assert it in the test/ASan builds.
- **Contained seeds** (optional): under `-Z`, the "seed contained in an existing region, skip extension" check in
  `mem_chain2aln` should count only full-length regions, so a partial one cannot hide a seed that reaches both ends.

## Expected behavior (put in the README note)

- A read hanging over a contig end gets leading or trailing `I` instead of a clip, or is unmapped.
- Chimeric reads, adapter-containing reads and most long reads will often be unmapped or score much lower.

## Known limits (not addressed)

- Chain filtering (`-D`) happens before extension, so a partial but heavier chain can still remove a full-length one.
- An end-to-end path whose running score drops to 0 is lost (the DP clamps at 0).

## Steps and model assignment

### Step 1: option, extension, score, filter (Opus)
Changes 1-3 and 5, plus the notes above that concern `bwamem.c`/`fastmap.c`.

### Step 2: mate-rescue extension (Opus)
Change 4, including `csub`.

### Step 3: tests (Sonnet), on genml-mendel only
- Follow the global rules: check the load first, build on mendel (never copy a pasteur binary), `prlimit --as`,
  at most 48 cores, scratch under `~/bwa-ties/`.
- Baseline for "unchanged without `-Z`": `~/bwa-ties/readme/bwa.readme` (same code as `683545d`) or a fresh build of
  `683545d`. Do not use `~/bwa-ties/bwa.tiers`, it predates `f9cde19`.
- Without `-Z`: SE and PE output identical to the baseline (except `@PG`), with and without `-J`. Reuse
  `dev/all-ties/tests/regress*.sh`.
- With `-Z`: no `S`/`H` in column 6, `SA:Z`, `XA:Z`, `XB:Z` or `MC:Z`, for SE and PE, including `-J`, `-a`, `-5`, `-M`,
  `-P`, `-S`, `-Y`, `-L`, `-x` presets and an ALT index.
- Targeted cases: a mismatch near a read end, a chimeric read, a contig overhang (both ends), a large indel (patching),
  an indel near a read end (band retry), a rescued mate with a mismatch near an end, adapter sequence.
- `AS` vs a score recomputed from CIGAR and `MD`: equal on the targeted cases; elsewhere *report* the number of
  differences (the final global realignment can differ from the extension score) and compare with the same count without
  `-Z` on unclipped records. Explain any large gap.
- AddressSanitizer run.

### Step 4: docs, changelog, commit (Sonnet)
- README note in the fork section, `bwa.1` entry, `dev/no-clip/CHANGELOG.md`.
- Commit locally on `no-clip`. Do not push. Report to the user.

## Stop condition

Stop and report after Step 4. Stop earlier, checkpointing into `dev/no-clip/CHANGELOG.md`, if output without `-Z` is
still not identical after one fix attempt, or if strict behavior needs a change to the semantics above (z-drop,
unalignable means unmapped): ask first.

## Prompt for the implementation session

> You are in /home/ciccolella/code/bwa on branch `no-clip`. Read `dev/no-clip/PLAN.md` (approved plan) and `CLAUDE.md`.
> Implement Steps 1-4 in order, using Opus for Steps 1-2 and Sonnet for Steps 3-4. Run the tests on genml-mendel only,
> follow my global CLAUDE.md rules, commit locally, never push, and report at the end.
