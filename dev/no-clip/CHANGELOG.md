# Changelog: `bwa mem -Z`, strict no-clipping

Branch `no-clip`, based on `ties-tiers` `683545d`. Plan: `dev/no-clip/PLAN.md`. Not pushed.

## What changed (all behavior gated on `-Z`, `MEM_F_NOCLIP`)
- `mem_chain2aln`: takes the to-end extension whenever `gscore > 0`; `score` = `truesc` = end-to-end score; regions with score <= 0 are dropped. The band-retry loop always tries the wider band.
- `mem_sort_dedup_patch`: new `l_query` argument; among redundant hits a full-length one wins.
- `mem_align1_core`: after patching, keeps only full-length regions scoring at least `min_seed_len * a`.
- `mem_matesw`: rescued (local) hits are extended to both read ends by the new `mem_reg_to_ends`, else dropped; `csub` is moved to the end-to-end scale.
- `mem_reg2aln`: asserts that no clip can be produced.
- `fastmap.c` (option, help), `bwa.1`, README fork note.

## Decisions beyond the plan
- **Score floor** (`min_seed_len * a`, 19 by default) on end-to-end hits. Without `-Z` no hit can score below its seed; without the floor a chimeric mate was rescued with `AS` 2. Kept: confirmed by the user on 2026-12-23.
- The optional "only full-length regions hide seeds" change was not made: under `-Z` most long reads have partial regions, and it could make extension much slower.
- The whole plan was implemented in one Sonnet session at the user's request, not with Opus for Steps 1-2.

## Tests (genml-mendel, `~/bwa-ties/noclip/`, `dev/no-clip/tests/`)
Load on mendel was about 62 of 64 cores from other users; runs were niced, 2 threads.
- Without `-Z`: **112/112** outputs identical to `bwa.readme` (= `683545d`): 3 data sets, SE/long/PE, 16 option sets.
- With `-Z`: release and ASan builds, SE/long/PE, 19 option sets including `-J`, `-a`, `-5`, `-M`, `-Y`, `-P`, `-S`, `-L`, the `-x` presets, `-T 0`, `-j` and an ALT contig. No `S`/`H` in CIGAR, `SA`, `XA`, `XB` or `MC`; CIGARs span the read; no sanitizer report or assertion.
- `AS` equals the score recomputed from CIGAR + `MD` on every record checked with `-Z` (default scoring). Without `-Z`, 43 of 139 unclipped SE records and 20 of 6180 PE records differ (bwa reports the local score there).

Targeted cases, default -> `-Z` (mapped, median `AS`):

| case | default | `-Z` |
|---|---|---|
| 1-2 mismatches near an end | all mapped, not clipped | all mapped, median `AS` 1-2 lower (end-to-end) |
| chimeric (75+75) | 10, split | 0 |
| 120 + 30 foreign | 10, 120 | 10, 85.5 |
| adapter (110+40) | 10, 110 | 10, 65.5 |
| overhang, contig start | 10, clipped | 0 |
| overhang, contig end | 10, clipped | 3, with `I` |
| 150 bp deletion, 2 kb read | split | 10, one gapped record, 1844 |
| rescued mate (with mismatch near an end) | 20, clipped, 106 | 20, 100 |
| chimeric mate | 20, clipped | 0 |

## Known limits
- Overhang at a contig start: with no reference base before the seed, the extension cannot reach the end, so the read is unmapped (same at a contig end if the seed ends on the last base).
- Chain filtering (`-D`) happens before extension, so a partial but heavier chain can remove a full-length one.
- A piece that can be forced to the end with a positive score may no longer be patched with its neighbor. An end-to-end path whose running score drops to 0 is lost.
- MAPQ can be higher than without `-Z`, because partial competing hits are gone.
- Not measured: run time (`-Z` runs each extension twice), and behavior on a real genome.
- **Long indels.** The extension crosses an indel up to about `2 x -w` (200 bp by default). Longer ones leave the read unmapped under `-Z`; without it they are split. 5 reads of 2 kb each, run by hand: deletions of 150 and 180 bp map as one record; 250, 300 and 600 bp deletions and a 300 bp insertion are unmapped. `-w 150` maps the 250 and 300 bp deletions and the insertion; the 600 bp deletion needs `-w 400` (`-w 200` is not enough).
- **Patching never joined anything under `-Z`** in these tests: `-v 4` shows `potential hit merge` attempts for the unmapped indel reads and no merge (the pieces do not overlap on the reference and the required band exceeds `2 x -w`). So the "patch before filtering" order and the "full-length hit wins" tie-break are untested in effect.
