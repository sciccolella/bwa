# Changelog: README section "How `-J` works"

Branch `ties-tiers`. Plan: `dev/all-ties/PLAN-readme.md`. Documentation and figures only: no change to the `bwa` code. Not pushed.

## What was added
- `README.md`: new section "How `-J` works" under the fork note (margin, cap, floor, `XT`, `-D`, tag tables, paired-end note, two figures). The fork note only gained a link to it.
- `dev/all-ties/figures/`:
  - `gen_readme.py`: toy data (fixed seed). One 400 bp segment in 10 copies with 0, 0, 1, 3, 3, 4, 5, 6, 6, 10 mismatches, so a 150 bp read has hits at AS 150, 150, 145, 135, 135, 130, 125, 120, 120, 100. PE pairs: repeat end from an exact copy, mate after the 1-mismatch copy (reported hit AS 145, negative `XD`).
  - `run_readme.sh`: runs every example command and writes `example_se.tsv` / `example_pe.tsv` (FLAG, RNAME, POS, MAPQ, AS, XJ, XD, XT). `copies.tsv` lists the planted copies.
  - `make_figs.py` -> `fig1_params.svg`, `fig2_tiers.svg`; `make_tables.py` -> `table_se.md`, `table_pe.md` (pasted into the README). `section.md` is the README text before the tables were filled in.

## How the numbers were produced
- Genml-mendel (load about 0.3 at the start), `~/bwa-ties/readme/`. A fresh `bwa.readme` was built there from the branch source at `c4002de` (no code change since `f9cde19`; the older `bwa.tiers` binary was built before that commit). `prlimit --as` 16 GiB, 4 threads.
- SE commands: no `-J`; `-J 0`; `-J 5`; `-J 5,2`; `-J 0,0,30` (default `-D`); `-D 0.1 -J 0,0,30`; `-D 0.1 -J 5,0,30`; `-D 0.1 -J 5,2,30`; `-D 0.9 -J 0,0,30`; `-a`; `-a -D 0.1`.
- PE commands: no `-J`; `-J 0`; `-J 5`; `-D 0.1 -J 0,0,30`; `-D 0.1 -J 5,0,30`; `-a -D 0.1`.
- `make_figs.py` reads the TSVs. It also asserts that an independent model of the tiering (anchor at the tier's best score, no chaining, singletons numbered) reproduces every written record's `XT` and `XJ` before it numbers the hidden tiers, so the hidden-tier numbers in Figure 2 are derived but checked against the real output. Both figures were rendered and looked at.

## Findings
- With the default `-D 0.5`, the toy read loses the hits at 125 and below before the tier logic runs (`-a` lists them only with `-D 0.1`); `-D 0.9` also loses the 135 hits. This is the known chain-level `-D` limit, now shown in the README. For that reason the floor examples use `-D 0.1`, as the existing examples do, and Figure 1 shows the `-D` score cutoff (0.5 × best = 75) only as a hit-level line.
- PE: with the reported hit at 145, tier 0 holds the 150 hits with `XD` -5, and lower tiers are measured from 145 (floor reaches 115).

## Not verified
- The `-T` claim in the README ("`-D` and `-T` still apply") is taken from `CHANGELOG-tiers.md`, not from a run here.
- `-a` with PE was run but is not shown (it only lists the pair's two records in this toy).
- Rendering was checked with `rsvg-convert` only, not on GitHub (light/dark themes): the figures use an explicit white background.
- ssh to mendel dropped several times (`kex_exchange_identification`); the runs themselves completed, the outputs were copied back with scp after it recovered.
