## How `-J` works

All numbers below come from real `bwa mem` runs on a toy reference (script: [`dev/all-ties/figures/run_readme.sh`](dev/all-ties/figures/run_readme.sh), data generator: [`gen_readme.py`](dev/all-ties/figures/gen_readme.py), raw records: [`example_se.tsv`](dev/all-ties/figures/example_se.tsv), [`example_pe.tsv`](dev/all-ties/figures/example_pe.tsv)).
The reference holds the same 400 bp segment in ten places, with 0, 0, 1, 3, 3, 4, 5, 6, 6 and 10 mismatches inside a 150 bp read window.
A mismatch costs 5 points, so the read, taken from an exact copy, has ten hits with `AS` 150, 150, 145, 135, 135, 130, 125, 120, 120 and 100.
The first `-J` field is the `margin`, the second the `cap`, the third the `floor`.

![Figure 1](dev/all-ties/figures/fig1_params.svg)

**Figure 1. The three parameters on the running example (`-D 0.1 -J 5,0,30`).**
The dots are the ten hits of the read on a score axis; equal scores are stacked.
Blue circles are tier 0 (the primary and the hits within `margin` of it), orange squares are lower tiers that are written, the gray diamond is a hit below the floor (not written).
Each bracket is one tier, as wide as `margin` allows from its best hit; the dashed line is `primary - floor`; the dotted line is the `-D` hit cutoff (0.5 × best), far below every hit here.

### `margin`: which hits tie with the primary

A secondary hit is tied if the primary's score minus its own is at most `margin`.
`-J 0` keeps exact ties only, `-J 5` also takes the `AS` 145 hit.
Only the hits of this tier are written, so the lower hits stay hidden.
The `XJ` tag is the size of the tier, so a read with `XJ:i:1` is unique at this margin.

### `cap`: how many records are written

`cap` limits the records per tier, primary included, but `XJ` is counted before the cap.
With `-J 5,2` the tier has three hits and two records, so `XJ:i:3` with two records means the cap truncated the tier.
The cap applies to each tier separately once `floor` is set.

### `floor`: lower tiers

With `floor` > 0, the secondaries scoring below tier 0, down to `primary - floor`, are grouped into lower tiers and written.

- **Anchoring.** A tier starts at its own best score and takes the hits within `margin` of that score. Tiers do not chain: with `-J 5,0,30` the `AS` 125 hit is within 5 of the 130 hit but not of the tier's anchor (135), so it starts tier 2.
- **Singletons stay hidden but are counted.** A lower tier with a single hit is not written, but it takes a number, so `XT` skips it. With `-J 0,0,30` the hits at 145, 130 and 125 are singleton tiers 1, 3 and 4; the written lower tiers are 2 and 5.
- **`XT:i:k`** is the tier number (0 is the best tier). `XJ` is the size of the record's own tier and `XD` stays relative to the primary. `XT` is printed only when `floor` > 0, so plain `-J` output is unchanged.
- **`-D` and `-T` still apply.** The default `-D 0.5` already drops weak chains before the tier logic runs; here it removes the copies scoring 125 and below (they appear with `-a` only when `-D 0.1`). `-D 0.9` leaves only the best tier. A deep `floor` therefore needs a lower `-D`.

![Figure 2](dev/all-ties/figures/fig2_tiers.svg)

**Figure 2. Tier assignment for `-J 0,0,30` (top) and `-J 5,0,30` (bottom), both with `-D 0.1`.**
Same ten hits as Figure 1; each bracket is one tier, labeled with its `XT` number and, for written tiers, its `XJ`.
Filled markers are written (blue circle: tier 0, orange square: lower tier), hollow squares are hidden singleton tiers, the gray diamond is below the floor (dashed line).

### Tags of the example commands

Each row is one tier; the records of a tier are written with the first as the primary (flag 0), the others as secondaries (flag 256, MAPQ 0).
`-` means the tag is absent.

@@SE@@

### Paired-end

Each end is tiered on its own and relative to its own reported hit; every record of an end uses the other end's reported hit as mate.
The reported hit is the one the pair prefers, which is not always the best-scoring one, so `XD` can be negative.
Below, the repeat end is paired with a mate placed next to the `AS` 145 copy: the reported hit scores 145, and the two exact copies, scoring more, sit in tier 0 with `XD` -5.
The lower tiers are measured from 145, not from 150.
The mate end is unique, so it carries `XJ:i:1` and no secondary records.

@@PE@@
