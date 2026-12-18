# Plan: explain `bwa mem -J margin[,cap[,floor]]` in the README, with examples and figures

Status: APPROVED 2026-12-18. Implement in a fresh session on branch `ties-tiers`. Never push.
Builds on `PLAN-tiers.md`, `CHANGELOG.md` and `CHANGELOG-tiers.md` (read them first).
No `bwa` code changes: documentation and figures only.

## Decisions (agreed with the user)

- Figures: SVG (or PNG), committed in the repo, visible in the rendered README on GitHub.
- Include a short paired-end note.
- The new section goes **under** the fork note (the blockquote stays as the short reference and links to it).

## Content of the new section "How `-J` works"

1. **One running example.** A single read with hits at AS 150, 150, 145, 135, 135, 125, 120, 120, 100
   (finalize the exact numbers from the real toy run in Step 1; keep all scores >= 0.5 x best so the default `-D` does not
   interfere, and mention `-D` separately).
   - Figure 1: score axis with the hits as dots (written vs hidden, different colors/markers). Draw each parameter on it:
     `margin` as a bracket under the tier's anchor hit, `floor` as a vertical line at primary - `floor`,
     the `-D` cutoff as a line at 0.5 x best. Short caption: bold title, what is shown, color/marker legend.
2. **One subsection per parameter**, each with a figure or table:
   - `margin`: `-J 0` vs `-J 5`, which hits join tier 0.
   - `cap`: `-J 5,2` writes 2 of 3 records while `XJ` still says 3 (counted before the cap).
   - `floor` (most space): tiers anchored at their own best score (no chaining; include a case where a hit is within
     `margin` of the previous hit but not of the anchor); singleton tiers stay hidden but still take a number so `XT`
     can skip; `-D` and `-T` still apply, so a deep `floor` needs a lower `-D`.
   - Figure 2: tier assignment for `-J 0,0,30` and `-J 5,0,30` side by side (tier brackets, `XT` numbers, hidden singletons).
3. **Tag table**: the SAM records (flag, `AS`, `XJ`, `XD`, `XT`) for each example command, so the reader sees how the
   tags follow from the tiers. Numbers come from real output, not from the model.
4. **Short paired-end note**: each end is tiered on its own, tiers are relative to that end's reported hit,
   so `XD` can be negative; every record of an end uses the other end's primary as mate.

## Accuracy rule

Every number in a figure, table or example must come from a real `bwa` run on the toy data (Step 1).
Mismatch cost is 5 per copy (as in `dev/all-ties/tests/gen_tiers.py`), so read length 150 gives AS 150, 145, 140, ...

## Steps and model assignment

### Step 1: toy data and example runs (Sonnet), on genml-mendel
- Rules 12-13: check the load first, build/run on mendel only (never copy a pasteur binary), `prlimit --as`, <= 48 cores,
  scratch in `~/bwa-ties/` (the earlier test dir). The runs are tiny, no babysit needed.
- Write a small generator (reuse/extend `gen_tiers.py`) for a reference where one read has the chosen score pattern, plus a
  paired-end case where the reported hit is not the best (negative `XD`).
- Run every example command in the README (`-J 0`, `-J 5`, `-J 5,2`, `-J 0,0,30`, `-J 5,0,30`, with `-D` as needed, plus
  the paired-end one). Save the relevant SAM fields (FLAG, AS, XJ, XD, XT) to `dev/all-ties/figures/example_*.tsv`.

### Step 2: figures (Sonnet)
- `dev/all-ties/figures/make_figs.py` (matplotlib or plain SVG strings), reading the TSVs from Step 1 so the figures cannot
  drift from the real output. Output `fig1_params.svg`, `fig2_tiers.svg` (SVG, or PNG if SVG is awkward).
- Must be readable on both the light and dark GitHub themes (transparent background is risky: use an explicit light
  background or colors that work on both). Check the render by opening the file; look at it before committing.

### Step 3: README section (Sonnet)
- Add "How `-J` works" under the fork note; shorten nothing in the blockquote except adding a link to the section.
- Reference the figures with relative paths (`dev/all-ties/figures/...`), tag table in Markdown.
- American spelling, terse prose, bold-title captions with the legend. Do not invent numbers.

### Step 4: check, changelog, commit (Sonnet)
- Re-read the section against the TSVs and against `CHANGELOG-tiers.md`; every claim must match the captured output.
- Write `dev/all-ties/CHANGELOG-readme.md` (what was added, how the numbers were produced, anything not verified).
- Commit on `ties-tiers` with the attribution line. Do not push. Report to the user.

## Stop condition

Stop and report after Step 4. Stop earlier if the toy data cannot reproduce the intended score pattern after one attempt
(checkpoint what was tried into the changelog and ask).

## Prompt for the implementation session

> You are in /home/ciccolella/code/bwa on branch `ties-tiers`. Read `dev/all-ties/PLAN-readme.md` (approved plan), then
> `dev/all-ties/CHANGELOG-tiers.md` and the fork note at the top of `README.md`. Implement Steps 1-4 in order, using
> Sonnet for all of them. Run the example commands on genml-mendel only, follow my global CLAUDE.md rules, take every
> number in figures and tables from real output, commit locally, never push, and report at the end.
