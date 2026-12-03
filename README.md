# Carbon-to-oxygen ratio and Bacillus plant-growth volatiles

I used a genome-scale model of *B. subtilis* (iYO844) to ask one question: how
does the ratio of carbon to oxygen decide whether the cell makes 2,3-butanediol or
acetoin? Then I checked it against real fermentation data and hooked it up to an
oxygen balance for a hydroponic reservoir, since that's where I actually want to
use these bacteria.

NOTE: I did use Claude to help me with this, see AI Usage Disclosure for more details.

## Run order

```
python 01_sweep_fine.py        > 01_sweep_output.txt          # ~2 min, writes fine.json
python 02_validation_fit.py    > 02_validation_output.txt     # seconds
python 02b_heyman_check.py     > 02b_heyman_output.txt        # seconds, needs fine.json
python 03_sanity_checks.py     > 03_sanity_checks_output.txt  # ~1 min
python 03b_falsifiers.py       > 03b_falsifiers_output.txt    # ~1 min, needs fine.json
python 01b_robustness.py       > 01b_robustness_output.txt    # ~1 min
python 05_reservoir_coupling.py > 05_reservoir_coupling_output.txt  # ~9 min, writes coupling.json
python 05b_external_checks.py  > 05b_external_checks_output.txt     # ~1 min
python 06_controls.py          > 06_controls_output.txt       # ~4 min
python 06e_second_model.py     > 06e_second_model_output.txt   # ~6 min, needs the two extra models
python 07_figures.py                                          # writes fig1..fig6 .png
python 08_molecule_models.py                                  # poster molecule pictures, needs rdkit
python 09_equations.py                                        # poster equation images
```

On Windows, use Command Prompt, not PowerShell. PowerShell saves output in a
different text encoding, and then git thinks the files are binary.

## Expected numbers

| script | key result |
|---|---|
| 01 | BD C:O* 2.298, acetoin 1.157, separation 1.986x |
| 02 | x0 = 7.76, 95% CI 6.16-9.37, pseudo-R^2 0.618 |
| 03 | 3 of 3 range checks pass, 8 of 8 point checks pass (really about 6, see Qualifications) |
| 03b | falsifier 1 pass (ratio 0.35 to 1.00-1.03), falsifier 3 pass with maintenance off (0.00% spread), 47% spread at glucose 3 with maintenance on, falsifier 2 unscored |
| 05 | 88 of 120 parameter sets conflict at 3 mg/L and glucose 10, meaning they keep under 95% of max butanediol with roots safe. Worst case still keeps 78.5%. At glucose 3 and below it drops to 53 to 79% |
| 06 | baseline 1.950x, ATP objective 1.253x |

If everything ran right, `fine.json` and `coupling.json` come out identical to the
saved ones, down to the byte.

## Model

`models2/iYO844.json` is the BiGG copy, from
https://bigg.ucsd.edu/static/models/iYO844.json

Don't swap in the BioModels copy (MODEL1507180013). I tried it first. All 224
exchange reactions are left open, growth comes out at 1.58 /h (about 3x real), and
butanediol flux goes negative.

`iBsu1147.xml` and `iBB1018.xml` are only used by 06-E. Both come from the
GEMcompare collection, https://github.com/felipeg210303/GEMcompare, MIT licence.
iBsu1147 is from Hao et al. 2013, iBB1018 from Blazquez et al. 2023.

## Environment

cobra, numpy, scipy and matplotlib, with the GLPK solver.

I re-ran every script on my own machine on 2026-12-01 and got the same outputs as
the saved ones. I ran 03 again on 2026-12-02 after adding check 03-11. I also ran
01 and 05, the two scripts that write data files, from a fresh clone of this repo.
They produced fine.json and coupling.json byte for byte identical to the committed
copies, which were 2 to 8 days older. That machine runs Python 3.14.6 on Windows
with cobra 0.32.1. Full list in `requirements.txt`, more in L-11 of `Logbook.md`.

One small thing. Different cobra versions print exchange reaction names a little
differently, so one diagnostic line in the 03 output can look different. None of
the numbers change.

## Validation ledger

Eleven things went wrong or came out weaker than I hoped. Most pass rules were
written before the run. The two that weren't get their own table. I'm listing all
of them on purpose instead of burying them. Details are in `04_code_notes.md`, and
when each rule was written is in `Logbook.md`.

### Failed a rule that was set in advance

| # | check | result |
|---|---|---|
| 1 | 02-1 point prediction | my predicted midpoint of 6.01 lands outside the error range of the fitted value (7.76), which runs 6.16 to 9.37. But that range uses 1.96. With only 16 runs the usual small-sample choice is a t value, which gives 6.01 to 9.52, and then 6.01 lands just inside. So this fails by one method and passes by another, by a hair. The window I first tested against also covers 45% of the range, so landing inside it wouldn't have proved much |
| 2 | 02-6 RQ | the predicted ratio of CO2 out to O2 in never reaches the 1.8-2.5 Rebecchi measured, in either column |
| 3 | 05b-2 Moes | the model switches products at 458 ppb, against 80-90 ppb measured. That's 5.09x off, and my rule allowed 3x |
| 4 | 06-E second model | the 2x separation doesn't show up in either other B. subtilis model. iBsu1147 gives 1.193x, from only 3 of 18 glucose levels. At the rest, butanediol has no optimum and just keeps rising as oxygen drops. iBB1018 can't be tested at all, since it has no way to get acetoin out of the cell |

### Failed a rule written after the numbers were known

These are POST HOC. The rule is real, but it isn't a prediction.

| # | check | result |
|---|---|---|
| 5 | 06-C growth floor | at 70% and 90% floors the separation is 2.43x and 3.02x, outside a 1.80-2.20 band I only wrote down after seeing those numbers. It holds at 30% and 50% |
| 6 | 02b-2 Heyman gap size | butanediol falls and acetoin rises across Heyman's whole tested oxygen range, so their optima are at least 4x apart. The model says 1.986x, outside the 1.80 to 2.20 band. The model under-predicts the gap |

### The headline depends on a choice I made

| # | check | result |
|---|---|---|
| 7 | 06-A objective | tell the model to maximise ATP instead of growth and the separation drops to 1.253x, from 1.950x on the same coarse grid (01's finer grid gives 1.986x). The 2x result needs the growth objective |

### The fit to Rebecchi is shaky

| # | check | result |
|---|---|---|
| 8 | 02-3 leave-one-out | drop one single run, SM-10, and the fitted switch point moves to 8.96, outside the window |
| 9 | 02-2 bootstrap | the error range runs 5.41 to 14.19. The top end is past the highest oxygen rate anyone tested (9.8), so the high side is basically unconstrained |
| 10 | 02-5 column choice | use the end-of-run oxygen column instead of the onset column and you get 3.82, outside the window. Onset is what the original script used, before any of these stats existed |

### Negative result

| # | check | result |
|---|---|---|
| 11 | 01b-3 duals | the model's internal price ratio for glucose against oxygen stays flat straight through both optima, and only shifts at oxygen 16. So the ridge isn't sitting on a boundary between two metabolic regimes, and I can't claim it is |

### Qualifications

- 02-4: the S-curve beats a flat line by a clear margin (dAIC 13.4), but ties a
  straight line (0.44). These 16 runs show acetoin fraction depends on oxygen.
  They don't show a sharp switch.
- 01b-1: at full growth the model can't make any butanediol at all, not even a
  little. The products aren't optional, they're impossible until growth is given
  up. Every capacity number in here is at a 50% growth floor.
- 03 checks the model against numbers it was built from, so it's really
  self-consistency, not a test against the outside world. The real outside tests
  here are 02, 02b and 05b.
- 03-5's intercept (0.375) is just the maintenance cost divided by the ATP yield,
  9/24, so that part reads back a number I set by hand. Only the slope is
  independent. The 8 point checks are closer to 6.
- 02b-1 is the one outside result that goes my way. Heyman's data agree with the
  model about which product each oxygen level favours, butanediol low and acetoin
  high. The direction holds even though the size doesn't.
- memote scores the model at 85.6% overall and 98.2% on consistency, which is the
  part covering mass balance and making energy from nothing. That backs up 03-7
  from a separate tool. Report in `iYO844_memote_report.html`. It grades iYO844,
  not my analysis.
- 03-11 is where the stoichiometry gets checked directly. With growth and
  maintenance switched off, the model needs exactly 1 O2 per glucose for acetoin
  and 0.5 for butanediol, same as my hand NADH balance. That's where the 2x in 01
  comes from.
- 03-8 passes at +4.3% against a +/-5% limit. It barely passes.
- 03b scores hypothesis falsifiers 1 and 3. The falsifiers are from the Nov 20
  plan, but the pass rules were written on Dec 3 after a first look, so they're
  POST HOC. Falsifier 3 only passes with maintenance off, which is the condition
  the plan names. With maintenance at 9 the spread is 47% at glucose 3 and low O2,
  which the plan also expected ("except through fixed terms such as maintenance
  ATP"). Falsifier 2 had no number in the plan, so it stays unscored. See L-19.
- The 3 mg/L root threshold in 05 is on the strict side. Goto et al. (1996) found
  no lettuce growth difference anywhere from 2.1 to 16.8 mg/L, so the reservoir
  conflict numbers are likely an overestimate.
- 01's edge rule only drops peaks that land at the top of the oxygen grid, never
  the bottom. Every iYO844 optimum sits well inside the grid, so nothing's wrong
  with the numbers here. But 06-E found the same rule would have reported nonsense
  for iBsu1147, so 06-E filters both ends.
- 03-10 is a saved lookup, not a live query. The screenshots are in
  `gene_check_GB03/`, one per gene, with the URL visible in each. L-13 in
  `Logbook.md` has the accession numbers and the one match that's weak.

## The claim

Here's what I can actually claim. In iYO844, with the cell told to grow and held at
30 to 50% of its max growth, the best carbon to oxygen ratio for butanediol sits
about 2x the one for acetoin. I predicted 2x by hand from the NADH balance before
running anything, and the model gave 1.986. That's a result in one model, not a
fact about B. subtilis. I went looking for it in two other models of the same
species and found it in neither.

Real data agrees on the direction but not the size. Rebecchi's runs show oxygen
matters, at a glucose supply I had to assume, but not a sharp switch, and they
can't test the ratio itself because Table 1 never reports glucose uptake per run.
Heyman's flasks put the gap at 4x or more.

For the reservoir, keeping lettuce roots oxygenated costs a little butanediol at
normal carbon supply, about 7% typically and 6.5% at the default settings. At low
carbon supply it costs a lot more. At glucose 3 and below, some cases keep only
about half.
