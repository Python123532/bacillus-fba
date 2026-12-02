# Carbon-to-oxygen ratio and Bacillus plant-growth volatiles

Uses a genome-scale model of *B. subtilis* (iYO844) to ask how the carbon to
oxygen ratio decides whether the cell makes 2,3-butanediol or acetoin. Checked
against published fermentation data, then hooked up to an oxygen balance for a
hydroponic reservoir.

## Run order

```
python 01_sweep_fine.py        > 01_sweep_output.txt          # ~2 min, writes fine.json
python 02_validation_fit.py    > 02_validation_output.txt     # seconds
python 02b_heyman_check.py     > 02b_heyman_output.txt        # seconds, needs fine.json
python 03_sanity_checks.py     > 03_sanity_checks_output.txt  # ~1 min
python 01b_robustness.py       > 01b_robustness_output.txt    # ~1 min
python 05_reservoir_coupling.py > 05_reservoir_coupling_output.txt  # ~9 min, writes coupling.json
python 05b_external_checks.py  > 05b_external_checks_output.txt     # ~1 min
python 06_controls.py          > 06_controls_output.txt       # ~4 min
python 06e_second_model.py     > 06e_second_model_output.txt   # ~6 min, needs the two extra models
python 07_figures.py                                          # writes fig1..fig6 .png
```

On Windows use Command Prompt, not PowerShell. PowerShell writes its output in
a different text encoding and git then thinks the files are binary.

## Expected numbers

| script | key result |
|---|---|
| 01 | BD C:O* 2.298, acetoin 1.157, separation 1.986x |
| 02 | x0 = 7.76, 95% CI 6.16-9.37, pseudo-R^2 0.618 |
| 03 | 3 of 3 range checks pass, 8 of 8 point checks pass (really about 6, see ledger) |
| 05 | 88/120 (73%) conflict at the 3 mg/L threshold |
| 06 | baseline 1.950x, ATP objective 1.253x |

If the run is correct, `fine.json` and `coupling.json` come out identical to the
saved ones, down to the byte.

## Model

`iBsu1147.xml` and `iBB1018.xml` are only used by 06-E. Both come from the
GEMcompare collection, https://github.com/felipeg210303/GEMcompare, MIT licence.
iBsu1147 is Kocabas 2017, iBB1018 is Blazquez 2023.

`models2/iYO844.json` is the BiGG copy, from
https://bigg.ucsd.edu/static/models/iYO844.json

Don't swap in the BioModels copy (MODEL1507180013). All 224 exchange reactions
are left open in that one, growth comes out at 1.58 /h which is about 3x what is
real, and butanediol flux goes negative.

## Environment

cobra, numpy, scipy, matplotlib, with the GLPK solver.

All ten scripts were re-run on the project machine on 2026-12-01 and gave the same
outputs as the saved ones. 01 and 05, the two that write data files, were also run
from a fresh clone of this repo and produced fine.json and coupling.json byte for
byte identical to the committed copies, which are a week older. That machine runs Python 3.14.6 on Windows with cobra
0.32.1. Full list in `requirements.txt`. See L-11 in `Logbook.md`.

One small thing. Different cobra versions print exchange reaction names a bit
differently, so one diagnostic line in the 03 output can look different. None of
the numbers change.

## Validation ledger

Eleven things that went wrong or came out weaker than hoped. Where a pass rule
applies it was written before the run. All of them are here on purpose rather
than buried. Details in `04_code_notes.md`.

### Failed a rule that was set in advance

| # | check | result |
|---|---|---|
| 1 | 02-1 point prediction | the predicted midpoint of 6.01 lands outside the error range of the fitted value (7.76). And the window it was tested against covers 45% of the range anyway, so landing inside would not have proved much |
| 2 | 02-6 RQ | the predicted ratio of CO2 out to O2 in never reaches the 1.8-2.5 that Rebecchi measured, in either column |
| 3 | 05b-2 Moes | the model switches products at 458 ppb against 80-90 ppb measured. That is 5.09x off, and the rule set beforehand allowed 3x |
| 4 | 06-C growth floor | at 70% and 90% floors the separation is 2.43x and 3.02x, outside the 1.80-2.20 band set beforehand. It only holds at 30% and 50% |
| 5 | 02b-2 Heyman gap size | butanediol falls and acetoin rises across Heyman's whole tested oxygen range, so their optima are at least 4x apart. The model says 1.986x, outside the 1.80 to 2.20 band. The model under-predicts the gap |
| 6 | 06-E second model | the 2x separation does not show up in either other B. subtilis model. iBsu1147 gives 1.193x, and butanediol has no optimum in it at all, its output just keeps rising as oxygen drops. iBB1018 cannot be tested, it has no way to get acetoin out of the cell |

### The headline depends on a choice I made

| # | check | result |
|---|---|---|
| 7 | 06-A objective | if the model is told to maximise ATP instead of growth, the separation drops to 1.253x from 1.986x. The 2x result needs the growth objective |

### The fit to Rebecchi is shaky

| # | check | result |
|---|---|---|
| 8 | 02-3 leave-one-out | drop the single run SM-10 and the fitted switch point moves to 8.96, outside the window |
| 9 | 02-2 bootstrap | the error range runs 5.41 to 14.19. The top end is past the highest oxygen rate anyone tested (9.8), so the high side is basically unconstrained |
| 10 | 02-5 column choice | using the end-of-run oxygen column instead of the onset column gives 3.82, outside the window. Onset is what the original script used, before any of these statistics existed |

### Negative result

| # | check | result |
|---|---|---|
| 11 | 01b-3 duals | the model's internal price ratio for glucose against oxygen stays flat straight through both optima and only shifts at oxygen 16. So the ridge is not sitting on a boundary between two metabolic regimes, and I can't claim it is |

### Qualifications

- 02-4: the S-curve fits better than a flat line by a clear margin (dAIC 13.8)
  but ties with a straight line (0.44). These 16 runs show acetoin fraction
  depends on oxygen. They do not show a sharp switch.
- 01b-1: at full growth the model cannot make any butanediol at all, not even a
  little. The products are not optional, they are impossible until growth is
  given up. Every capacity number in here is quoted at a 50% growth floor.
- 03 checks the model against numbers it was built from, so it is really
  self-consistency rather than a test against the outside world. The real outside
  tests here are 02, 02b and 05b.
- 03-5's intercept (0.375) is just the maintenance cost divided by the ATP
  yield, 9/24, so that part reads back a number that was set by hand. Only the
  slope is independent. The 8 point checks are closer to 6.
- 02b-1 is the one outside result that goes the project's way. Heyman's data
  agree with the model about which product each oxygen level favours, butanediol
  low and acetoin high. The direction holds even though the size does not.
- memote scores the model at 85.6% overall, and 98.2% on consistency, which is
  the section covering mass balance and energy from nothing. That independently
  backs up 03-7. Report in `iYO844_memote_report.html`. This grades iYO844, not
  the analysis here.
- 03-11 is where the stoichiometry gets checked directly. With growth and
  maintenance switched off, the model needs exactly 1 O2 per glucose for acetoin
  and 0.5 for butanediol, the same as the hand NADH balance. That is where the
  2x in 01 comes from.
- 03-8 passes at +4.3% against a +/-5% limit. It barely passes.
- 01's edge rule only drops peaks that land at the top of the oxygen grid, never
  the bottom. Every iYO844 optimum sits well inside the grid so nothing is wrong
  with the numbers here, but 06-E found that the same rule would have reported
  nonsense for iBsu1147. 06-E filters both ends.
- 03-10 is a saved lookup, not a live query. The dated screenshots are in
  `gene_check_GB03/`, one per gene, with the URL visible in each. L-13 in
  `Logbook.md` has the accession numbers and the one match that is weak.

## The claim

In iYO844, told to maximise growth with a floor at 30-50%, the best carbon to
oxygen ratios for butanediol and acetoin sit about 2x apart. This is a result in
iYO844 and should not be called a property of B. subtilis. 06-E went looking for
the same thing in two other models of the same organism and did not find it. Rebecchi's data
backs up the idea that oxygen matters, at a glucose supply that had to be
assumed. It does not show a sharp switch and it does not test the ratio itself,
because their Table 1 never reports glucose uptake per run.
