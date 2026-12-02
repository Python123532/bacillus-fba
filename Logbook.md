# Logbook

Records when each pass rule and modelling decision was fixed, so anyone reading can
tell which checks were real predictions and which were written after the numbers
were already in. Put together on 2026-12-01 from the commit history and the files.

PRE-REGISTERED, the rule was set before the check had ever been run.
POST HOC, the rule was written after the numbers were known. Still a stated rule,
just not a prediction.
DESIGN CHOICE, a modelling decision rather than a pass rule.

---

### L-01 Script 03 point checks, pass rules

Date 2026-11-30
Label PRE-REGISTERED

Rules set before any of 03-4 to 03-10 had been run.

| check | rule |
|---|---|
| 03-4 Tännler batch point | get within 10% of the published iYO844 numbers, 0.61 /h growth and 5.53 acetate |
| 03-5 Y_max | fitted yield within 15% of Sauer's 82 to 85 g dry cells per mol glucose |
| 03-6 maintenance | say whether ATPM 9 falls inside Tännler's error range. Either answer is useful and I said so up front |
| 03-7 energy cycles | the model cannot make ATP or NADH out of nothing, so both should come out at or below 1e-6 |
| 03-8 biomass weight | the mass going into one unit of biomass should be within 5% of 1000 g/mol |
| 03-9 gene rules | all three gene tags match what the literature says |
| 03-10 GB03 genes | all four pathway genes present in GCF_000508125.2 |

All passed. Two things I wrote down with the result rather than later. 03-8 scrapes
through at +4.3% against a 5% limit. And the 03-5 intercept is just the maintenance
cost divided by the ATP yield, 9/24, so that part only reads back a number I set.
Only the slope is independent.

---

### L-02 Script 03 checks the model against itself

Date 2026-11-26, when 03 was first written as range checks, commit 2030b6c at 23:27.
Entry written 2026-11-30.
Label DESIGN CHOICE

03 asks whether the model reproduces numbers it or its curators built it from. That
is self-consistency, not a test against the real world. The real outside tests in
the project are 02 (Rebecchi), 02b (Heyman) and 05b (Moes), all using data the model
never saw. 02b was added on 2026-12-01.

---

### L-03 Script 02, predicting where the switch sits

Date 2026-11-30
Label PRE-REGISTERED

The window 4.25 to 8.50 is wide enough that landing inside it would not mean much.
So I picked a single number to predict instead, the geometric middle of that window,
$\sqrt{4.25 \times 8.50} = 6.01$. Chose it before working out the real value.

FAILED. The fitted switch point is $x_0 = 7.76$, off by 29%, and 6.01 sits outside
the error range. Afterwards I measured how much of the tested range the window
covers, 45% on a normal axis and 22% on a log one.

---

### L-04 Script 02, using the onset oxygen column

Date 2026-11-23, see commit below. Entry written 2026-11-30.
Label DESIGN CHOICE

Rebecchi give two oxygen numbers per run, one at the start and one at the end. The
original 02 script used the start one, and that was before any statistics check
existed.

Commit 5d29334, 2026-11-23 18:46:31 EST.

That commit is the first time 02_validation_fit.py shows up in the repo. It already
has the Rebecchi data and the line x = np.array([d[1] for d in D]), which picks index
1, the onset column. There is no statistics check in the file at that point. So the
column was chosen seven days before any test it affects, and anyone can confirm that
from the public history.

This matters because the column flips the answer. Using the end column instead gives
$x_0 = 3.82$, outside the window.

---

### L-05 Script 05, the oxygen level where bacteria run at half speed

Date 2026-11-29, see commit below. Entry written 2026-11-30.
Label DESIGN CHOICE

$K_s = 0.003$ mmol/L, which is 3 µM.

What I wrote down at the time. The enzymes bacteria use to breathe have reported
half-speed points between 0.3 and 6 µM, measured in other species. B. subtilis has
three of these enzymes, caa3, aa3 and bd (Winstedt 1998), but I could not find a
number measured for this species.

Ks commit c04d224, 2026-11-29 00:32:09 EST.

Moes commit, the 2026-12-01 commit that adds 05b_external_checks.py to the repo.
Moes came into the project on 2026-11-30, during the validation upgrades.

The word Moes appears in no committed version of 05_reservoir_coupling.py. The
comment sitting next to Ks_bacteria = 0.003 in commit c04d224 cites the enzyme
literature, not Moes. So the whole timeline is in the public history. Ks lands on
2026-11-29 and the first file in the repo that mentions Moes lands on 2026-12-01,
two days later. Anyone can check the order without taking my word for it.

Why the order matters. Moes measured the product switch at 2.8 µM, which is close to
this Ks. If I had picked Ks after reading Moes, the Moes check would be me tuning the
model to match, not testing it. I didn't, and the reasoning on record is the enzyme
literature.

Also worth saying, the Moes check failed by its own rule, which is hard to square
with having been rigged to pass.

---

### L-06 Script 05b, the Moes point check

Date 2026-11-30
Label PRE-REGISTERED

Rule chosen before running. The oxygen level where the model switches from
butanediol to acetoin should be within 3x of the 90 ppb Moes measured. I went with
3x rather than 10x, which would have been so loose it proved nothing.

FAILED. Model switches at 458 ppb, 5.09x off.

---

### L-07 Script 01b, range and loop checks

Date 2026-11-30
Label PRE-REGISTERED

Rules set before running. When the model is told to maximise growth, the smallest
possible product flux should be 0. And blocking internal loops should not change the
answer by more than 1e-6.

Both passed, and the first one came back stronger than the rule asked for. At full
growth the largest possible flux is also 0, so the products aren't just optional,
they're impossible until growth is given up. Capacity only shows up as the growth
floor drops. Butanediol goes 0, then 6.03, then 9.34 at floors of 100, 95 and 50%.

---

### L-08 Script 01b, internal prices

Date 2026-11-30
Label DESIGN CHOICE, negative result

The question. The model puts an internal price on each input. Does the glucose to
oxygen price ratio shift as oxygen crosses the best point? Ran it with growth as the
objective on purpose, because with the product as the objective a peak is a boundary
by definition and the test would prove nothing.

The ratio sits flat at 0.4444 from oxygen 1 through 12, straight through both optima,
and only moves at 16. So the ridge is not at a boundary between two metabolic
regimes, and there is no claim available there. Varma 1993 and Edwards 2001 are cited
for the method only.

---

### L-09 Script 06-C, the growth floor band

Date 2026-11-30
Label POST HOC, not a prediction

The 10% band, 1.80 to 2.20, got written down after I already knew the 70% and 90%
results, 2.43x and 3.02x. It is a stated rule, not something the model was asked to
hit beforehand.

By it, 30% and 50% pass, 70% and 90% fail.

Do not call this one pre-registered anywhere. The script prints it as POST HOC.

---

### L-10 Script 02-6, the mixed strategy reading

Date 2026-11-30
Label POST HOC

The RQ test, set in advance, failed. The predicted ratio of CO2 out to O2 in never
reaches the 1.8 to 2.5 Rebecchi measured, in either column.

Then I noticed 1.8 to 2.5 sits between what the model predicts when maximising growth,
around 1.1, and what it predicts when maximising butanediol, 4.4 to 10.4. That would
fit real cells doing a bit of both. But I only noticed it after seeing the failure, so
it explains the gap rather than predicting it. Printed as POST HOC in the output too.

---

### L-11 Where the saved outputs came from

Date 2026-12-01
Label DISCLOSURE, resolved

The saved .txt outputs, fine.json and coupling.json were first produced on a machine
other than the one this project lives on. That was a gap, because nobody could tell
whether the numbers would come out the same anywhere else.

Closed on 2026-12-01. I ran all ten scripts start to finish on my own machine and
got the same results as the saved ones. 06-E and 02b were added last and run
separately, and both outputs matched to the digit. The package versions for that machine are in
requirements.txt: Python 3.14.6 on Windows, cobra 0.32.1, with GLPK as the solver.

How I checked, on 2026-12-01 at around 22:30. Cloned the repo fresh from GitHub into
a new folder, so the baseline was the committed files rather than a local copy of
them. Ran 01 and 05, the only two scripts that write data files. Then git status.
Neither fine.json nor coupling.json came up as modified, so both came out byte for
byte identical to the versions committed on 2026-11-23 and 2026-11-29.

The same check confirmed the model file. certutil gives
77d071d179ebecfe59fa16db1ef112391070e0b05c8e18421d89ab1c51af9855 for
models2/iYO844.json, matching CHECKSUMS.txt.

What this does not cover. Only 01 and 05 write data files, so only those two are
tested this way. The 02, 03 and 06 sitting in the repo at the time were older
versions from before the validation upgrades, so they were not part of it. Git also
flags every text file as modified because the working copies use Unix line endings
and this machine converts to Windows ones. That is formatting, not content, and
git diff --stat shows real changes in only five files, all of them the validation
upgrades waiting to be pushed.

---

### L-12 Where the model came from

Date 2026-11-23, commit 5d29334 at 18:46:31 EST, when models2/iYO844.json went into
the repo.
Label DESIGN CHOICE

models2/iYO844.json is the BiGG copy, SHA-256
77d071d179ebecfe59fa16db1ef112391070e0b05c8e18421d89ab1c51af9855.

I rejected the BioModels copy, MODEL1507180013. All 224 exchange reactions are left
open in it, growth comes out at 1.58 /h which is roughly 3x real, and butanediol flux
goes negative. Recorded in CHECKSUMS.txt. Check the hash before trusting any number
in here.

---

### L-13 GB03 pathway gene check

Date 2026-12-01
Label POST HOC

Checked that the acetoin and butanediol genes are actually annotated in GB03, the
strain the hydroponic idea depends on. Used NCBI's Datasets API against assembly
GCF_000508125.2, replicon NZ_CP049904.1, one search per gene. Screenshots with the
URL visible are in gene_check_GB03, named by gene.

Base URL
https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/GCF_000508125.2/annotation_report?search_text=QUERY

| search_text | symbol | locus_tag | protein | aa | range | strand |
|---|---|---|---|---|---|---|
| alsS | alsS | V753_RS16700 | WP_007407527.1 | 570 | 3410810-3412522 | minus |
| alsR | alsR | V753_RS16705 | WP_007407528.1 | 302 | 3412679-3413587 | plus |
| acetolactate+decarboxylase | budA | V753_RS16695 | WP_003151318.1 | 255 | 3409982-3410749 | minus |
| 2%2C3-butanediol+dehydrogenase | none | V753_RS03215 | WP_007408876.1 | 346 | 616881-617921 | minus |

Every search returned exactly one hit, so nothing needed sorting out by hand.

budA, alsS and alsR sit right next to each other, from 3409982 to 3413587, in the
order decarboxylase, synthase, regulator. Same layout as the one described in B.
subtilis. The butanediol dehydrogenase is 2.8 Mb away at 616881, nowhere near the
others.

Limit. The dehydrogenase record has no gene name attached, and searching bdhA finds
nothing. So its identification rests on the product description and the protein
accession WP_007408876.1, not on a name match. It is the weakest of the four.

Scope. Run after the modelling was finished, so POST HOC. It confirms the genes are
annotated, nothing about whether they are switched on or carrying flux. No parameter
changed because of it. The model is still iYO844, which is B. subtilis 168, used
unchanged.

Citation
National Center for Biotechnology Information. NCBI Datasets genome annotation report
for assembly GCF_000508125.2 (Bacillus velezensis GB03). National Library of
Medicine, Bethesda MD. Accessed 1 December 2026.
https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000508125.2/

---

### L-14 The conflict criterion changed twice

Date 2026-11-30
Label POST HOC

Worth putting on record because it is the first thing anyone should ask about.
The way 05 decides whether there is a conflict was not the first thing I tried.

Version 1, argmax. Find the aeration rate that gives the most butanediol, then ask
whether the roots have enough oxygen there. Conflict rate came out at 96%. That
number was wrong, and the reason is a bias in the method rather than the biology.
When butanediol is flat across a stretch of aeration rates, the first maximum found
is the lowest one, which is also the lowest oxygen, so of course the roots are
starving there. The criterion was finding the answer by construction.

Version 2, retention. Ask instead how much of the peak butanediol survives at the
lowest aeration the roots can live with. Conflict rate dropped from 96% to 70%.

Version 3, adding the glucose axis in STEP 6. This did not change the criterion, it
changed the conclusion. Before STEP 6 the story was that everything turns on q_max.
After it, the table shows that below glucose 5 every q_max tested conflicts,
including 4.56 which never conflicts at glucose 10. Above glucose 15 almost nothing
conflicts. So carbon supply matters at least as much as q_max.

The number in the results is 88 of 120, 73%, from version 2 with the glucose axis in.

Why version 2 and not version 1. The reason is the tie-breaking bias described
above, which is a flaw in the method and is visible without looking at either
answer. It is not that 70% looked better than 96%. But I only noticed the bias
after running version 1 and seeing a number that felt too clean, so this entry is
POST HOC and should not be called anything else.

---

### L-15 Second model control, 06-E

Date 2026-12-01
Label PRE-REGISTERED

Everything in this project runs on iYO844. If the 2x separation is a quirk of that
one reconstruction rather than something about the biology, nothing else here would
catch it. 06-E runs 01's sweep unchanged on two other B. subtilis models, iBsu1147
and iBB1018, taken from the GEMcompare collection.

Rule set before running. If the separation in either model lands inside 1.80 to
2.20, the same band used in 06-C, the result carries over. Anything else is a fail.

FAILED, in both, for different reasons.

iBsu1147 gives 1.193x. On top of that, butanediol has no optimum at all in this
model. Its output just keeps climbing as oxygen falls, still rising at an oxygen
uptake of 0.02, so 15 of the 18 glucose rows had to be thrown out and the three
that survive are not much to stand on.

iBB1018 cannot be tested. It makes no acetoin that leaves the cell anywhere on the
grid. The pathway is in there, ACLS and ACLDC both present, but the only reaction
crossing the membrane runs inwards only, so acetoin has no way out. That is a gap
in the reconstruction rather than biology, but it means the comparison cannot be
made in this model at all.

What this means for the claim. The 2x separation has now been looked for in two
other models and found in neither. It should be described as a result in iYO844,
not as a property of B. subtilis.

Something else this turned up. The edge rule in 01 only throws out peaks sitting at
the top of the oxygen grid, never the bottom. That never mattered for iYO844,
where every optimum is comfortably inside the grid, but it would have quietly
reported nonsense for iBsu1147. 06-E filters both ends.

---

### L-16 Second outside dataset, Heyman 2019

Date 2026-12-01
Label POST HOC

Validation was the thinnest part of the project. Only two outside tests existed,
Rebecchi in 02 and Moes in 05b, and Moes failed. 02b adds a third.

Heyman, Lamm, Tulke, Regestein and Buchs 2019, Microb Cell Fact 18:78,
doi 10.1186/s12934-019-1126-9, open access. They grew Bacillus licheniformis
DSM 8785 in shake flasks and varied the oxygen supply by changing how full the
flask was. The numbers used here are quoted in their text, so nothing was read
off a figure by hand.

Why POST HOC. I read their numbers before writing the pass rule. The comparison
is real but it is not a prediction, and it is labelled that way in the output.

02b-1 direction. PASS. Over an oxygen supply of 4 to 16 mmol/L/h their butanediol
falls from 80 to 65 g/L while acetoin climbs from 2 to 28 g/L. The model says
butanediol wants the higher carbon to oxygen ratio, meaning less oxygen, and
acetoin the lower. Both agree on which product each oxygen level favours. This is
the first outside result that supports the central idea rather than just the
trend.

02b-2 size of the gap. FAIL. Butanediol falls across their whole tested range, so
its best oxygen is at or below 4. Acetoin climbs across the whole range, so its
best is at or above 16. That puts the separation at 4x or more. The model says
1.986x. By the 1.80 to 2.20 band used in 06-C and 06-E, that fails, and the model
under-predicts the gap.

What the check cannot do. B. licheniformis is not B. subtilis, the same cross
species weakness the Rebecchi check has. Their oxygen axis is how much the flask
can deliver, not what a cell takes up. They report end of batch concentrations in
g/L against the model's fluxes, so only direction and ratio survive the gap.
Neither optimum sits inside their tested window, so 4x is a floor and not a
measurement. Glucose supply is not matched.

---

### L-17 Model quality report

Date 2026-12-01
Label DESIGN CHOICE, external corroboration

Ran memote on the model, on the same Windows 11 machine with Python 3.14.6 that
produced the other outputs. memote is the standard quality scorecard for
genome-scale reconstructions, so this says whether iYO844 is a sound model to
build on, not whether the analysis here is right.

Total score 85.6%. By section, consistency 98.2%, reaction annotation 82.4%,
SBO terms 81.8%, metabolite annotation 79.6%, gene annotation 36.7%. Report saved
as iYO844_memote_report.html.

The consistency figure is the one that matters here. It covers stoichiometric
consistency, mass and charge balance, and whether the model can make energy from
nothing. At 98.2% that independently backs up 03-7, which tested the same thing
by hand and passed.

The gene annotation score is low because many genes lack cross references to
outside databases. That affects nothing in this project, since no result depends
on gene identifiers.

One technical note. memote reads SBML, so the report was generated from an SBML
export of models2/iYO844.json produced with cobra. The export has a different
file hash from the JSON because it is a different format. The reactions, 1250 of
them, and the metabolites came across unchanged. The export was deleted after
the run, so it is not in the repo.

---

### L-18 Check 03-11, oxygen per glucose against the NADH balance

Date 2026-12-02
Label PRE-REGISTERED prediction, method fixed once

The prediction is from 2026-11-24, when I worked the pathway out by hand.
Glycolysis makes 2 NADH per glucose. Acetoin uses none of it, so the cell needs
1 O2 per glucose. Butanediol uses one NADH in its last step, so it needs 0.5. That
is where the 2.000 printed by 01 comes from.

03-11 checks it in the model. Growth and maintenance are switched off so the model
only has to make the product, the product is pinned at its maximum, and the model
is asked for the least oxygen. Pass rule, both within 1e-6 of 1 and 0.5.

PASSED. 1.0000 and 0.5000, ratio 2.0000.

How it got here, in order. Before 03-11 existed, a quick version of the test was
run once on 2026-12-02 and showed the same two numbers. The predicted values could
not be tuned, they were fixed on 11-24, but I did see the answer before the check
was written into 03. The first scripted version then failed, because it let the
product slip by 1e-6 instead of pinning it, which let the oxygen come out about
5e-6 short of the hand values. That is solver noise, not chemistry. I fixed the
method by pinning the product and left the 1e-6 rule as it was.

Why it matters. 01 shows the 2x gap at the level of the whole sweep. 03-11 shows
it comes straight from the reaction recipes, which is what the hand calculation
said it should.

---

## Summary table

| entry | subject | date | label |
|---|---|---|---|
| L-01 | 03 point check rules | 2026-11-30 | PRE-REGISTERED, passed |
| L-02 | 03 checks the model against itself | 2026-11-26 | DESIGN CHOICE |
| L-03 | 02 point prediction | 2026-11-30 | PRE-REGISTERED, failed |
| L-04 | 02 onset column | 2026-11-23 | DESIGN CHOICE, commit verified |
| L-05 | 05 Ks value | 2026-11-29 | DESIGN CHOICE, Ks commit verified |
| L-06 | 05b Moes 3x rule | 2026-11-30 | PRE-REGISTERED, failed |
| L-07 | 01b range and loop checks | 2026-11-30 | PRE-REGISTERED, passed |
| L-08 | 01b internal prices | 2026-11-30 | DESIGN CHOICE, negative |
| L-09 | 06-C 10% band | 2026-11-30 | POST HOC |
| L-10 | 02-6 mixed strategy | 2026-11-30 | POST HOC |
| L-11 | where outputs came from | 2026-12-01 | DISCLOSURE, resolved |
| L-12 | where the model came from | 2026-11-23 | DESIGN CHOICE |
| L-13 | NCBI gene check | 2026-12-01 | POST HOC |
| L-14 | conflict criterion changed twice | 2026-11-30 | POST HOC |
| L-15 | second model control | 2026-12-01 | PRE-REGISTERED, failed |
| L-16 | Heyman second dataset | 2026-12-01 | POST HOC, direction passed, size failed |
| L-17 | memote quality report | 2026-12-01 | DESIGN CHOICE, 85.6% |
| L-18 | 03-11 O2 per glucose | 2026-12-02 | PRE-REGISTERED prediction, passed |
