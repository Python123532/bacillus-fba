# Logbook

This is when each pass rule and modelling decision got locked in, so anyone reading can tell which checks were real predictions and which I wrote after already seeing the numbers. I put it together on 2026-12-01 from the commit history and the files.

PRE-REGISTERED, I set the rule before the check had ever been run.
POST HOC, I wrote the rule after the numbers were in. Still a real rule, just not a prediction.
DESIGN CHOICE, a modelling decision, not a pass rule.
A few entries have their own label, explained inside the entry.

---

### L-01 Script 03 point checks, pass rules
Date 2026-11-30. Label PRE-REGISTERED.

Rules set before running any of 03-4 to 03-10.

| check | rule |
|---|---|
| 03-4 Tännler batch point | within 10% of the published iYO844 numbers, 0.61 /h growth and 5.53 acetate |
| 03-5 Y_max | fitted yield within 15% of Sauer's 82 to 85 g dry cells per mol glucose |
| 03-6 maintenance | say whether ATPM 9 falls inside Tännler's error range. Either answer is useful and I said so up front |
| 03-7 energy cycles | no ATP or NADH from nothing, both at or below 1e-6 |
| 03-8 biomass weight | mass into one unit of biomass within 5% of 1000 g/mol |
| 03-9 gene rules | all three gene tags match the literature |
| 03-10 GB03 genes | all four pathway genes present in GCF_000508125.2 |

All passed. Two caveats written down at the time, not later. 03-8 only scrapes through at +4.3% against a 5% limit. And the 03-5 intercept is just maintenance divided by ATP yield, 9/24, so it reads back a number I set myself; only the slope is independent.

---

### L-02 Script 03 checks the model against itself
Date 2026-11-26, when 03 was first written as range checks, commit 2030b6c at 23:27. Entry written 2026-11-30. Label DESIGN CHOICE.

03 asks whether the model reproduces numbers it, or its builders, started from. That is self-consistency, not a test against the real world. The real outside tests are 02 (Rebecchi), 02b (Heyman) and 05b (Moes), all on data the model never saw. I added 02b on 2026-12-01.

---

### L-03 Script 02, predicting where the switch sits
Date 2026-11-30. Label PRE-REGISTERED.

The window 4.25 to 8.50 is wide enough that landing inside it would mean little, so I predicted a single number, its geometric middle, $\sqrt{4.25 \times 8.50} = 6.01$, before working out the real value.

It failed. The fitted switch is $x_0 = 7.76$, off by 29%, and 6.01 sits outside the error range. Afterwards I checked how much of the tested range the window covers: 45% on a normal axis, 22% on a log one.

Added 2026-12-02, POST HOC. That error range, 6.16 to 9.37, was built with 1.96, and I never said which interval when setting the rule. With 16 runs the usual small-sample choice is t with 14 df, 2.145, giving 6.01 to 9.52, which 6.01 lands just inside. The bootstrap range in 02-2, 5.41 to 14.19, also contains it. I keep this as a fail because that is what the script said on the first run, but honestly it fails by one method and passes by another, by a hair. 02 now prints both.

---

### L-04 Script 02, using the onset oxygen column
Date 2026-11-23, see commit. Entry written 2026-11-30. Label DESIGN CHOICE.

Rebecchi give two oxygen numbers per run, start and end. The original 02 used the start one, before any stats check existed. Commit 5d29334, 2026-11-23 18:46:31 EST, is the first appearance of 02_validation_fit.py in the repo. It already has the Rebecchi data and the line x = np.array([d[1] for d in D]), picking index 1, the onset column, with no stats check in the file yet. So the column was picked seven days before any test it affects, confirmable from the public history. This matters because the column flips the answer: the end column gives $x_0 = 3.82$, outside the window.

---

### L-05 Script 05, the oxygen level where bacteria run at half speed
Date 2026-11-29, see commit. Entry written 2026-11-30. Label DESIGN CHOICE.

$K_s = 0.003$ mmol/L, which is 3 µM. Reasoning recorded at the time: respiratory enzymes have reported half-speed points between 0.3 and 6 µM in other species, and B. subtilis has three of them, caa3, aa3 and bd (Winstedt 1998), but I found no value measured for this species.

Ks commit c04d224, 2026-11-29 00:32:09 EST. Moes entered the project on 2026-11-30 during the validation upgrades, and the first file mentioning Moes, 05b_external_checks.py, lands 2026-12-01. The word Moes appears in no committed version of 05_reservoir_coupling.py, and the comment beside Ks_bacteria = 0.003 in c04d224 cites the enzyme literature. So the order is in the public history, two days apart, without taking my word for it.

Why the order matters: Moes measured the product switch at 2.8 µM, close to this Ks. Had I picked Ks after reading Moes, the Moes check would be tuning, not testing. I did not. Also, the Moes check failed by its own rule, which is hard to do if you rigged it.

---

### L-06 Script 05b, the Moes point check
Date 2026-11-30. Label PRE-REGISTERED.

Rule set before running: the model's butanediol-to-acetoin switch had to land within 3x of the 90 ppb Moes measured. I picked 3x over 10x deliberately, since 10x passes almost anything.

Failed. The model switches at 458 ppb, 5.09x off.

Caveat: the model's switch is where butanediol and acetoin capacity cross, each computed alone, while Moes measured what cells actually excreted. Not quite the same thing, so I would not lean hard on this either way.

---

### L-07 Script 01b, range and loop checks
Date 2026-11-30. Label PRE-REGISTERED.

Rules set before running: maximising growth should give a minimum product flux of 0, and blocking internal loops should not move the answer by more than 1e-6.

Both passed, the first more strongly than asked. At full growth the maximum flux is also 0, so the products are not merely optional, they are impossible until growth is given up. Capacity appears only as the floor drops: butanediol goes 0, then 6.03, then 9.34 at floors of 100, 95 and 50%.

---

### L-08 Script 01b, internal prices
Date 2026-11-30. Label DESIGN CHOICE, negative result.

Does the internal glucose-to-oxygen price ratio shift as oxygen crosses the best point? Run with growth as the objective on purpose, since with the product as objective a peak is a boundary by definition and the test would prove nothing.

The ratio sits flat at 0.4444 from oxygen 1 through 12, straight through both optima, and only moves at 16. So the ridge is not a boundary between two metabolic regimes and I cannot claim it is. Varma 1993 and Edwards 2001 are cited for the method only.

---

### L-09 Script 06-C, the growth floor band
Date 2026-11-30. Label POST HOC, not a prediction.

I wrote the 10% band, 1.80 to 2.20, after already knowing the 70% and 90% results, 2.43x and 3.02x. A real rule, but the model was not asked to hit it in advance. By it, 30% and 50% pass, 70% and 90% fail. This is never called pre-registered anywhere; the script prints it as POST HOC.

---

### L-10 Script 02-6, the mixed strategy reading
Date 2026-11-30. Label POST HOC.

The RQ test, set in advance, failed: the predicted CO2-out to O2-in ratio never reaches the 1.8 to 2.5 Rebecchi measured, in either column.

Then I noticed 1.8 to 2.5 sits between what the model predicts maximising growth, around 1.1, and maximising butanediol, 4.4 to 10.4, which would fit real cells doing a bit of both. But I noticed it only after seeing the failure, so it explains the gap instead of predicting it. The output prints it as POST HOC.

---

### L-11 Where the saved outputs came from
Date 2026-12-01. Label DISCLOSURE, resolved.

The saved .txt outputs, fine.json and coupling.json were first made on a different machine from the one this project lives on, so nobody could tell whether the numbers reproduce elsewhere.

Closed 2026-12-01. I ran every script start to finish on my own machine and matched the saved results. 06-E and 02b were added last and run separately; both matched to the digit. 03 was run again on 2026-12-02 after 03-11 was added. Versions are in requirements.txt: Python 3.14.6 on Windows, cobra 0.32.1, GLPK.

How I checked, around 22:30. I cloned the repo fresh from GitHub into a new folder so the baseline was the committed files, ran 01 and 05, the only two scripts that write data files, then git status. Neither fine.json nor coupling.json came up modified, so both were byte-identical to the versions committed on 2026-11-23 and 2026-11-29. The same check confirmed the model file: certutil gives 77d071d179ebecfe59fa16db1ef112391070e0b05c8e18421d89ab1c51af9855 for models2/iYO844.json, matching CHECKSUMS.txt.

What it does not cover. Only 01 and 05 write data files, so only those two are tested this way. The 02, 03 and 06 in the repo then were older versions from before the validation upgrades. Git also flags every text file as modified because the working copies use Unix line endings and my machine converts to Windows ones, which is formatting, not content; git diff --stat shows real changes in only five files, all validation upgrades waiting to be pushed.

---

### L-12 Where the model came from
Date 2026-11-23, commit 5d29334 at 18:46:31 EST, when models2/iYO844.json entered the repo. Label DESIGN CHOICE.

models2/iYO844.json is the BiGG copy, SHA-256 77d071d179ebecfe59fa16db1ef112391070e0b05c8e18421d89ab1c51af9855.

I tried the BioModels copy, MODEL1507180013, first and threw it out: all 224 exchange reactions left open, growth of 1.58 /h (roughly 3x real), and negative butanediol flux. Recorded in CHECKSUMS.txt. Check the hash before trusting any number in here.

---

### L-13 GB03 pathway gene check
Date 2026-12-01. Label EVIDENCE for check 03-10.

I checked that the acetoin and butanediol genes are annotated in GB03, the strain my hydroponic idea depends on. NCBI Datasets API, assembly GCF_000508125.2, replicon NZ_CP049904.1, one search per gene. Screenshots with the URL visible are in gene_check_GB03, named by gene. Base URL: https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/GCF_000508125.2/annotation_report?search_text=QUERY

| search_text | symbol | locus_tag | protein | aa | range | strand |
|---|---|---|---|---|---|---|
| alsS | alsS | V753_RS16700 | WP_007407527.1 | 570 | 3410810-3412522 | minus |
| alsR | alsR | V753_RS16705 | WP_007407528.1 | 302 | 3412679-3413587 | plus |
| acetolactate+decarboxylase | budA | V753_RS16695 | WP_003151318.1 | 255 | 3409982-3410749 | minus |
| 2%2C3-butanediol+dehydrogenase | none | V753_RS03215 | WP_007408876.1 | 346 | 616881-617921 | minus |

Every search returned exactly one hit, so nothing needed sorting by hand. budA, alsS and alsR sit adjacent from 3409982 to 3413587, in the order decarboxylase, synthase, regulator, the same layout described in B. subtilis. The butanediol dehydrogenase is at 616881, far away and not part of that block.

Limit: the dehydrogenase record has no gene name and searching bdhA finds nothing, so I identify it by product description and protein accession WP_007408876.1, not a name match. It is the weakest of the four.

Timing: the lookup was done 2026-11-30 and typed into check 03-10, whose rule was set before looking (L-01). This entry is the screenshot record of that same lookup, taken 2026-12-01. It adds evidence, not a new test.

Scope: it confirms the genes are annotated, nothing about whether they are switched on or carrying flux. No parameter changed because of it. The model is still iYO844, which is B. subtilis 168, used unchanged.

Citation. National Center for Biotechnology Information. NCBI Datasets genome annotation report for assembly GCF_000508125.2 (Bacillus velezensis GB03). National Library of Medicine, Bethesda MD. Accessed 1 December 2026. https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000508125.2/

---

### L-14 The conflict criterion changed twice
Date 2026-11-30. Label POST HOC.

On record because it is the first thing anyone should ask about. How 05 decides whether there is a conflict was not the first thing I tried.

Version 1, argmax. Find the aeration rate giving the most butanediol, then ask whether the roots have enough oxygen there. Conflict rate 96%. That number was wrong, and the problem was the method, not the biology: when butanediol is flat across a stretch of aeration rates, the first maximum found is the lowest one, which is also the lowest oxygen, so the roots are starving there by construction.

Version 2, retention. Ask instead how much of the peak butanediol survives at the lowest aeration the roots can live with. Conflict rate dropped from 96% to about 70%, and to 73% in the final run once the aeration grid was widened.

Version 3, adding the glucose axis in STEP 6. This changed the conclusion, not the criterion. Before STEP 6 the story was that everything turns on q_max. After it, below glucose 5 every q_max tested conflicts, including 4.56 which never conflicts at glucose 10, and above glucose 15 almost nothing does. So carbon supply matters at least as much as q_max.

The reported number is 88 of 120, 73%, from version 2. It comes from STEP 4, which runs at glucose 10 only, where conflict means keeping less than 95% of max butanediol while the roots are safe. The worst of the 120 still keeps 78.5% and the typical one about 93%, so losses at glucose 10 are small. The big losses appear at low glucose in STEP 6, where glucose 3 and below keeps 53 to 79%.

Why version 2 and not version 1: the tie-breaking bias above is a flaw visible in the method without looking at either answer. It is not that 70% looked better than 96%. But I only noticed it after running version 1 and seeing a number that felt too clean, so this stays POST HOC.

---

### L-15 Second model control, 06-E
Date 2026-12-01. Label PRE-REGISTERED.

Everything here runs on iYO844, and if the 2x separation is a quirk of that one model rather than biology, nothing else would catch it. 06-E runs 01's sweep unchanged on two other B. subtilis models, iBsu1147 and iBB1018, from the GEMcompare collection. Rule set before running: if the separation in either lands inside 1.80 to 2.20, the same band as 06-C, the result carries over. Anything else is a fail.

It failed in both, for different reasons.

iBsu1147 (Hao et al. 2013) gives 1.193x, from only 3 of the 18 glucose rows. At most glucose levels butanediol has no optimum: it keeps climbing as oxygen falls, still rising at an oxygen uptake of 0.02 at glucose 10 and 15. A real peak appears only at low glucose, around oxygen 0.42 at glucose 5. So 15 rows were thrown out and the three left are not much to stand on.

iBB1018 (Blazquez et al. 2023) cannot be tested. It makes no acetoin that leaves the cell anywhere on the grid. The pathway is present, ACLS and ACLDC both there, but the only membrane-crossing reaction runs inwards, so acetoin has no way out. That is a gap in how the model was built, not biology, but the comparison cannot be made in it at all.

What this means: I have looked for the 2x separation in two other models and found it in neither. It is a result in iYO844, not a property of B. subtilis.

It also exposed a bug of mine. The edge rule in 01 throws out peaks at the top of the oxygen grid but never the bottom. That never mattered for iYO844, where every optimum sits well inside the grid, but it would have quietly reported nonsense for iBsu1147. 06-E filters both ends.

---

### L-16 Second outside dataset, Heyman 2019
Date 2026-12-01. Label POST HOC.

Validation was the thinnest part of the project: two outside tests, Rebecchi in 02 and Moes in 05b, and Moes failed. 02b adds a third. Heyman, Lamm, Tulke, Regestein and Buchs 2019, Microb Cell Fact 18:78, doi 10.1186/s12934-019-1126-9, open access. They grew Bacillus licheniformis DSM 8785 in shake flasks and varied oxygen supply by changing fill volume. The numbers used are quoted in their text, so nothing was read off a figure by hand.

Why POST HOC: I read their numbers before writing the pass rule. The comparison is real but is not a prediction, and the output labels it that way.

02b-1 direction. PASS. Over an oxygen supply of 4 to 16 mmol/L/h their butanediol falls from 80 to 65 g/L while acetoin climbs from 2 to 28 g/L. The model says butanediol wants the higher carbon to oxygen ratio, meaning less oxygen, and acetoin the lower. They agree on which product each oxygen level favours. This is the first outside result backing the mechanism, not just the trend.

02b-2 size of the gap. FAIL. Butanediol falls across their whole range, so its best oxygen is at or below 4; acetoin climbs across the whole range, so its best is at or above 16. That puts the separation at 4x or more against the model's 1.986x. By the 1.80 to 2.20 band used in 06-C and 06-E that fails, and the model under-predicts the gap.

What it cannot do: B. licheniformis is not B. subtilis, the same cross-species weakness Rebecchi has. Their oxygen axis is what the flask can deliver, not what a cell takes up. They report end-of-batch g/L against the model's fluxes, so only direction and ratio survive. Neither optimum sits inside their tested window, so 4x is a floor, not a measurement. Glucose supply is not matched.

---

### L-17 Model quality report
Date 2026-12-01. Label DESIGN CHOICE, external corroboration.

I ran memote on the model, on the same Windows 11 machine with Python 3.14.6 that made the other outputs. memote is the standard quality scorecard for genome-scale models, so it says whether iYO844 is sound to build on, not whether my analysis is right.

Total 85.6%. By section: consistency 98.2%, reaction annotation 82.4%, SBO terms 81.8%, metabolite annotation 79.6%, gene annotation 36.7%. Saved as iYO844_memote_report.html.

Consistency is the figure that matters here. It covers stoichiometric consistency, mass and charge balance, and whether the model can make energy from nothing. At 98.2% it independently backs 03-7, which tested the same thing and passed. The low gene annotation score is missing links to outside databases, which affects nothing here since no result depends on gene IDs.

Technical note: memote reads SBML, so the report came from an SBML export of models2/iYO844.json produced with cobra. The export has a different hash because it is a different format; the 1250 reactions and the metabolites came across unchanged. It was deleted after the run, so it is not in the repo.

---

### L-18 Check 03-11, oxygen per glucose against the NADH balance
Date 2026-12-02. Label PREDICTION DATED IN ADVANCE, answer seen before the check was written.

The prediction is from 2026-11-24, when I worked the pathway out by hand. Glycolysis makes 2 NADH per glucose. Acetoin uses none of it, so the cell needs 1 O2 per glucose; butanediol uses one NADH in its last step, so it needs 0.5. That is where the 2.000 printed by 01 comes from.

03-11 checks it in the model: growth and maintenance off so the model only has to make the product, the product pinned at its maximum, and the model asked for the least oxygen. Pass rule, both within 1e-6 of 1 and 0.5. PASSED, 1.0000 and 0.5000, ratio 2.0000.

Order of events. Before 03-11 existed, a quick version was run once on 2026-12-02 and showed the same two numbers. The predicted values could not be tuned, being fixed on 11-24, but I did see the answer before writing the check into 03. The first scripted version then failed: it let the product slip by 1e-6 instead of pinning it, so oxygen came out about 5e-6 short of the hand values. Solver noise, not chemistry. I fixed the method by pinning the product and left the 1e-6 rule alone.

Why it matters: 01 shows the 2x gap across the whole sweep, 03-11 shows it comes straight from the reaction recipes, which is what the hand calculation said.

---

### L-19 Falsifiers 1 and 3 scored by 03b
Date 2026-12-03. Label POST HOC.

The three falsifiers were in the Research Plan on 11-20, but no exact pass rule was written down then, so I wrote them today after a quick look at the numbers. That makes them post hoc.

Falsifier 1: the acetoin to butanediol ratio should climb toward 1 as oxygen rises. Rule, at every glucose level the ratio at the top oxygen is higher than at the lowest and ends within 5% of 1. Uses fine.json from 01. At glucose 3 there is no solution at O2 0.5 (growth is 0), so the script uses the next step, 0.75, and says so. PASSED, about 0.35 at low oxygen to 1.00 to 1.03 at the top.

Falsifier 3: capacity per glucose at a fixed carbon to oxygen ratio should not change with scale when maintenance is negligible. Rule, spread under 10% across glucose 3, 5, 10, 15 and 20 at O2 per glucose of 0.25, 0.5, 0.75 and 1, with maintenance and growth set to 0 as the plan specifies. PASSED, 0.00% spread. That is close to guaranteed in a linear model with no fixed costs, so it is more a setup check than strong evidence.

Same test with maintenance back at 9, not scored. Spread is 47% at O2 per glucose 0.25, all from glucose 3 dropping to 0.5 per glucose while the rest sit at 0.944; at 0.5 and up it is 0%. The fixed cost only bites at low glucose and low oxygen. The plan already allowed capacity to change "except through fixed terms such as maintenance ATP", so this is what it expected.

Falsifier 2 is not scored. The plan said "a percentage" without a number, and picking one now would be post hoc in the worst way.

Also logged today: Goto et al. (1996) found no lettuce growth difference from 2.1 to 16.8 mg/L dissolved oxygen, so the 3 mg/L root threshold in 05 is strict and the reservoir conflict is likely an overestimate.

---

### L-20 Figure output for printing
Date 2026-12-04. Label DESIGN CHOICE.

Raised 07_figures.py DPI from 220 to 300 so the poster figures print above 300 dpi at their size on the board. Fixed the Fig 4 x-axis label from gCDW to gDW to match the units used everywhere else. Neither change touches figure content, data or layout, since matplotlib font sizes scale with figsize, not dpi. Regenerated all six figures from the existing fine.json and coupling.json.

---

## Summary table

| entry | subject | date | label |
|---|---|---|---|
| L-01 | 03 point check rules | 2026-11-30 | PRE-REGISTERED, passed |
| L-02 | 03 checks the model against itself | 2026-11-26 | DESIGN CHOICE |
| L-03 | 02 point prediction | 2026-11-30 | PRE-REGISTERED, failed, passes with a t interval |
| L-04 | 02 onset column | 2026-11-23 | DESIGN CHOICE, commit verified |
| L-05 | 05 Ks value | 2026-11-29 | DESIGN CHOICE, Ks commit verified |
| L-06 | 05b Moes 3x rule | 2026-11-30 | PRE-REGISTERED, failed |
| L-07 | 01b range and loop checks | 2026-11-30 | PRE-REGISTERED, passed |
| L-08 | 01b internal prices | 2026-11-30 | DESIGN CHOICE, negative |
| L-09 | 06-C 10% band | 2026-11-30 | POST HOC |
| L-10 | 02-6 mixed strategy | 2026-11-30 | POST HOC |
| L-11 | where outputs came from | 2026-12-01 | DISCLOSURE, resolved |
| L-12 | where the model came from | 2026-11-23 | DESIGN CHOICE |
| L-13 | NCBI gene check | 2026-12-01 | EVIDENCE for 03-10 |
| L-14 | conflict criterion changed twice | 2026-11-30 | POST HOC |
| L-15 | second model control | 2026-12-01 | PRE-REGISTERED, failed |
| L-16 | Heyman second dataset | 2026-12-01 | POST HOC, direction passed, size failed |
| L-17 | memote quality report | 2026-12-01 | DESIGN CHOICE, 85.6% |
| L-18 | 03-11 O2 per glucose | 2026-12-02 | prediction dated in advance, passed |
| L-19 | 03b falsifiers 1 and 3 | 2026-12-03 | POST HOC, both passed, 3 only with maintenance off |
| L-20 | figure output for printing | 2026-12-04 | DESIGN CHOICE |

## Day by day

A plain summary of what happened each day. Written 2026-12-05 from the commit history, the files, and my own recollection for the days with no commits. It is a reconstruction, not a diary kept at the time. Days marked "from memory" have no commit behind them. Times are local (America/New_York); GitHub shows commit stamps in UTC, so several appear a day later there. AI use is noted per day; the full account is in AI_Usage_Disclosure.md.

**Nov 20.** Research Plan submitted: question, hypothesis, falsifiers.

**Nov 21 to 22.** From memory. Set up the environment, Python 3.14.6 with COBRApy on GLPK, and chose the model. Worked out how the outside validation would be done and settled on the methodology before writing any of it. Claude advised on what to include and leave out, and I went several rounds with it on the wording of the claim; it pushed back on my first three versions for being too broad. I wrote and edited every version myself.

**Nov 23, 18:46.** Project started in code. iYO844 downloaded into models2/, SHA-256 recorded, loaded in COBRApy. First fine sweep and the Rebecchi validation fit written. Committed 01_sweep_fine.py, 02_validation_fit.py, fine.json and the model, with the message "Day 1: model loaded, sweep and validation reproduce targets." Claude helped me find bugs in 01 and 02 that I then isolated and fixed. See L-04 and L-12.

**Nov 24, 14:32.** Worked the NADH balance by hand: acetoin needs 1 mol O2 per mol glucose, butanediol 0.5, so butanediol's best C:O should be about 2x acetoin's. Mine, not AI; the stoichiometry and NADH balance were not something I used Claude for. Logged the day after the first sweep, so it is a stoichiometric expectation, not a prediction made before seeing data. Code notes updated.

**Nov 25.** From memory. Claude proposed which papers mattered for the sanity-check benchmarks, mainly Sauer and Tannler. I read each one properly rather than skimming, checking the numbers against the tables and figures in the papers themselves. Also went back over the hand calculation until I could derive it without looking.

**Nov 26, 23:27 to 23:46.** Script 03 written, as range checks only, then the code notes and the saved output. Claude flagged fragility in it, including solver tolerance differences and the medium being replaced wholesale. See L-02.

**Nov 27 to 28.** From memory. Two long days on the reservoir model. I asked Claude to explain the ODE, kLa, Michaelis-Menten uptake and bisection, and to list alternatives, then chose the original methods myself because the alternatives were worse for this case. Also tracked down where every parameter would come from: root uptake and the oxygen floor from Chun and Takakura, bacterial uptake from Hu, the bacterial half-saturation range from Winstedt, saturation from the USGS tables.

**Nov 29, 00:32.** Reservoir coupling written. 05_reservoir_coupling.py and coupling.json committed, and the oxygen level where the bacteria run at half speed was set. Claude generated Steps 2 and 3 and parts of Step 4 after my own attempts failed; I wrote Step 1 and Steps 5 and 6 and can explain all of it line by line. While reviewing the generated code I found it had used the wrong root oxygen values, and corrected them. See L-05.

**Nov 30, 10:19 to 12:07.** The main rule-setting day, seven commits. Pass rules written and dated for 03's point checks, 02's switch point, 05b's Moes check, 01b's range, loop and price checks, 06-C's growth floor band and 02-6. The reservoir conflict criterion also changed on this day. 06_controls.py and 07_figures.py first appear. Claude suggested statistical methods and alternatives; I chose the logistic fit, bootstrap and AIC myself. See L-01, L-03, L-06 through L-10, and L-14.

**Dec 1, 23:38.** The largest commit of the project. Robustness checks (01b), the full validation and Heyman scripts with their outputs, the second model control (06-E) on iBsu1147 and iBB1018, the memote report, and the first version of this logbook. Claude had the biomass bounds wrong in 06; my own lower bound was wrong too, so I worked out the correct one and had it checked. See L-11, L-13, L-15, L-16, L-17.

**Dec 2.** Check 03-11 added: minimum oxygen per glucose with growth and maintenance off comes out exactly 0.50 and 1.00, matching the Nov 24 hand calculation. Stale validation line fixed, citations added, Fig 4 retitled, Fig 6 added. Work continued late into the evening on 02, 02b, 03, 06 and 06e. See L-18.

**Dec 3.** Poster graphics scripts committed: Claude wrote 08_molecule_models.py, 09_equations.py, 10_poster_layout.py and the reservoir diagram SVG. Its first 2,3-butanediol image was the wrong stereoisomer (meso); I questioned it because it looked wrong against what I had seen, and it was corrected to (2R,3R). Later that morning 03b was written, by me, with Claude's help to score the hypothesis falsifiers: falsifier 1 passes, falsifier 3 passes only with maintenance off, falsifier 2 cannot be scored because the plan set no threshold. I ran it and checked its output against fine.json and the hypothesis. See L-19.

**Dec 4.** Figure output raised to 300 dpi for printing and the Fig 4 axis corrected from gCDW to gDW. All six figures regenerated at 13:30. Poster finalised and exported to PDF at 48 x 36 inches. See L-20.

**Dec 5, 21:18.** Poster printed. Local work merged with the earlier GitHub web uploads and pushed, so the committed script, data files and figures all match the printed board.
