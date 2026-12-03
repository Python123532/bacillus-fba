# Code notes

Block by block walkthrough of every script, in run order, saying what each piece
does and why it is written that way.

# 01_sweep_fine.py: code notes

## Imports

Imports cobra, numpy, json, and warnings. numpy is saved as np so it's easier to call. The model isn't imported here. It gets loaded in its own block below.

## Warning filter

Tells Python to ignore all warnings. cobra spits out a lot of solver and SBML noise on every call and it would bury the printed results.

## Constants (BD, AC)

BD and AC are strings with the exchange reaction IDs EX_btd_RR_e (butanediol) and EX_actn__R_e (acetoin). They aren't loaded from the model and they aren't paths. Cobra uses the IDs to look up the reactions.

## Load model

Loads the BiGG copy of the B. subtilis model, iYO844, from models2/, which is a folder of bacterial models I'm using. I don't use the BioModels copy because its exchange bounds are left open.

## Biomass reaction (bio)

Finds every reaction with a nonzero objective coefficient and takes the first one. The model should only have one, the biomass reaction, so [0] is safe because the list has one item. If it ever had more than one, [0] would pick one without telling me.

## Starting medium (base)

Makes a copy of the model's medium so the original doesn't get changed. Every run starts from this copy.

## Grids and results dict (glcs, o2s, res)

glcs and o2s are numpy arrays made with np.arange, not Python ranges. np.arange takes a float step (0.25 for oxygen) and range doesn't. res holds them as plain lists using .tolist(), and has empty lists for butanediol, acetoin, and mu (the maximum growth rate).

## Outer loop (glucose)

Loops through every glucose value. Three arrays get made here. rb holds butanediol production at each oxygen level, ra holds acetoin production at each oxygen level, and rm holds the growth rates, one per oxygen level, for the current glucose value.

## Inner loop (oxygen): set medium and solve growth

Makes md, a copy of base, for use inside this loop. base stays unchanged for the outer loop. md gets the current glucose and oxygen values written into it as floats. The medium is then set on m from md. That change only exists in memory while the script runs.

The lower bound of the biomass reaction is saved as lo. The objective is set to bio, so the solver maximizes growth and finds the highest growth rate the model allows under the current medium. The result is saved to s.

Every pass, mu gets appended to rm and vals is reset to []. vals holds the two product results for the current oxygen level. The status only changes the value of mu: it's the solver's objective value if the status is optimal, and 0.0 if not.

## Inner loop: solve products with growth floor

Another loop over the two targets, BD and AC. It sets the lower bound of the biomass reaction to half of the maximum growth found above. That floor keeps growth at 50% of its max, so the bacteria can't put everything into product. The 50% is an assumption I made, not something I measured. t is then saved from solving for each target with that growth floor.

## Store results and reset objective

Inside the product loop, vals.append adds each product value if the solver found an optimal answer, and np.nan if it didn't. After the product loop the lower bound goes back to lo, its original value.

After the oxygen loop finishes for a glucose level, rb and ra get added to res. That's once per glucose level, not once per oxygen level. mu is already in rm from the inner loop.

## Save to JSON

Saves the results as a JSON file. JSON can't handle numpy arrays, so they get converted first.

## Edge rule

Any optimal peak at or above 15 mmol/gDW/h of O2 gets dropped. The 15 isn't a number I picked. It's 0.75 x 20, the top 25% of the oxygen grid, so the rule scales with the grid and has nothing to do with biology. A peak that close to the edge is probably not a real peak, just the biggest value the grid happened to have.

This is separate from the range of the validation data, which only goes up to about 10 mmol/gCDW/h in Rebecchi. The edge rule throws out model output. The Rebecchi range only limits what I can compare that output against.

## Ratios and printed output

An edge filter decides which glucose levels count toward the results.

For each glucose level, the script takes the butanediol and acetoin lists and finds the oxygen level where each one is highest. np.nanargmax gives the position of the largest value and skips nan entries. rb and ra are converted to numpy arrays so .mean() and .std() work. The ratios come from dividing g by ob and g by oa.

The script prints three lines at the end. The first is the butanediol mean, with its standard deviation and count. The second is the acetoin mean, with its standard deviation and count. The third is the separation, which is a ratio, not a mean, standard deviation or count. They're printed, not saved.

# 02_validation_fit.py: code notes

Block 1

Imports necessary libraries(curve_fit and numpy) for the program to work properly. Imports curve_fit from scipy, specifically within the optimize branch of scipy. numpy is for the arrays and exp call, curve_fit is to estimate x0 and k from data.

Block 2

Stores all the data tuples of Rebecchi 2018. Note that while this is a wet-lab experiment, it uses a different Bacillus species, licheniformis. Additionally, the medium is complex as opposed to the minimal being tested. Each tuple contains the test name, oxygen uptake value at onset and end, and the 2 product(acetoin and butanediol) amounts.

Block 3

creates 2 arrays. x is an array of one value per run, oxygen onset value from field 1 of the tuple. y is the array, one value per run, share of total product that's acetoin, which is computed as acetoin/(acetoin + butanediol).

Block 4

Defines the logistic function. This was empirically chosen as a standard function to use based off how it modeled fractional, relative quantities(especially the acetoin share). It takes an oxygen value and 2 parameters, returning the fraction. x0 is the midpoint(fraction is .5), and k sets how sharp the switch is.

Block 5

Draws a best-fitting curve through the 16 points, makes the logistic curve with the best x0 and k. The starting guess is p0, and cov is the uncertainty matrix. It measures how far each dot is from the curve, adjusts the curve to make misses as small as possible. This outputs the best pair of settings, going into p. It's given a maximum of 20,000 adjustments before stopping. Cov gets the uncertainty alongside p as well.

Block 6

p gets split into midpoint(x0) and steepness(k), cov gives the 95% margin on x0, and R^2 scores the fit, from 0 to 1. The value I got is .618.

Careful with the wording here. For a nonlinear least-squares fit this is a pseudo-R^2. It's the same 1 - SS_res/SS_tot formula, but the clean "proportion of variance explained" reading belongs to ordinary linear regression and doesn't strictly carry over. I say "pseudo-R^2 of 0.62" and, if pressed, that it's the same formula applied to a nonlinear fit.

Block 7

Prints the results in a readable format that's clean, clear, and concise using print with f strings

# 03_sanity_checks.py: code notes

Three checks on iYO844 before I use it for anything: zero input, glucose 5 to 8, and protons. Check 3 has a second part, 3d, an oxygen sweep. Each check prints PASS or FAIL with the numbers next to it.

Block 1

The header comment. It says what the script is for and lists the three checks.

Block 2

Imports warnings and cobra, then turns warnings off for the same reason as in 01. cobra prints a lot of solver noise that buries the results.

Block 3

Loads the BiGG copy of the model from models2/. The BioModels copy isn't used because its exchange bounds are left open.

Block 4

Finds the biomass reaction by looping over every reaction and keeping the ID of any with a nonzero objective coefficient. There's no break, so it ends up with the last one it finds. That's fine because the model only has one, same assumption 01 makes with [0]. It prints the model ID, the biomass ID and the number of exchanges.

Block 5

tol = 1e-6. Every "is this zero" or "are these equal" comparison in the script uses it as the cutoff, since it's about the solver's own tolerance.

Check 1: zero input

Block 6

Everything here is inside `with model:`, so all the bound changes get undone when the block ends and the model comes out unchanged. Sets the lower bound of every boundary reaction to 0, so nothing can come in (things can still leave). Then 1a runs the plain version of the test with ATPM left at its shipped value of 9. It saves the status, and the growth rate only if the solve was optimal.

Block 7

Still inside the same block, so everything is still closed. 1b sets the ATPM lower bound to 0 and solves again. ATPM ships fixed at (9, 9), so this leaves the upper bound at 9 and lets the cell skip maintenance completely. That's what lets the LP solve and give a growth number.

Block 8

The pass logic, with a long comment above it because I changed the criterion for 1a.

- 1a passes if the solve is infeasible, or optimal with growth below tol. The original condition was "growth exactly 0". With zero input and ATPM forcing 9 ATP, nothing can run, so the LP comes back infeasible and there's no growth number to test.
- What this check is really after is biomass appearing from nothing. That would show up as optimal with growth above 0, which still fails 1a.
- The strict version of "growth is exactly 0" is 1b. It has to be optimal with growth below tol to pass, so that test didn't get any easier.

If someone says I loosened the test, this is the answer: 1a was relaxed, 1b is the strict one, and both have to pass.

Block 9

Prints both results with their solver status. For 1a it adds a line saying why infeasible is expected. For 1b it prints the growth value in scientific notation, or says there's no growth value if the solve wasn't optimal.

Result: 1a is infeasible and counts as a pass, and 1b is optimal with growth exactly 0.00e+00. Both PASS.

Check 2: glucose 5 to 8

Block 10

Four glucose levels and three lists for growth, status and NH4. For each level, inside its own `with model:`, it sets the glucose lower bound to minus the level (uptake is negative), solves, and stores the status. If the solve is optimal it stores the growth rate and checks whether NH4 uptake is at its bound, meaning the flux and the lower bound agree within tol. If not, it stores None and False. The NH4 check is where the later finding comes from: nitrogen is at its bound by glucose 8, which is why control D in 06 varies the ammonium bound.

Block 11

Pass logic. Every level has to be optimal and every growth rate has to be between 0.4 and 0.7 per hour. Tannler 2008 measured 0.67 per hour in batch on glucose, which sits inside it. The 0.4 lower end is a judgement call, not from a source.

Block 12

Builds a list of the growth values that exist, prints the minimum and maximum next to the target range, then prints one line per glucose level. A level gets an arrow and "NH4 uptake at its bound" if the NH4 check was true.

Result: PASS, with growth of 0.4118, 0.5008, 0.5898 and 0.6242 per hour at glucose 5, 6, 7 and 8 (0.412 to 0.624 overall). NH4 is at its bound at glucose 8 and not at 5, 6 or 7. Glucose 5 is close to the bottom of the 0.4 to 0.7 range.

Check 3: protons

Block 13

Saves the bounds of EX_h_e. In the file they're open. Later blocks use them to put the proton bound back for the open half of the 3d comparison.

Block 14

Test a. Closes every boundary reaction except protons, which get a lower bound of -1000, and sets ATPM to 0. Then it solves twice with slim_optimize: once for growth, and once with the objective switched to ATPM to get the most ATP it can make. Both have to be 0, because protons alone shouldn't be able to feed growth or make ATP.

Block 15

Test b. Glucose at 6, oxygen at 0, and the rest of the default medium left as it is. It lists every uptake that's still open apart from protons, so the printout shows what else is available. Then it sets the objective to EX_h_e and minimises it. A negative flux is an import, so the minimum is the most protons the model can pull in, and it has to be at least 0.

Block 16

Test c. Same question with everything closed except glucose and protons, so protons can't come in through some other exchange. It also has to come out at 0 or above.

Block 17

Pass logic. slim_optimize returns nan if the solve fails, and nan fails every comparison, so a failed solve counts as FAIL and can't pass by accident. Test a needs both values below tol, and tests b and c need the minimum at or above minus tol. All three have to hold.

Block 18

Prints the result and the four numbers with what each one has to be. Also prints the open uptakes from test b and a note that EX_h_e is open in the file but no pathway can use imported protons.

Result: PASS. Protons-only growth and protons-only max ATP are both 0. The minimum EX_h_e is +7.902 in both test b and test c. Positive is export, so even with protons open and the rest of the medium closed or left as is, the model never imports any and is forced to export about 7.9.

Block 19

3d, the oxygen sweep. Glucose at 6, oxygen at 20, 10, 5, 2, 1 and 0. At each level it solves once with protons at their shipped bounds and once with protons closed. The idea is that if open protons gave free proton motive force, the open column would stay high as oxygen drops. It only passes if the two columns match within tol at every level and growth is 0 at oxygen 0. It prints the table, the largest gap between the columns, and the growth at oxygen 0. The `round(x, 3) + 0.0` in the print is there so a negative zero prints as 0.000 and not -0.000.

Result: PASS. At oxygen 20, 10, 5, 2, 1 and 0 growth is 0.501, 0.345, 0.189, 0.089, 0.056 and 0.000 per hour, and the open and closed columns are identical at every level. The largest gap is 1.64e-13, and growth at oxygen 0 is 0.

What to be ready to defend

- 1a counts infeasible as a pass. The strict test is 1b.
- Growth of 0 at oxygen 0 is about this model, not the organism. Real B. subtilis can grow slowly without oxygen, so I have to check that before calling it biology.
- The growth range of 0.4 to 0.7 per hour is the only quantitative check in the script, and it needs a source. The glucose 5 result (0.412) only clears the bottom of the range by 0.012.
- All these checks show is that the model doesn't make biomass from nothing or get free energy from protons. They say nothing about whether its growth predictions are accurate.
- The NH4 flag in check 2 is why 06 tests nitrogen supply, so I explain the two together.

---

# 05_reservoir_coupling.py: code notes

Forty blocks in six steps, and each step builds on the one before. Step 2 needs step 1 working, step 3 uses step 2's response function, and steps 4 to 6 all reuse step 3's sweep.

Setup

Block 1

The header comment. It gives the oxygen balance dC/dt = kLa(C* - C) - qO2*X - r_root, defines each symbol with units, lists the six steps, and gives a one-line source for each parameter. Keep in mind that unlike 01, the absolute amount of carbon matters here, and step 6 is the part that tests it. The LIMITATIONS block sits at the very top of the file.

Block 2

Imports cobra for the model, warnings to hide cobra's solver noise, json to save results, and solve_ivp from scipy.integrate for the step 1 ODE. Only solve_ivp is imported by name. The rest are whole modules.

Block 3

Unit helpers mgL and mmol. 1 mg/L of O2 is 1/32 mmol/L. The model works in mmol/L and the hydroponics papers work in mg/L, so I made the conversion a named function instead of scattering "* 32" around the file and risking a mix-up.

Block 4

Parameters: Cstar 0.25, Ks_bacteria 0.003, q_max 10.02, X 0.00022, r_root_max 0.3, Ks_root 0.05, root_DO_needed 3 mg/L, glucose_level 10. Two are worth knowing well. q_max was measured (Hu et al. 2017), but in an industrial riboflavin overproducer, not GB03. X is calculated from cells per mL times dry mass per cell, not weighed.

Block 5

Prints the parameters at the top of the run so the saved output records which settings made it.

STEP 1 fixed qO2

Block 6

Constants kLa 10 and qO2_fixed 5. Both are arbitrary. This step just needs some numbers to solve with.

Block 7

step1_equation: the balance with qO2 held constant and no roots. It returns dC/dt as a one-element list because that's the shape solve_ivp wants.

Block 8

Numerical solution. solve_ivp runs from 0 to 10 hours starting at saturation, with max_step 0.1. C_end is the last value, read with [-1].

Block 9

Hand solution and comparison. At steady state dC/dt = 0, so kLa(C* - C) = qO2*X, which rearranges to C = Cstar - qO2*X/kLa. The script computes that directly and compares it with the solver's answer. Step 1 is only there to confirm the ODE is solved correctly before I build anything on it. Nothing from this step goes on the poster.

STEP 2 the FBA response

Block 10

Loads the BiGG copy of iYO844, gets the biomass reaction by ID (BIOMASS_BS_10), and copies the medium.

Block 11

An empty cache dict keyed on the pair (glucose, ceiling), since those are the only two inputs the linear program depends on. The kinetic parameters change which ceiling you end up at, not what the model returns for a given ceiling. So cached entries stay valid across the whole sweep and shouldn't be cleared between parameter sets.

Block 12

oxygen_ceiling(C, qm, ksb). Michaelis-Menten. It turns a dissolved oxygen concentration into the most oxygen uptake the bacteria could sustain there. This is the kinetics side. It says how much oxygen is available, not how much gets used.

Block 13

fba_at(ceiling, glucose). The center of the two-way coupling, and the function I should be able to explain best. It sets the ceiling as the EX_o2_e bound and runs up to four linear programs.

1. Maximise growth, to get the growth rate at that oxygen level.
2. Hold growth at that maximum and minimise oxygen uptake. This number goes into the ODE sink.
3. Hold growth at 50% of maximum and maximise butanediol.
4. Same floor, maximise acetoin.

LP 2 is the one to understand. Above a certain ceiling the cell runs out of nitrogen (NH4 sits at its bound) and extra oxygen stops changing growth, so lots of different oxygen uptakes give the same maximum growth and the solver just picks one. The same problem gave 17.041 on one run and 20.000 on another, and whichever came back went straight into the oxygen balance. Minimising oxygen at fixed maximum growth makes the answer repeatable and picks the parsimonious solution, which is the one that makes physical sense.

Sign convention: uptake is a negative flux, so maximising EX_o2_e means minimising uptake, and the result gets negated before it's returned.

Block 14

max_useful_o2(glucose). Two LPs with the oxygen bound set effectively to infinity. It returns the most oxygen the cell will ever draw at that carbon bound, called U. At glucose 10, U is 17.041.

Block 15

Prints ceiling, actually used, growth, butanediol and acetoin at eight dissolved oxygen values. Printing ceiling next to used makes a mismatch easy to see, which an earlier version of this script got wrong and I didn't catch it.

STEP 3 roots and the aeration sweep

Block 16

root_uptake(C, ksr). Michaelis-Menten for the roots, so they draw less oxygen when less is available.

Block 17

U_cache and useful_cap(glucose). A cached wrapper around max_useful_o2 so U gets computed once per glucose level and not once per call.

Block 18

RULE dict and calibrate_rule(glucose). Works out the uptake rule for a given carbon bound and checks it.

Bisecting the balance with a fresh LP at every midpoint would be around 90,000 solves. Instead the parsimonious uptake follows a simple three-part rule:

- Ceiling below c_min: used is 0. The LP is infeasible here because the cell can't pay maintenance (ATPM 9) on that little oxygen, so it draws nothing.
- Ceiling from c_min up to U: used equals the ceiling, because the bound is binding.
- Ceiling at or above U: used is U.

c_min rises fast as carbon falls: about 0 at glucose 5, 0.667 at glucose 3, 1.111 at glucose 2 and 1.556 at glucose 1 (ATPM 9; these match the c_min column in the 06 output). An earlier version of the rule had no c_min term, so glucose 1, 2 and 3 were skipped with "uptake rule FAILED" until I caught it.

The function finds c_min with a coarse scan and then bisects it down to about 1e-14. Uptake jumps from 0 to c_min, and the coarse value left the rule wrong within one step of the jump, which gave 231 warnings. It then checks the rule across the whole oxygen range and returns the worst error.

One warning is still left in the output, in STEP 6 at glucose 3 and kLa 0.005629, right where uptake jumps up. Both numbers print as 0.6667, so the gap is more than one in a million but less than one in ten thousand. It is one point out of 44 at one glucose level and does not change the result.

Block 19

predict_used(ceiling, glucose). Applies the three-part rule from block 18. Four lines, no solving.

Block 20

Runs calibrate_rule at the default glucose, prints U, c_min and the worst error, and sets RULE_OK. If the rule ever failed, the code falls back to a real LP at every bisection step. The rule is calibrated and checked here, then checked again at every point in block 24, never just assumed.

Block 21

net_gain. How fast dissolved oxygen is rising at a given concentration: supply from the pump minus the bacteria minus the roots. Zero means steady state. It uses the rule when RULE_OK and a real LP if not.

Block 22

steady_state. Finds where net_gain is zero by bisection, 25 halvings of the interval from 0 to Cstar, which is much finer than needed. Bisection works because net_gain is positive at C = 0 and negative at C = Cstar, so a crossing has to exist in between. The one special case is a pump strong enough to beat every sink, which returns Cstar right away.

Block 23

kla_values and X_values. The aeration grid is built by multiplying by 1.28 repeatedly from 0.001 to 50, which gives 44 log-spaced points. Two things to defend here. It's logarithmic because kLa covers five orders of magnitude and a linear grid would put nearly all its points at the top. It goes down to 0.001 because the kLa needed for a given dissolved oxygen level scales with X. A floor of 0.05 was fine at X 0.03 but cut off the butanediol peak at X 2.2e-4: the maximum came out as 8.750 when 9.291 was sitting just below the grid, which made retention look better than it was and hid conflicts.

Block 24

run_sweep. For each kLa it solves the steady state, gets real LP values at that point, compares them with the rule and warns on any disagreement above 1e-6, then stores a row. The loud flag controls whether each row prints.

Block 25

bd_retention(rows, threshold). The hypothesis test, and the function I most need to be able to justify. Instead of asking where the butanediol maximum sits, it asks how much of the butanediol available at any aeration rate can still be had while dissolved oxygen stays above what the roots need, and returns that as a fraction.

The earlier version found the aeration rate that maximised butanediol and checked whether the roots were safe there. That was biased: when butanediol is flat over many aeration rates, the first maximum found is the lowest kLa, which is also the lowest dissolved oxygen, so it reported a conflict almost every time. Switching to the retention question dropped the conflict rate from 96% to about 70%. The final run, after the aeration grid was widened, gives 73%.

It also guards the case where maximum butanediol is zero, which would otherwise divide by zero and report 100% lost when there was nothing to lose.

The 95% cutoff I use to call something a conflict is a choice, not a derived number. Every cell in the tables prints the actual retention, so anyone can apply a different cutoff.

Block 26

peak_on_edge(rows). Returns True if the butanediol maximum lands on the first or last aeration rate, which would mean the grid might be too narrow. It runs in steps 3 to 6. In STEP 4 it fires 4 times, all at q_max 4.56 with Ks_bacteria 0.03. STEP 5 flags q_max 20 with Ks 0.0001 at 1e5 CFU/mL, and STEP 6 flags q_max 4.56 at glucose 15 and 20. In those cases butanediol has flattened out at the top of the grid rather than peaking, so retention there sits at or near 100% either way.

Block 27

best_bd_row(rows). Among the aeration rates that reach basically the maximum (within 0.1%), it reports the one with the highest dissolved oxygen. That's deliberately the opposite bias from the earlier version, which took the lowest.

Block 28

Step 3 main loop and coupling.json. Runs the sweep at three X values, prints every row, reports the maximum, the best root-safe butanediol and the percent kept, and whether that counts as a conflict. Then it writes coupling.json for the figure script: three X values with 44 aeration rates each, plus dissolved oxygen, ceiling, used, butanediol, acetoin and a root-safe flag.

STEP 4 the parameter sweep

Block 29

Header. Prints the definition of a conflict being used (you can't get within 5% of maximum butanediol while the roots stay above the threshold), so the table can be read without the code.

Block 30

Parameter lists: five q_max values, six Ks_bacteria from 0.1 uM to 30 uM, four Ks_root, four thresholds. That's 120 parameter sets.

Block 31

Counters: one tally per threshold, a total, and edge_hits.

Block 32

The triple loop. For each combination it runs the sweep once, checks for a grid-edge peak, then scores it at all four thresholds. Each set is solved once and scored four times, because the threshold changes the scoring but not the oxygen balance. A conflicting cell gets an asterisk.

Block 33

Summary. Prints the edge-hit count and the conflict rate at each threshold. The 3 mg/L line is the lettuce number: 88 of 120, about 73%.

STEP 5 how many bacteria are actually there

Block 34

Header. Ks_bacteria is varied here along with X, because an earlier version checked X at only one Ks value and couldn't support the general claim it was being cited for.

Block 35

Constants: cell_dry_mass 2.2e-13 g (BNID 115203), five CFU/mL values from 1e5 to 1e9, and an empty spread dict.

Block 36

The triple loop: X crossed with q_max and Ks_bacteria. X is CFU/mL times 1000 times dry mass per cell. Each retention value also gets appended to spread, keyed on the pair of q_max and Ks.

Block 37

Spread summary. Prints the retention spread across four orders of magnitude in X for each pair, and the worst case, 0.71 percentage points. I expected that at realistic densities the bacteria would draw under 1% of what the roots draw, so the conflict would go away. It doesn't. The trade-off is about dissolved oxygen: X only changes which aeration rate delivers a given oxygen level, not whether the butanediol-optimal band and the root-safe band overlap. The last line records that the hydroponic range in the papers is 1e4 to 1e6 CFU/mL, which is where the default sits.

STEP 6 the glucose axis

Block 38

Header. Includes a max BD column, because when maximum butanediol is near zero the retention percentage means nothing, and that should show instead of being hidden.

Block 39

The glucose loop: eight carbon bounds from 1 to 20 crossed with five q_max values. Each glucose level needs its own calibrate_rule call, since U and c_min both depend on carbon. It sets the module-level glucose_level before sweeping so the cache and the rule use the right value.

This is the step that changed the conclusion. Butanediol capacity peaks at an oxygen uptake of roughly glucose/2.3, from the near-constant C:O* in 01. The roots need about 94 uM while Ks_bacteria is about 3 uM, so wherever the roots are comfortable the bacterial ceiling has already flattened out near q_max. That suggests the conflict comes down to whether q_max exceeds glucose/2.3, but the table doesn't follow that rule cleanly. At glucose 20, q_max 10.02 is above 20/2.3 = 8.7, and still 99% is kept. So it's only a rough guide and shouldn't go on the poster as a clean condition.

What the table does show: below glucose 5 every q_max tested conflicts, including 4.56, which never conflicts at glucose 10. Above glucose 15 almost nothing conflicts. The earlier conclusion that the result depended on q_max and nothing else came from only ever sweeping glucose at 5 and above.

Block 40

Reset and close. Puts glucose_level back to 10 so the module ends in a known state, and prints the caveat that glucose changes the answer on its own and glucose/2.3 is only a rough guide.

What to be ready to defend

- The 95% retention cutoff is a choice. The percentages are printed so anyone can apply a different one.
- q_max comes from a riboflavin overproducer, not GB03. A lower true value weakens the conflict at glucose 10 but doesn't weaken it below glucose 5.
- The pattern of more oxygen capacity being worse breaks at glucose 1, where retention is 59.8% at q_max 4.56 and 63.1% at 10.02.
- Maximum butanediol at glucose 1 to 3 is only 0.63 to 2.92, against 9.32 at glucose 10. The trade-off is sharper at low carbon but there's much less butanediol to trade, so both numbers have to be quoted together.
- Carbon supply from root exudates isn't measured anywhere in this project. After step 6, that's the number the conclusion rests on.
- FVA at both optima gives a minimum of zero for both compounds. The model shows maximum capacity under a growth constraint, which is necessary but not sufficient. That caveat applies to every claim in the project, not just this script.
- X is the dose applied, not a measured steady-state population, and the bacteria don't grow in this model.

# 06_controls.py: code notes

Five controls, A to E. Each one asks whether a headline result still holds when the question is posed differently. The model is loaded once, and every control calls restore() afterwards, which puts bounds, medium and objective back exactly as loaded, the same way 01 does.

Setup

Block 1

Loads models2/iYO844.json once, gets biomass and ATPM by ID, and copies the medium. Saves ATPM_BOUNDS and BIO_BOUNDS so restore() can put them back.

Block 2

restore(). Resets ATPM bounds, biomass bounds, medium, objective and objective direction. It runs before and after every control so nothing leaks from one into the next.

Block 3

The coarse grid: glucose 3 to 19 in steps of 2 and O2 0.5 to 20 in steps of 0.5, against 01's steps of 1 and 0.25. It's coarser on purpose, since these controls only need to show whether a number moves, not pin it down. The edge rule is the same 0.75 times the O2 maximum.

Block 4

sweep(driver, floor_frac, medium). The 01 sweep with the driving reaction passed in as an argument. It maximises the driver, holds it at floor_frac of its own maximum, maximises butanediol and acetoin in turn, and returns C:O* for each. Passing the driver in is what lets control A swap biomass for ATPM without copying the loop.

Baseline

Block 5

The 01 sweep on the coarse grid with the biomass objective and a 50% floor, so every control gets compared against the same grid and not 01's finer one. It gives 2.251 / 1.155 / 1.950x against 01's 2.298 / 1.157 / 1.986x, so coarsening costs about 0.04 in the separation.

Control A, ATP objective

Block 6

Tests whether the 2x separation needs a growth objective at all, by maximising ATPM instead of biomass and holding ATP at 50% of its own maximum.

Important detail: ATPM ships with bounds (9.0, 9.0), fixed, not as a floor. Maximising a reaction pinned at 9 returns 9 every time, so the control would test nothing. Block 6 frees the upper bound to 1000 and restores it afterwards. An earlier version of this control missed that and its result was meaningless.

Result, and it's a negative one: the separation falls from 1.950x to 1.253x. The 2x doesn't survive an ATP objective, so it's a property of growth-constrained metabolism, not of the stoichiometry alone. That's how I report it.

Control C, growth floor

Block 7

Runs the same sweep at floors of 30, 50, 70 and 90 percent to see whether the separation depends on where the floor sits.

Result: 1.943x at 30%, 1.950x at 50%, 2.432x at 70%, 3.015x at 90%. It holds at 30 and 50 and drifts upward above that, with acetoin losing points to the edge rule at 90% (n drops from 7 to 4). My earlier claim that it was robust across 30/50/70/90 isn't supported. What I can say is that it holds at 30 and 50 and drifts above that.

Control D, medium

Block 8

Ammonium bound at 2.5, 5 and 10, because 03 found NH4 at its bound by glucose 8, which makes nitrogen a plausible hidden driver of the ratio.

Result: 1.840x, 1.950x, 1.937x. The separation is stable against nitrogen supply. The 2.5 case is noisier (BD standard deviation 0.446 against 0.157) and acetoin drops to n=5. BD keeps n=9 in every case, so the edge rule doesn't explain the BD noise, and I haven't tested what does.

Control B, ATPM sensitivity

Block 9

The parameters and aeration grid for the reservoir part, copied from 05's defaults: q_max 10.02, X 2.2e-4, Ks_bacteria 0.003, Ks_root 0.05, threshold 3 mg/L, kLa log-spaced 0.001 to 50.

Block 10

fba_at(ceiling, glucose, atpm_lb). The same four-LP response as 05 block 13, with the ATPM lower bound as an extra argument and part of the cache key. The minimise-oxygen step stays, for the same reason as in 05.

Block 11

calibrate(glucose, atpm_lb) and predict(...). The same uptake rule as 05 blocks 18 and 19, recalibrated for each ATPM value. That matters because changing ATPM changes which ceilings the LP is feasible at, so c_min moves. At glucose 1 it's 2.086 at ATPM 11.28, 1.556 at 9, 1.209 at 7.44, 0.200 at 2.90 and 0 at 0, which is the maintenance cost showing up directly as an oxygen requirement.

Block 12

ceiling_at, root_draw, steady and retention. Compact versions of 05 blocks 12, 16, 22 and 25.

I copied these instead of importing them because 05 runs its whole sweep at import time (about ten minutes) and has no ATPM argument anywhere. Block 13 prints 05's numbers next to its own so the two copies can be compared by eye. The script doesn't compare them itself, so the check is me reading both and seeing they match.

Block 13

The results loop and the cross-check: glucose 1, 2 and 3 crossed with ATPM fixed at 11.28, 9.0, 7.44, 2.90 and 0.

Result: at ATPM 9 it gives 63.1%, 53.1% and 54.1% for glucose 1, 2 and 3, which reproduces 05 step 6 at q_max 10.02 exactly. That's how I know my copy matches 05. At ATPM 0 retention is 65.4%, 65.4% and 65.5%, so the conflict doesn't go away and the low-carbon result in 05 isn't just maintenance cost. One thing to know if asked: retention isn't ordered by ATPM at glucose 1 (62.4% at 11.28, 63.1% at 9, 62.2% at 7.44, 54.4% at 2.90, 65.4% at 0), and max BD also moves a lot there (0.594 at ATPM 9, 0.917 at 0).

Control E, second model

Block 14

Just points at 06e_second_model.py, where control E actually runs. It got its own script because it needs two extra model files and takes about six minutes.

What the controls say overall

The separation holds at growth floors of 30 and 50 percent and across nitrogen supply, but it doesn't survive an ATP objective and it drifts above a 70 percent floor. The low-carbon conflict in 05 survives removing maintenance cost entirely. The control that tests the model itself, 06e, fails in both other models, so the 2x separation is a result in iYO844 and not a general one.

# 07_figures.py: code notes

Six figures, one function each, each saving its own png. Run 01 first (it writes fine.json) and 05 first (it writes coupling.json). Figures 1 to 3 read fine.json, figures 4 and 6 need no file, and figure 5 reads coupling.json.

Setup

Block 1

Imports json, math, numpy, matplotlib and curve_fit. matplotlib.use("Agg") makes it write files without opening a window, so it works on a machine with no display.

Block 2

Constants. DPI 220, a background color, and one color per product (blue for butanediol, orange for acetoin) used the same way in every figure. The three unit strings are defined once so every axis label matches.

Block 3

new_fig and save. new_fig makes a figure and axes with the background color applied. save calls tight_layout, writes the png, closes the figure so memory doesn't build up, and prints the filename.

Block 4

load_fine. Reads fine.json and returns glucose, oxygen, butanediol and acetoin as float arrays. The butanediol and acetoin arrays are 2D, one row per glucose value and one column per oxygen value.

Block 5

optima(glc, o2, grid). For each glucose row it finds the oxygen value with the highest product and drops any optimum at or above 0.75 times the top of the oxygen grid. That's 01's edge rule, copied here so the figures use the same filter as the numbers. Rows that are all nan get skipped. It returns the glucose values that survived and their optimal oxygen values.

Figure 1

Block 6

Capacity vs oxygen at glucose 10 for both products, with the peak of each marked and labeled. The title says "2.00x apart" and that text is typed in, not computed, so check it against the two labeled optima before using it. 01's overall separation on the fine grid is 1.986x.

Figure 2

Block 7

C:O* (glucose over optimal oxygen) against glucose for both products, with dashed lines at the predicted 2.00 and 1.00. The title is computed from the data: the mean for each product and the ratio of the two. These are the survivors of the edge rule, so the point count can differ between the two products.

Figure 3

Block 8

A heatmap of butanediol capacity over the glucose by oxygen plane. nan cells are set to 0 for drawing only. The white line is the optimum ridge from optima(). The dashed line is C:O = 2.00, drawn as oxygen = glucose/2 against glucose. The dotted vertical line is the edge-rule cutoff at 0.75 times the oxygen maximum.

Figure 4

Block 9

REBECCHI. The 16 runs from Rebecchi 2018 Table 1 (standard medium), typed by hand. It's the only place I retyped data instead of loading it, so it's worth rechecking against the paper. Each row is name, qO2 at onset, qO2 at end, butanediol g/L, acetoin g/L. The organism is B. licheniformis in a complex medium, not the minimal medium being modeled.

Block 10

fig4_validation. x is qO2 at onset and y is the acetoin fraction, acetoin over (acetoin + butanediol). curve_fit fits a logistic with midpoint x0 and steepness k, starting from (6, 1.5). The interval on x0 is 1.96 times the standard error from the covariance matrix, and the pseudo-R2 is 1 minus residual over total sum of squares. The shaded band is the model window, 4.25 to 8.50.

What it gives: x0 = 7.76 with a 95% interval of about [6.16, 9.37], k about 0.43, pseudo-R2 0.62. Things to be ready for:

- The point estimate is inside the window, but the interval runs past the upper edge (9.37 against 8.50). "Falls inside the window" is true of x0, not its whole interval.
- 1.96 is the normal value. With 16 points and 2 parameters a t value (about 2.145) would give a slightly wider interval, roughly plus or minus 1.76.
- The data aren't a clean switch. Between qO2 4.3 and 9.8 the acetoin fraction jumps around: SM-V1 (4.3), SM-V4 (5.0) and SM-V5 (7.9) are all under 20% acetoin, while SM-V7 (6.1) is about 76%. That scatter is where the 0.62 comes from.
- Same pseudo-R2 caveat as 02: same formula, but the plain "variance explained" reading belongs to linear regression.

Figure 5

Block 11

fig5_coupling. Reads coupling.json and sorts the X keys numerically, one line style per X. Blue lines are butanediol capacity against kLa on the left axis, grey lines are dissolved oxygen in mg/L on the right axis (the stored values are mmol/L, times 32). The root minimum is root_DO_needed times 32, which is 3 mg/L. The CFU/mL in each legend entry is X divided by dry mass per cell times 1000, the same conversion as 05 step 5.

Block 12

The green shaded region is the range of kLa where dissolved oxygen is at or above the root minimum, drawn for the first key after sorting (the smallest X). I shaded the aeration range and not the dissolved oxygen band, because the band covered most of the panel and made everything look safe. The smallest X is 2.2e-4, which is the default, so the shading is for the default case.

The x axis is log because the kLa grid is log-spaced. The right axis top is 15 percent above the largest dissolved oxygen value.

Figure 6

Block 13

fig6_heyman. Added 2026-12-01. The Heyman 2019 numbers from 02b, typed in, butanediol and acetoin in g/L against how much oxygen the flask can supply. Butanediol only has the two end points in the paper, which says the drop between them is linear, so that stretch is drawn dashed to show it is not measured in the middle. The note on the plot says it is B. licheniformis, that the direction matches the model, and that the gap is at least 4x against the model's 1.99x.

Other figure fixes, 2026-12-02

Fig 1 got extra room at the top so the optimum labels don't touch the border. Fig 2's title used to call C:O* invariant. It isn't quite, butanediol wanders between about 2.0 and 2.4, so the title now says it stays near the prediction. Fig 3's heatmap cells were drawn half a step off from the ridge points, now each cell is centred on its grid point. Fig 5's legend sat on top of the lines, so it moved below the plot, and the title now says how much butanediol the roots actually cost at the default settings, 6.5%, worked out from coupling.json rather than typed in. Fig 6's legend now says the dashed butanediol line has no measured middle.

Figure 4 title

The title used to say the observed switch falls inside the window. That was the one part of 02 that passed, used as the headline while the stress tests failed, so it now says what the data actually shows, that acetoin fraction rises with oxygen uptake.

# Validation upgrades added 2026-11-30

Most of the checks below are pre-registered, meaning the predicted number and the pass rule were written before the run. Some are not. The growth floor band in 06-C and the mixed strategy reading of the 02-6 RQ gap were both written after the numbers were known, and are labelled POST HOC in the script output. 02b, the Heyman check added later, is POST HOC too. Logbook.md says which is which for every check. Failures are printed alongside the passes.

03_sanity_checks.py, point checks

Block 03-4

Tannler batch point. Fixes glucose 8.71 and O2 18 and reads growth and acetate. Blazquez 2023 Table 1 says iYO844 gives 0.61 /h and 5.53 mmol/gDW/h there, against in vivo 0.67 +/- 0.02 and 4.28 +/- 0.29. We get 0.609 and 5.539, so the model is reproduced. Quote the in vivo error honestly, minus 9% on growth and plus 29% on acetate.

Block 03-5

Maximum biomass yield by Pirt line. One low-glucose point reads low because maintenance eats into it, so q_glc is fitted against mu across glucose 1 to 6. Slope is 1/Y_max, intercept is maintenance. Fitted Y_max 89.0 g CDW/mol against Sauer's 82-85, and the intercept lands at 0.375 mmol glc/gDW/h against Tannler's 0.39 +/- 0.08.

Block 03-6

Maintenance consistency, and the one that feeds 06. Maximises ATPM with growth fixed at zero to get the model's ATP yield, 24 mol ATP per mol glucose. Tannler's measured 0.39 +/- 0.08 mmol glucose/gDW/h converts to 7.44 to 11.28 mmol ATP/gDW/h. The shipped ATPM of 9.0 sits inside that, so ATPM = 9 is data-anchored rather than arbitrary. 06-B's levels come straight from this.

Block 03-7

Energy-generating cycles. Closes every uptake and asks for ATP, then separately for NADH, from nothing. Both come back exactly 0. Fritzemeier 2017 found these loops in over 85% of uncurated models, so this is worth showing.

Block 03-8

Biomass molecular weight. Chan 2017 says the reaction must consume 1 g per mmol. Ours is 1042.9 g/mol, off by 4.3%. This has to be the NET sum over all metabolites. A first version summed only reactants and read 55,762 g/mol, because the growth-associated maintenance pair carries a coefficient of 105 and atp weighs 503 g/mol. That version wrongly failed the model.

Block 03-9

Gene-protein-reaction check in iYO844. ACLS maps to BSU36010 (alsS), ACLDC to BSU36000 (alsD), BTDD_RR to BSU06240 (ydjL/bdhA). All three match the literature.

Block 03-10

Same pathway, but in GB03. A recorded lookup against NCBI Datasets for assembly GCF_000508125.2, B. velezensis strain GB03, complete genome. alsS is V753_RS16700, acetolactate decarboxylase is V753_RS16695 annotated as budA rather than alsD, 2,3-butanediol dehydrogenase is V753_RS03215 with no gene symbol, alsR is V753_RS16705. Recorded rather than queried live so the script still runs offline. This says the pathway is present in GB03. It does not say GB03 behaves like strain 168, which is what iYO844 actually models.

Block 03-11

Checks the stoichiometry directly. The hand prediction from the NADH balance is 1 O2 per glucose for acetoin, since it uses none of the 2 NADH glycolysis makes, and 0.5 for butanediol, since its last step uses one. Growth and maintenance both get set to 0 so the model only has to make the product. It finds the most product per glucose, pins the product there, then asks for the least oxygen. Gets 1.0000 and 0.5000, ratio 2.0000. PASS. This is where the 2x in 01 comes from. The first version let the product slip by one part in a million instead of pinning it, which let the oxygen come out about 5 in a million short and failed the pass rule on solver noise. Pinning fixed it and the rule stayed the same.

02_validation_fit.py, statistics upgrades

Block 02-1

Chance-coverage null, and the one to volunteer before a judge finds it. The window 4.25 to 8.50 covers 45% of the tested qO2 range on a linear axis and 22% on a log axis, so a crossover dropped at random lands inside it about 45% of the time. Landing inside is weak evidence by itself. The sharper test is a point prediction, the geometric midpoint of the two optima at 6.01. Observed x0 is 7.76, off by 29%, and 6.01 falls outside the 95% CI. That is a FAIL and it belongs on the poster. Added 2026-12-02. The CI here uses 1.96, but with only 16 runs a t value with 14 degrees of freedom is the usual choice, and that interval runs 6.01 to 9.52, so 6.01 lands just inside. The script now prints both and says the verdict depends on the interval. The bootstrap CI in 02-2 also contains 6.01, and 02-2 now says so.

Block 02-2

Bootstrap on x0, 2000 resamples. Median 7.71, 95% CI 5.41 to 14.19, against curve_fit's 6.16 to 9.37. The bootstrap interval is much wider and its upper end is well outside the window. If asked which interval to trust, the bootstrap one, because it does not assume the fit is locally linear.

Block 02-3

Leave-one-out, 16 refits. x0 ranges 5.62 to 8.96. Dropping SM-V5 pulls it to 5.62 and dropping SM-10 pushes it to 8.96, which is outside the window. So the verdict does depend on single runs.

Block 02-4

Model comparison by AIC against a constant and a straight line. The logistic beats the constant by 13.4, which is decisive, so there is a real trend. But the straight line beats the logistic by 0.44, so these 16 runs cannot tell a sharp switch from a gradual slope. Say "a trend consistent with a switch", not "a switch".

Block 02-5

Which qO2 column gets used. Rebecchi report an onset and an end value. Onset gives 7.76 and midpoint 5.64, both inside the window; the end column gives 3.82, outside. The verdict flips with the column, so state which one is used and why.

Block 02-6

RQ, a second observable from data already transcribed. The model predicts RQ of 1.10 to 1.21 under a growth objective and 4.4 to 10.4 under a butanediol objective. Rebecchi report 1.8 to 2.5 over the same qO2 band. The model never enters that band. RQ does fall with qO2 in the growth column, but in the butanediol column it ticks back up. FAIL. Different species and a rich medium against glucose minimal, so it was always a directional check. It fails on size in both columns and on direction in the butanediol column.

Block 02-7

What this dataset can and cannot test. Rebecchi Table 1 has no per-run glucose uptake, so it tests the oxygen axis at an assumed carbon supply and not the C:O ratio, which is the actual claim. Also B. licheniformis rather than B. subtilis, and a rich medium at 30 C.

01b_robustness.py

Block 01b-1

Flux variability under a growth objective. At maximum growth the minimum flux of both products is 0 while the maximum at a 50% growth floor is 9.34 for butanediol and 8.94 for acetoin. So at full growth the products are impossible, and they only become possible once growth is given up. This is the capacity caveat with numbers behind it. A first version set the product as the objective at fraction_of_optimum 1.0, which pins minimum to maximum and tests nothing.

Block 01b-2

Loopless check. Re-solves both optima with loopless FBA. Values match the ordinary solve to 1e-14, so no thermodynamically infeasible internal cycle is inflating the result.

Block 01b-3

Reduced costs of the uptake bounds, and a negative result. Edwards 2001 puts the line of optimality where the glucose to O2 dual ratio changes. Here the ratio is a flat 0.4444 from O2 1 through 12, including both optima, and only moves at O2 16 before O2 stops binding at 20. So the C:O* ridge does not sit on a phase boundary and the line-of-optimality framing is not available. Report it rather than reaching for the citation. Note the dual that matters for a bounded uptake is the reduced cost of the exchange, not the metabolite shadow price, which is constant and says nothing.

05b_external_checks.py

Block 05b-1

Parameter provenance table. One row per parameter with the value used, the literature range, the source, and a status. The statuses that matter: root DO threshold is contested, which is why it is swept 2 to 5; X is a scenario value; ATPM is data-anchored by 03-6; temperature is not modelled at all.

Block 05b-2

The Moes point check, the only external test available for the coupling, and it fails. Moes 1985 grew B. subtilis and saw the product flip at 80 to 90 ppb dissolved O2. Pre-registered pass rule, chosen before running, was within a factor of 3. The model switches at 458 ppb, a factor of 5.09 out. FAIL.

The same numbers give H2 a literature anchor worth stating carefully. Moes measured the bacterial switch near 0.09 mg/L, the model puts it at 0.46 mg/L, and root thresholds are 2 to 4 mg/L. Either way the switch is far below what roots need, so in a reservoir aerated for roots the free-floating cells are far on the aerobic side and butanediol would need low-oxygen microsites such as root biofilms. That is an inference across two literatures, not a result.

06_controls.py, updated levels

Block 06-A note

The objective swap now carries a reason. Schuetz, Kuepfer and Sauer 2007 tested 11 objectives in E. coli and no single one fit every condition; nutrient-scarce chemostats were best fit by maximising ATP or biomass yield. A nutrient-poor reservoir resembles that case, so both objectives are defensible and both get reported.

Block 06-B levels

The ATPM levels are no longer round numbers. They are 11.28 and 7.44, the Tannler 95% CI converted through 03-6; 9.0 as shipped; 2.90, the lower CI scaled by 0.39 for 30 C down to 20 C using the Arrhenius activation energy in Tijhuis 1993, because a reservoir is far colder than a fermenter; and 0 as a bound. ATPM is fixed at each level rather than given a range, since maintenance is an obligatory drain, and because ATPM ships fixed at (9, 9) a lower bound above 9 would be rejected outright.

Result. The conflict holds in all 15 glucose by ATPM combinations, including both CI bounds and the cold-reservoir level. At ATPM 9 the numbers reproduce 05 STEP 6 exactly at 63.1, 53.1 and 54.1 per cent, which is the check that the reimplementation is faithful.

02b_heyman_check.py

A second outside dataset, added 2026-12-01. Heyman et al. 2019 grew Bacillus licheniformis in shake flasks and changed the oxygen supply by changing how full the flask was. Labelled POST HOC because I read their numbers before writing the pass rule.

Block 02b data

The H dictionary holds the numbers from the Results text of the paper. Max butanediol drops from 80 g/L at an oxygen supply of 4 mmol/L/h to 65 g/L at 16. Acetoin goes from 2 to 12 g/L between 4 and 13, then 28 g/L at 16. The 13 row has no butanediol number because the paper only gives the two ends of that line. Nothing was read off a graph by hand.

Block 02b-1

Direction. Butanediol has to fall as oxygen rises and acetoin has to rise. It also reads fine.json and works out the model's two optimal ratios the same way 01 does. A higher carbon to oxygen ratio means less oxygen per carbon, so butanediol peaking at the higher ratio means it peaks at less oxygen. Data and model agree. PASS. This is the one outside result that supports the actual mechanism.

Block 02b-2

Size of the gap. Butanediol falls across the whole tested range, so its best oxygen is at 4 or lower. Acetoin climbs across the whole range, so its best is at 16 or higher. That makes the gap at least 16 divided by 4, so 4x. The model says 1.986x. FAIL against the 1.80 to 2.20 band. Worth knowing that 4x is a floor and not a measurement, since neither optimum sits inside their tested window.

Block 02b limits

Prints what the check cannot do. Different species. Their oxygen axis is how much the flask can supply, not what a cell takes up. They report concentrations at the end of the batch, the model reports rates. Glucose is not matched. Only the direction and the ratio survive all that.

06e_second_model.py

The second model control, added 2026-12-01. Everything else in the project runs on iYO844. If the 2x gap is a quirk of that one model, nothing else would catch it. Takes about six minutes.

Block 06e specs

SPECS lists the two other models, iBsu1147 and iBB1018, with each one's biomass reaction, butanediol exchange and acetoin exchange. The IDs are different in every model, which is why they have to be listed by hand. Both models come from the GEMcompare collection on GitHub, MIT licence, and their hashes are in CHECKSUMS.txt.

Block 06e sweep

sweep is the same loop as 01, unchanged on purpose. Same glucose grid, same oxygen grid, same 50% growth floor. If the method changed, a different answer could just be the new method.

Block 06e edge filter

One real difference from 01. 01 only throws out a peak sitting at the top of the oxygen grid. This filters the bottom too. A peak stuck at the lowest oxygen means the real best point is below the grid, so the number is junk. 01 never needed this because every iYO844 peak sits well inside the grid, but iBsu1147 would have reported a meaningless separation without it.

Block 06e results

Pass rule set before running, separation inside 1.80 to 2.20. iBsu1147 gives 1.193x from only 3 of 18 glucose rows, because 15 rows had their butanediol peak stuck on the floor. FAIL. iBB1018 makes no acetoin that leaves the cell anywhere, so there is no ratio to compute. FAIL by default.

Block 06e diagnosis

Explains each failure. For iBsu1147 it pushes the oxygen grid down to 0.02 and the butanediol peak is still on the floor at glucose 10 and 15. At those two levels butanediol just keeps rising as oxygen drops, so there is no best ratio. Only glucose 5 shows a real peak, at oxygen 0.42. For iBB1018 it prints the acetoin reactions. The pathway is there and acetoin gets made inside the cell, but the only reaction crossing the membrane runs inwards, so it can never get out. That is a gap in how the model was built, not biology.

What 06e means overall

The 2x gap is a result in iYO844, not a property of Bacillus subtilis.

memote report

Not a script, it is a command. memote is the standard quality scorecard for genome scale models. It reads SBML, so the JSON model gets converted first with one line of cobra, then memote runs on the converted file, then the converted file gets deleted. Score 85.6% overall. Consistency 98.2%, which covers mass balance and making energy from nothing, and backs up 03-7. Gene annotation is low at 36.7%, but nothing in this project depends on gene IDs. This grades iYO844, not the analysis.

Validation ledger, short version

PASS. 03-4 through 03-11, eight of eight. 01b-1 capacity. 01b-2 loopless. 06-B conflict survives every data based maintenance level. 02b-1 Heyman direction.

FAIL. 02-1 point prediction outside the CI. 02-6 RQ never enters the reported band. 05b-2 Moes switch out by a factor of 5.09. 06-C separation leaves the band at 70% and 90% growth floors, against a POST HOC rule. 02b-2 Heyman gap at least 4x against the model's 1.986x. 06e the separation shows up in neither other model.

DEPENDS ON A CHOICE. 06-A an ATP objective drops the separation to 1.253x, so the 2x needs a growth objective.

FRAGILE. 02-3 dropping SM-10 alone moves x0 outside the window. 02-2 the bootstrap upper bound of 14.19 is past the highest oxygen tested. 02-5 the verdict flips with the qO2 column. 02-4 a straight line fits as well as a switch.

NEGATIVE. 01b-3 the ridge is not on a phase boundary.
