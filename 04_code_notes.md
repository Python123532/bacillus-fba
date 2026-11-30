# Code notes

# 01_sweep_fine.py: code notes

## Imports

Imports cobra, numpy, json, and warnings. numpy is saved as np so it's easier to call. The model isn't imported here. It's loaded in its own block below.

## Warning filter

Tells Python to ignore all warnings. cobra emits a lot of solver and SBML noise on every call, which would bury the printed results.

## Constants (BD, AC)

BD and AC are strings holding the exchange reaction IDs EX_btd_RR_e (butanediol) and EX_actn__R_e (acetoin). They aren't loaded from the model and they aren't paths. Cobra uses these IDs to look up the reactions.

## Load model

Loads the BiGG copy of the B. subtilis model, iYO844, from models2/, a folder with relevant bacterial models. The BioModels copy is wrong for this project because its exchange bounds are left open.

## Biomass reaction (bio)

Finds every reaction with a nonzero objective coefficient and takes the first one. The model should have exactly one such reaction, the biomass reaction, so [0] is safe only because the list has one item. If the list ever held more than one, [0] would silently pick one of them.

## Starting medium (base)

Makes a copy of the model's medium so the original isn't changed. Every run starts from this copy.

## Grids and results dict (glcs, o2s, res)

glcs and o2s are numpy arrays built with np.arange, not Python ranges. The difference matters because np.arange accepts a float step (0.25 for oxygen) and range will not. res stores them as plain lists via .tolist(), and creates empty lists for butanediol, acetoin, and mu (the maximum growth rate).

## Outer loop (glucose)

Loops through every glucose value. Three arrays are created here. rb holds butanediol production at each oxygen level. ra holds acetoin production at each oxygen level. rm holds the growth rates, one per oxygen level, for the current glucose value.

## Inner loop (oxygen): set medium and solve growth

Makes md, a copy of base, for use inside this loop. base stays unchanged for the outer loop. md is built by writing the current glucose and oxygen values into the copy, saved as floats. The medium is then set on m from md. That change only exists in memory while the script runs.

The lower bound of the biomass reaction is saved as lo. The objective is set to bio, so the solver maximizes growth and finds the highest growth rate the model allows under the current medium. The result is saved to s.

On every pass, mu is appended to rm and vals is reset to []. vals holds the two product results for the current oxygen level. The status only changes the value of mu: it's the solver's objective value if the status is optimal, and 0.0 otherwise.

## Inner loop: solve products with growth floor

Another loop over the two targets, BD and AC. It sets the lower bound of the biomass reaction to half of the maximum growth found above. That floor keeps growth at 50% of its maximum, so the bacteria can't optimize solely for product. The 50% level is an assumption the project made, not a measured value. t is then saved from solving for each target with that growth floor.

## Store results and reset objective

Inside the product loop, vals.append adds each product value if the solver found an optimal answer. If not, it adds np.nan. After the product loop, the lower bound is set back to lo, its original value.

After the oxygen loop finishes for a glucose level, rb and ra are added to res. This happens once per glucose level, not once per oxygen level. mu is already in rm from the inner loop.

## Save to JSON

Saves the results as a JSON file. JSON can't read numpy arrays natively, so they are converted first.

## Edge rule

Any optimal peak at or above 15 mmol/gDW/h of O2 is dropped. 15 is not a chosen number. It is 0.75 x 20, the top 25% of the oxygen grid, so the rule scales with the grid rather than with any biology. The reason is that a peak sitting near the edge is probably not a real peak, just the largest value the grid happened to contain.

This is a separate matter from the range of the validation data, which only reaches about 10 mmol/gCDW/h in Rebecchi. The edge rule censors model output. The Rebecchi range limits what that output can be compared against.

## Ratios and printed output

An edge filter decides which glucose levels count toward the results.

For each glucose level, the script takes the butanediol and acetoin lists and finds the oxygen level where each one is highest. np.nanargmax returns the position of the largest value and skips nan entries. rb and ra are converted to numpy arrays, so .mean() and .std() work properly. The ratios come from dividing g by ob and g by oa.

The script prints three lines at the end. The first is the butanediol mean, with its standard deviation and count. The second is the acetoin mean, with its standard deviation and count. The third is the separation, which is a ratio rather than a mean, standard deviation, or count. They are printed, not saved.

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

Be careful with the wording here. For a nonlinear least-squares fit this is a pseudo-R^2. It uses the same 1 - SS_res/SS_tot formula, but the clean "proportion of variance explained" interpretation belongs to ordinary linear regression and does not strictly carry over. Say "pseudo-R^2 of 0.62" and, if pressed, that it is the same formula applied to a nonlinear fit.

Block 7

Prints the results in a readable format that's clean, clear, and concise using print with f strings

---

# 05_reservoir_coupling.py: code notes

Forty blocks in six steps, and each step builds on the one before. Step 2 needs step 1 working, step 3 uses step 2's response function, and steps 4 to 6 all reuse step 3's sweep.

Setup

Block 1

The header comment. It gives the oxygen balance dC/dt = kLa(C* - C) - qO2*X - r_root, defines each symbol with units, lists the six steps, and gives a one-line source for each parameter. One thing worth remembering: unlike 01, the absolute amount of carbon matters here, and step 6 is the part that tests it. The longer LIMITATIONS block still needs to be added to this file.

Block 2

Imports cobra for the model, warnings to hide cobra's solver noise, json to save results, and solve_ivp from scipy.integrate for the step 1 ODE. Only solve_ivp is imported by name; the rest are whole modules.

Block 3

Unit helpers mgL and mmol. 1 mg/L of O2 is 1/32 mmol/L. The model works in mmol/L and the hydroponics papers work in mg/L, so I made the conversion a named function instead of scattering "* 32" around the file and risking a mix-up.

Block 4

Parameters: Cstar 0.25, Ks_bacteria 0.003, q_max 10.02, X 0.00022, r_root_max 0.3, Ks_root 0.05, root_DO_needed 3 mg/L, glucose_level 10. Two are worth knowing well. q_max was measured (Hu et al. 2017), but in an industrial riboflavin overproducer, not GB03. X is calculated from cells per mL times dry mass per cell, not weighed.

Block 5

Prints the parameters at the top of the run so the saved output records which settings made it.

STEP 1 fixed qO2

Block 6

Constants kLa 10 and qO2_fixed 5. Both are arbitrary. This step only needs some numbers to solve with.

Block 7

step1_equation: the balance with qO2 held constant and no roots. It returns dC/dt as a one-element list because that's the shape solve_ivp wants.

Block 8

Numerical solution. solve_ivp runs from 0 to 10 hours starting at saturation, with max_step 0.1. C_end is the last value, read with [-1].

Block 9

Hand solution and comparison. At steady state dC/dt = 0, so kLa(C* - C) = qO2*X, which rearranges to C = Cstar - qO2*X/kLa. The script computes that directly and compares it with the solver's answer. The point of step 1 is only to confirm the ODE is solved correctly before anything gets built on it. Nothing from this step goes on the poster.

STEP 2 the FBA response

Block 10

Loads the BiGG copy of iYO844, gets the biomass reaction by ID (BIOMASS_BS_10), and copies the medium.

Block 11

An empty cache dict keyed on the pair (glucose, ceiling), since those are the only two inputs the linear program depends on. The kinetic parameters change which ceiling you end up at, not what the model returns for a given ceiling. So cached entries stay valid across the whole sweep and shouldn't be cleared between parameter sets.

Block 12

oxygen_ceiling(C, qm, ksb). Michaelis-Menten. It turns a dissolved oxygen concentration into the most oxygen uptake the bacteria could sustain there. This is kinetics, not metabolism: it says what's available, not what's used.

Block 13

fba_at(ceiling, glucose). The center of the two-way coupling, and the function I should be able to explain best. It sets the ceiling as the EX_o2_e bound and runs up to four linear programs.

1. Maximise growth, to get the growth rate at that oxygen level.
2. Hold growth at that maximum and minimise oxygen uptake. This number goes into the ODE sink.
3. Hold growth at 50% of maximum and maximise butanediol.
4. Same floor, maximise acetoin.

LP 2 is the one to understand. Above a certain ceiling the cell runs out of nitrogen (NH4 sits at its bound) and extra oxygen stops changing growth, so many different oxygen uptakes give the same maximum growth and the solver just picks one. The same problem gave 17.041 on one run and 20.000 on another, and whichever came back went straight into the oxygen balance. Minimising oxygen at fixed maximum growth makes the answer deterministic and picks the parsimonious solution, which is the physically sensible one.

Sign convention: uptake is a negative flux, so maximising EX_o2_e means minimising uptake, and the result is negated before it's returned.

Block 14

max_useful_o2(glucose). Two LPs with the oxygen bound set effectively to infinity. It returns the most oxygen the cell will ever draw at that carbon bound, called U. At glucose 10, U is 17.041.

Block 15

Prints ceiling, actually used, growth, butanediol and acetoin at eight dissolved oxygen values. Printing ceiling next to used makes a mismatch easy to see, which an earlier version of this script got wrong without anyone noticing.

STEP 3 roots and the aeration sweep

Block 16

root_uptake(C, ksr). Michaelis-Menten for the roots, so they draw less oxygen when less is available.

Block 17

U_cache and useful_cap(glucose). A cached wrapper around max_useful_o2 so U gets computed once per glucose level instead of once per call.

Block 18

RULE dict and calibrate_rule(glucose). Works out the uptake rule for a given carbon bound and checks it.

Bisecting the balance with a fresh LP at every midpoint would be around 90,000 solves. Instead the parsimonious uptake follows a simple three-part rule:

- Ceiling below c_min: used is 0. The LP is infeasible here because the cell can't pay maintenance (ATPM 9) on that little oxygen, so it draws nothing.
- Ceiling from c_min up to U: used equals the ceiling, because the bound is binding.
- Ceiling at or above U: used is U.

c_min rises fast as carbon falls: about 0 at glucose 5, 0.667 at glucose 3, 1.111 at glucose 2 and 1.556 at glucose 1 (ATPM 9; these match the c_min column in the 06 output). An earlier version of the rule had no c_min term, so glucose 1, 2 and 3 were being skipped with "uptake rule FAILED" until I caught it.

The function finds c_min with a coarse scan and then bisects it down to about 1e-14. Uptake jumps from 0 to c_min, and the coarse value left the rule wrong within one step of the jump, which gave 231 warnings. It then checks the rule across the whole oxygen range and returns the worst error.

Block 19

predict_used(ceiling, glucose). Applies the three-part rule from block 18. Four lines, no solving.

Block 20

Runs calibrate_rule at the default glucose, prints U, c_min and the worst error, and sets RULE_OK. If the rule ever failed, the code falls back to a real LP at every bisection step. The rule is calibrated and checked here, then checked again at every point in block 24, never just assumed.

Block 21

net_gain. How fast dissolved oxygen is rising at a given concentration: supply from the pump minus the bacteria minus the roots. Zero means steady state. It uses the rule when RULE_OK and a real LP otherwise.

Block 22

steady_state. Finds where net_gain is zero by bisection, 25 halvings of the interval from 0 to Cstar, which is much finer than needed. Bisection works because net_gain is positive at C = 0 and negative at C = Cstar, so a crossing has to exist in between. The one special case is a pump strong enough to beat every sink, which returns Cstar right away.

Block 23

kla_values and X_values. The aeration grid is built by multiplying by 1.28 repeatedly from 0.001 to 50, giving 44 log-spaced points. Two things to defend here. It's logarithmic because kLa covers five orders of magnitude and a linear grid would put nearly all its points at the top. It goes down to 0.001 because the kLa needed for a given dissolved oxygen level scales with X. A floor of 0.05 was fine at X 0.03 but cut off the butanediol peak at X 2.2e-4: the maximum came out as 8.750 when 9.291 was sitting just below the grid, which made retention look better than it was and hid conflicts.

Block 24

run_sweep. For each kLa it solves the steady state, gets real LP values at that point, compares them with the rule and warns on any disagreement above 1e-6, then stores a row. The loud flag controls whether each row prints.

Block 25

bd_retention(rows, threshold). The hypothesis test, and the function I most need to be able to justify. It doesn't ask where the butanediol maximum sits. It asks how much of the butanediol available at any aeration rate can still be had while dissolved oxygen stays above what the roots need, and returns that as a fraction.

The earlier version found the aeration rate that maximised butanediol and checked whether the roots were safe there. That was biased: when butanediol is flat over many aeration rates, the first maximum found is the lowest kLa, which is also the lowest dissolved oxygen, so it reported a conflict almost every time. Switching to the retention question dropped the conflict rate from 96% to 70%.

It also guards the case where maximum butanediol is zero, which would otherwise divide by zero and report 100% lost when there was nothing to lose.

The 95% cutoff used elsewhere to call something a conflict is a choice, not a derived number. The tables print the actual retention in every cell so anyone can apply a different cutoff.

Block 26

peak_on_edge(rows). Returns True if the butanediol maximum lands on the first or last aeration rate, which would mean the grid might be too narrow. It runs in steps 3 to 6 and fires in five cells, all at q_max 4.56 with Ks_bacteria 0.03. Extending the grid to kLa 400 only moves butanediol from 9.310 to 9.312, so those are asymptotes and not truncations, and retention isn't overstated there.

Block 27

best_bd_row(rows). Among the aeration rates that reach essentially the maximum (within 0.1%), it reports the one with the highest dissolved oxygen. That's deliberately the opposite bias from the earlier version, which took the lowest.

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

The triple loop. For each combination it runs the sweep once, checks for a grid-edge peak, then scores it at all four thresholds. Each set is solved once and scored four times, because the threshold changes the scoring but not the oxygen balance. A conflicting cell is marked with an asterisk.

Block 33

Summary. Prints the edge-hit count and the conflict rate at each threshold. The 3 mg/L line is the lettuce number: 88 of 120, about 73%.

STEP 5 how many bacteria are actually there

Block 34

Header. Ks_bacteria is varied here along with X, because an earlier version checked X at only one Ks value and couldn't support the general claim it was being cited for.

Block 35

Constants: cell_dry_mass 2.2e-13 g (BNID 115203), five CFU/mL values from 1e5 to 1e9, and an empty spread dict.

Block 36

The triple loop: X crossed with q_max and Ks_bacteria. X is CFU/mL times 1000 times dry mass per cell. Each retention value is also appended to spread, keyed on the pair of q_max and Ks.

Block 37

Spread summary. Prints the retention spread across four orders of magnitude in X for each pair, and the worst case, 0.71 percentage points. I expected that at realistic densities the bacteria would draw under 1% of what the roots draw, so the conflict would go away. It doesn't. The trade-off is about dissolved oxygen: X only changes which aeration rate delivers a given oxygen level, not whether the butanediol-optimal band and the root-safe band overlap. The last line records that the hydroponic range in the papers is 1e4 to 1e6 CFU/mL, which is where the default sits.

STEP 6 the glucose axis

Block 38

Header. Includes a max BD column, because when maximum butanediol is near zero the retention percentage means nothing, and that should be visible instead of hidden.

Block 39

The glucose loop: eight carbon bounds from 1 to 20 crossed with five q_max values. Each glucose level needs its own calibrate_rule call, since U and c_min both depend on carbon. It sets the module-level glucose_level before sweeping so the cache and the rule use the right value.

This is the step that changed the conclusion. Butanediol capacity peaks at an oxygen uptake of roughly glucose/2.3, from the C:O invariant in 01. The roots need about 94 uM while Ks_bacteria is about 3 uM, so wherever the roots are comfortable the bacterial ceiling has already flattened out near q_max. That suggests the conflict comes down to whether q_max exceeds glucose/2.3, but the table doesn't follow that rule cleanly. At glucose 20, q_max 10.02 is above 20/2.3 = 8.7, and still 99% is kept. So it's a rough guide only and shouldn't go on the poster as a clean condition.

What the table does show: below glucose 5 every q_max tested conflicts, including 4.56, which never conflicts at glucose 10. Above glucose 15 almost nothing conflicts. The earlier conclusion that the result depended on q_max and nothing else came from only ever sweeping glucose at 5 and above.

Block 40

Reset and close. Puts glucose_level back to 10 so the module ends in a known state, and prints the caveat that glucose changes the answer on its own and glucose/2.3 is only a rough guide.

What to be ready to defend

- The 95% retention cutoff is a choice. The percentages are printed so anyone can apply a different one.
- q_max comes from a riboflavin overproducer, not GB03. A lower true value weakens the conflict at glucose 10 but doesn't weaken it below glucose 5.
- The pattern of more oxygen capacity being worse breaks at glucose 1, where retention is 59.8% at q_max 4.56 and 63.1% at 10.02.
- Maximum butanediol at glucose 1 to 3 is only 0.63 to 2.92, against 9.32 at glucose 10. The trade-off is sharper at low carbon but there's much less butanediol to trade, so both numbers have to be quoted together.
- Carbon supply from root exudates isn't measured anywhere in this project. After step 6, that's the number the conclusion rests on.
- FVA at both optima gives a minimum of zero for both compounds. The model shows maximum capacity under a growth constraint, which is necessary but not sufficient. This caveat goes with every claim in the project, not just this script.
- X is the dose applied, not a measured steady-state population, and the bacteria don't grow in this model.

# 06_controls.py: code notes

Five controls, A to E. Each asks whether a headline result still holds when the question is posed differently. The model is loaded once, and every control calls restore() afterwards, which puts bounds, medium and objective back exactly as loaded, the same way 01 does.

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

The 01 sweep on the coarse grid with the biomass objective and a 50% floor, so every control is compared against the same grid and not 01's finer one. It gives 2.251 / 1.155 / 1.950x against 01's 2.298 / 1.157 / 1.986x, so coarsening costs about 0.04 in the separation.

Control A, ATP objective

Block 6

Tests whether the 2x separation needs a growth objective at all, by maximising ATPM instead of biomass and holding ATP at 50% of its own maximum.

Important detail: ATPM ships with bounds (9.0, 9.0), fixed, not as a floor. Maximising a reaction pinned at 9 returns 9 every time, so the control would test nothing. Block 6 frees the upper bound to 1000 and restores it afterwards. An earlier version of this control missed that and its result was meaningless.

Result, and it's a negative one: the separation falls from 1.950x to 1.253x. The 2x doesn't survive an ATP objective, so it's a property of growth-constrained metabolism and not of the stoichiometry alone. Report it that way.

Control C, growth floor

Block 7

Runs the same sweep at floors of 30, 50, 70 and 90 percent to see whether the separation depends on where the floor sits.

Result: 1.943x at 30%, 1.950x at 50%, 2.432x at 70%, 3.015x at 90%. It holds at 30 and 50 and drifts upward above that, with acetoin losing points to the edge rule at 90% (n drops from 7 to 4). My earlier claim that it was robust across 30/50/70/90 isn't supported. Say it holds at 30 and 50 and drifts above that.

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

calibrate(glucose, atpm_lb) and predict(...). The same uptake rule as 05 blocks 18 and 19, recalibrated for each ATPM value. This matters because changing ATPM changes which ceilings the LP is feasible at, so c_min moves. At glucose 1 it's 1.556 at ATPM 9, 0.556 at 4.5 and 0 at ATPM 0, which is the maintenance cost showing up directly as an oxygen requirement.

Block 12

ceiling_at, root_draw, steady and retention. Compact versions of 05 blocks 12, 16, 22 and 25.

I copied these instead of importing them because 05 runs its whole sweep at import time (about ten minutes) and has no ATPM argument anywhere. The cross-check in block 13 is what guards against the two copies drifting apart.

Block 13

The results loop and the cross-check: glucose 1, 2 and 3 crossed with ATPM lower bound 9, 4.5 and 0.

Result: at ATPM 9 it gives 63.1%, 53.1% and 54.1% for glucose 1, 2 and 3, which reproduces 05 step 6 at q_max 10.02 exactly. That's how I know my copy matches 05. At ATPM 0 retention is 65.4%, 65.4% and 65.5%, so the conflict doesn't go away and the low-carbon result in 05 isn't just maintenance cost. One thing to know if asked: retention isn't ordered by ATPM at glucose 1 (63.1% at 9, 53.4% at 4.5, 65.4% at 0), and max BD also moves a lot there (0.594 at ATPM 9, 0.917 at 0).

Control E, second model

Block 14

Tries to load models2/iBsu1147.json and says why it's missing if it isn't there. It's not in BiGG, which holds exactly one Bacillus model. It was published as supplementary material to Kocabas et al. 2017, Biochem Eng J 127, which isn't open access. The GitHub repos that reference it ship derived CSVs and kcat tables, not the model. This is still the strongest control available and it's still open.

What the controls say overall

The separation holds at growth floors of 30 and 50 percent and holds across nitrogen supply, but it doesn't survive an ATP objective and it drifts above a 70 percent floor. The low-carbon conflict in 05 survives removing maintenance cost entirely. The one control that would test the model itself hasn't been run.

# 07_figures.py: code notes

Five figures, one function each, each saving its own png. Run 01 first (it writes fine.json) and 05 first (it writes coupling.json). Figures 1 to 3 read fine.json, figure 4 needs no file, and figure 5 reads coupling.json.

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

optima(glc, o2, grid). For each glucose row it finds the oxygen value with the highest product and drops any optimum at or above 0.75 times the top of the oxygen grid. That's 01's edge rule, copied here so the figures use the same filter as the numbers. Rows that are all nan are skipped. It returns the glucose values that survived and their optimal oxygen values.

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

- The point estimate is inside the window, but the interval runs past the upper edge (9.37 against 8.50). "Falls inside the window" is true of x0, not of its whole interval.
- 1.96 is the normal value. With 16 points and 2 parameters a t value (about 2.145) would give a slightly wider interval, roughly plus or minus 1.76.
- The data aren't a clean switch. Between qO2 4.3 and 9.8 the acetoin fraction jumps around: SM-V1 (4.3), SM-V4 (5.0) and SM-V5 (7.9) are all under 20% acetoin, while SM-V7 (6.1) is about 76%. That scatter is where the 0.62 comes from.
- It's the same pseudo-R2 caveat as 02: same formula, but the plain "variance explained" reading belongs to linear regression.

Figure 5

Block 11

fig5_coupling. Reads coupling.json and sorts the X keys numerically, one line style per X. Blue lines are butanediol capacity against kLa on the left axis, grey lines are dissolved oxygen in mg/L on the right axis (the stored values are mmol/L, times 32). The root minimum is root_DO_needed times 32, which is 3 mg/L. The CFU/mL in each legend entry is X divided by dry mass per cell times 1000, the same conversion as 05 step 5.

Block 12

The green shaded region is the range of kLa where dissolved oxygen is at or above the root minimum, drawn for the first key after sorting (the smallest X). I shaded the aeration range and not the dissolved oxygen band, because the band covered most of the panel and made everything look safe. Check that the smallest X is the one you mean to call the default. If the default is 2.2e-4 and the three values are 1e5, 1e6 and 1e7 CFU/mL, the smallest is not the default.

The x axis is log because the kLa grid is log-spaced. The right axis top is 15 percent above the largest dissolved oxygen value.
