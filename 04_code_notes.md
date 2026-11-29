Code notes

---

01_sweep_fine.py: code notes

# Imports

Imports cobra, numpy, json, and warnings. numpy is saved as np so it's easier to call. The model isn't imported here. It's loaded in its own block below.

# Warning filter

Tells Python to ignore all warnings. cobra emits a lot of solver and SBML noise on every call, which would bury the printed results.

# Constants (BD, AC)

BD and AC are strings holding the exchange reaction IDs EX_btd_RR_e (butanediol) and EX_actn__R_e (acetoin). They aren't loaded from the model and they aren't paths. Cobra uses these IDs to look up the reactions.

# Load model

Loads the BiGG copy of the B. subtilis model, iYO844, from models2/, a folder with relevant bacterial models. The BioModels copy is wrong for this project because its exchange bounds are left open.

# Biomass reaction (bio)

Finds every reaction with a nonzero objective coefficient and takes the first one. The model should have exactly one such reaction, the biomass reaction, so [0] is safe only because the list has one item. If the list ever held more than one, [0] would silently pick one of them.

# Starting medium (base)

Makes a copy of the model's medium so the original isn't changed. Every run starts from this copy.

# Grids and results dict (glcs, o2s, res)

glcs and o2s are numpy arrays built with np.arange, not Python ranges. The difference matters because np.arange accepts a float step (0.25 for oxygen) and range will not. res stores them as plain lists via .tolist(), and creates empty lists for butanediol, acetoin, and mu (the maximum growth rate).

# Outer loop (glucose)

Loops through every glucose value. Three arrays are created here. rb holds butanediol production at each oxygen level. ra holds acetoin production at each oxygen level. rm holds the growth rates, one per oxygen level, for the current glucose value.

# Inner loop (oxygen): set medium and solve growth

Makes md, a copy of base, for use inside this loop. base stays unchanged for the outer loop. md is built by writing the current glucose and oxygen values into the copy, saved as floats. The medium is then set on m from md. That change only exists in memory while the script runs.

The lower bound of the biomass reaction is saved as lo. The objective is set to bio, so the solver maximizes growth and finds the highest growth rate the model allows under the current medium. The result is saved to s.

On every pass, mu is appended to rm and vals is reset to []. vals holds the two product results for the current oxygen level. The status only changes the value of mu: it's the solver's objective value if the status is optimal, and 0.0 otherwise.

# Inner loop: solve products with growth floor

Another loop over the two targets, BD and AC. It sets the lower bound of the biomass reaction to half of the maximum growth found above. That floor keeps growth at 50% of its maximum, so the bacteria can't optimize solely for product. The 50% level is an assumption the project made, not a measured value. t is then saved from solving for each target with that growth floor.

# Store results and reset objective

Inside the product loop, vals.append adds each product value if the solver found an optimal answer. If not, it adds np.nan. After the product loop, the lower bound is set back to lo, its original value.

After the oxygen loop finishes for a glucose level, rb and ra are added to res. This happens once per glucose level, not once per oxygen level. mu is already in rm from the inner loop.

# Save to JSON

Saves the results as a JSON file. JSON can't read numpy arrays natively, so they are converted first.

# Edge rule

Any optimal peak at or above 15 mmol/gDW/h of O2 is dropped. 15 is not a chosen number. It is 0.75 x 20, the top 25% of the oxygen grid, so the rule scales with the grid rather than with any biology. The reason is that a peak sitting near the edge is probably not a real peak, just the largest value the grid happened to contain.

This is a separate matter from the range of the validation data, which only reaches about 10 mmol/gCDW/h in Rebecchi. The edge rule censors model output. The Rebecchi range limits what that output can be compared against.

# Ratios and printed output

An edge filter decides which glucose levels count toward the results.

For each glucose level, the script takes the butanediol and acetoin lists and finds the oxygen level where each one is highest. np.nanargmax returns the position of the largest value and skips nan entries. rb and ra are converted to numpy arrays, so .mean() and .std() work properly. The ratios come from dividing g by ob and g by oa.

The script prints three lines at the end. The first is the butanediol mean, with its standard deviation and count. The second is the acetoin mean, with its standard deviation and count. The third is the separation, which is a ratio rather than a mean, standard deviation, or count. They are printed, not saved.

02_validation_fit.py: code notes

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

Since this is a nonlinear fit, it's technically a pseudo-R^2. It uses the same 1 - SS_res/SS_tot formula, but the "proportion of variance explained" meaning comes from linear regression and doesn't fully carry over, so I call it a pseudo-R^2 of 0.62.

Block 7

Prints the results in a readable format that's clean, clear, and concise using print with f strings

---

05_reservoir_coupling.py: code notes

There are forty blocks split up under the six steps. Each step depends on the one before it. Step 2 only works if step 1 works, step 3 uses step 2's response function, and steps 4 to 6 all reuse step 3's sweep.

Setup

Block 1

Writes out the oxygen balance dC/dt = kLa(C* - C) - qO2*X - r_root, gives every symbol and its units, and lists the six steps. It also lists the assumptions, since none of the parameters were measured for GB03 or this setup.

Block 2

Imports cobra for the metabolic model, warnings to hide cobra's solver noise, json to save results, and solve_ivp from scipy.integrate for the step 1 ODE. Only solve_ivp is imported by name, the rest are whole modules.

Block 3

Unit helpers (mgL, mmol). Two one-line converters, since 1 mg/L of O2 is 1/32 mmol/L. The model uses mmol/L and the hydroponics papers use mg/L. I made them functions instead of putting "* 32" everywhere so the two units don't get mixed up.

Block 4

Parameters and citations. Cstar, Ks_bacteria, q_max, X, r_root_max, Ks_root, root_DO_needed, and glucose_level. The comment above each one has its source. q_max = 10.02 was measured (Hu et al. 2017), but in a riboflavin overproducer, not GB03. X = 2.2e-4 gDW/L comes from cells per mL times dry mass per cell, so it wasn't weighed.

Block 5

Prints the parameter values so they show up in the output.

STEP 1 fixed qO2

Block 6

Sets kLa = 10 and qO2_fixed = 5. Both are arbitrary, this step just needs numbers to solve with.

Block 7

step1_equation. The balance with qO2 held constant and no roots. Returns dC/dt as a one-item list, since that's the shape solve_ivp wants.

Block 8

Solves it numerically. solve_ivp goes from 0 to 10 hours starting at saturation, with max_step 0.1 to keep the steps small. C_end takes the last value with [-1].

Block 9

Solves it by hand and compares. At steady state dC/dt = 0, so kLa(C* - C) = qO2*X, which rearranges to C = Cstar - qO2*X/kLa. The script calculates that and checks it against the solver within 1e-4. This makes sure the ODE is being solved right before anything else gets built on it.

STEP 2 the FBA response

Block 10

Loads the BiGG copy of iYO844, gets the biomass reaction by its ID (BIOMASS_BS_10, instead of searching by objective coefficient like in 01), and saves a copy of the medium.

Block 11

An empty dict for caching, keyed on (glucose, ceiling). Those are the only two inputs the LP depends on. The kinetic parameters only change which ceiling you end up at, not what the model gives back for that ceiling, so the cache stays good for the whole sweep and doesn't get cleared.

Block 12

oxygen_ceiling(C, qm, ksb). Michaelis-Menten. Turns a dissolved oxygen concentration into the most oxygen the bacteria could take up there. This is kinetics, not metabolism, so it's what's available, not what gets used.

Block 13

fba_at(ceiling, glucose). This is the main part of the coupling. It sets the ceiling as the EX_o2_e bound and runs up to four LPs.

1. Maximize growth, which gives the growth rate at that oxygen level.
2. Hold growth at that max and minimize oxygen uptake. This number goes into the ODE.
3. Hold growth at 50% of max and maximize butanediol.
4. Same floor, maximize acetoin.

LP 2 is needed because above a certain ceiling the cell runs out of nitrogen (NH4 hits its bound), so extra oxygen doesn't change growth anymore. That means lots of different oxygen uptakes give the same max growth, and the solver just picks one. Two runs of the same problem gave 17.041 and 20.000, and whichever one came back went into the oxygen balance. Minimizing oxygen at max growth makes it give the same answer every time, and it picks the smallest uptake, which makes the most sense physically.

Uptake is a negative flux, so maximizing EX_o2_e is the same as minimizing uptake. The result gets flipped to positive before it's returned.

Block 14

max_useful_o2(glucose). Two LPs with the oxygen bound set to 1000 (basically unlimited), which gives the most oxygen the cell will ever use at that glucose level. This is called U. At glucose 10, U = 17.041.

Block 15

Prints ceiling, actually used, growth, butanediol, and acetoin at eight dissolved oxygen values. Printing ceiling next to used shows if they don't match, which an earlier version got wrong without showing it.

STEP 3 roots and the aeration sweep

Block 16

root_uptake(C, ksr). Michaelis-Menten for the roots. They take up less oxygen when there's less of it.

Block 17

U_cache and useful_cap(glucose). Caches max_useful_o2 so U is only calculated once per glucose level instead of every call.

Block 18

RULE dict and calibrate_rule(glucose). Figures out the uptake rule for a glucose level and checks it.

Running a new LP at every bisection step would be around 90,000 solves. Instead the uptake follows a simple rule.

- Ceiling below c_min, used = 0. The LP is infeasible here because the cell can't cover maintenance (ATPM = 9) on that little oxygen, so it takes up nothing.
- Ceiling from c_min to U, used = the ceiling, since the bound is what's limiting it.
- Ceiling at or above U, used = U.

c_min goes up a lot as glucose goes down, about 0 at glucose 5, 0.75 at glucose 3, 1.25 at glucose 2, and 1.60 at glucose 1. An earlier version didn't have c_min at all, which is why glucose 1, 2, and 3 were getting skipped with "uptake rule FAILED" until I caught it.

It finds c_min with a coarse scan and then bisects it down to about 1e-14. Uptake jumps straight from 0 to c_min, so a rough value made the rule wrong right next to the jump, which gave 231 warnings. After that it checks the rule across the whole oxygen range and returns the worst error.

Block 19

predict_used(ceiling, glucose). Applies the rule from block 18. Four lines, no solving.

Block 20

Runs calibrate_rule at the default glucose, prints U, c_min, and the worst error, and sets RULE_OK. If the rule fails, the code uses a real LP at every bisection step instead. The rule also gets checked again at every point in block 24.

Block 21

net_gain(...). Gives how fast dissolved oxygen is going up at a certain concentration, which is the pump's supply minus the bacteria minus the roots. Zero means steady state. Uses the rule if RULE_OK, otherwise a real LP.

Block 22

steady_state(...). Finds where net_gain is zero using bisection, 25 halvings between 0 and Cstar, which is way finer than needed. Bisection works because net_gain is positive at C = 0 and negative at C = Cstar, so it has to cross zero somewhere in between. The only special case is when the pump is strong enough to beat every sink, and then it just returns Cstar.

Block 23

kla_values and X_values. The aeration grid, made by multiplying by 1.28 from 0.001 up to 50, so 44 log-spaced points. It's logarithmic because kLa covers five orders of magnitude, and a linear grid would put almost all its points at the top. It goes down to 0.001 because the kLa needed for a certain dissolved oxygen level scales with X. A floor of 0.05 was fine at X = 0.03 but cut off the butanediol peak at X = 2.2e-4. It reported a max of 8.750 when 9.291 was just below the grid, which made retention look higher and hid conflicts.

Block 24

run_sweep(...). For each kLa it solves the steady state, gets real LP values at that point, compares them to the rule, warns if they're off by more than 1e-6, and saves a row. The loud flag decides if each row prints. A clean run has no warnings.

Block 25

bd_retention(rows, threshold). This is the actual hypothesis test. It doesn't ask where the butanediol max is. It asks how much of the max butanediol you can still get while keeping dissolved oxygen above what the roots need, and returns that as a fraction.

The earlier version found the kLa with the most butanediol and checked if the roots were safe there. That was biased, because when butanediol is flat across a lot of kLa values, the first max it finds is the lowest kLa, which is also the lowest dissolved oxygen. So it reported a conflict almost every time. Switching to retention dropped the conflict rate from 96% to 70%.

It also handles the case where max butanediol is zero, which would otherwise divide by zero and say 100% was lost when there was nothing to lose.

The 95% cutoff for calling something a conflict is a choice I made, not something derived. The tables print the actual retention in every cell so someone could use a different cutoff.

Block 26

peak_on_edge(rows). Returns True if the butanediol max is on the first or last kLa, which would mean the grid might be too narrow. It runs in steps 3 to 6. It goes off in five cells, all at q_max 4.56 with Ks_bacteria 0.03. Pushing the grid to kLa 400 only moves butanediol from 9.310 to 9.312, so those are just leveling off, not getting cut off, and retention isn't overstated there.

Block 27

best_bd_row(rows). Out of the kLa values that get within 0.1% of the max, it reports the one with the highest dissolved oxygen. This is the opposite of the earlier version, which took the lowest.

Block 28

Step 3 main loop and coupling.json. Runs the sweep at three X values, prints every row, reports the max, the best root-safe butanediol, the percent kept, and whether it counts as a conflict. Then it writes coupling.json for the figure script, with three X values and 44 kLa values each, plus dissolved oxygen, ceiling, used, butanediol, acetoin, and a root-safe flag.

STEP 4 the parameter sweep

Block 29

Header. Prints what counts as a conflict so the table makes sense without the code.

Block 30

Parameter lists. Five q_max values, six Ks_bacteria from 0.1 uM to 30 uM, four Ks_root, and four thresholds. That's 120 parameter sets.

Block 31

Counters. A tally for each threshold, a total, and edge_hits.

Block 32

Triple loop. For each combination it runs the sweep once, checks for a grid-edge peak, then scores it at all four thresholds. Each set only gets solved once and scored four times, since the threshold changes the scoring but not the oxygen balance. Conflicts get an asterisk.

Block 33

Summary. Prints the edge-hit count and the conflict rate at each threshold. The 3 mg/L line is the lettuce number, 88 of 120, about 73%.

STEP 5 how many bacteria are actually there

Block 34

Header. Says Ks_bacteria is varied here too, since an earlier version only checked X at one Ks value and couldn't back up the general claim.

Block 35

Constants. cell_dry_mass = 2.2e-13 g (BNID 115203), five CFU/mL values from 1e5 to 1e9, and an empty spread dict.

Block 36

Triple loop. X crossed with q_max and Ks_bacteria. X is CFU/mL times 1000 times dry mass per cell. Each retention value also gets added to spread, keyed on (q_max, Ks).

Block 37

Spread summary. Prints how much retention changes across four orders of magnitude in X for each (q_max, Ks) pair, and the worst one, 0.71 percentage points. I expected that at realistic densities the bacteria use less than 1% of what the roots use, so the conflict would go away. It doesn't. The trade-off is about dissolved oxygen, and X only changes which kLa gets you to a certain oxygen level, not whether the best butanediol range and the root-safe range overlap.

STEP 6 the glucose axis

Block 38

Header. Has a max BD column, since if max butanediol is close to zero the retention percent doesn't mean anything, and that should be visible.

Block 39

Glucose loop. Eight glucose levels from 1 to 20 crossed with five q_max values. Each glucose level needs its own calibrate_rule call, since U and c_min both depend on glucose. It sets glucose_level before sweeping so the cache and the rule use the right value.

This step changed the conclusion. Butanediol peaks at an oxygen uptake of about glucose/2.3, from the C:O invariant in 01. The roots need about 94 uM while Ks_bacteria is about 3 uM, so anywhere the roots are fine, the bacterial ceiling is already close to q_max. That makes it seem like the conflict just comes down to whether q_max is bigger than glucose/2.3, but the table doesn't follow that cleanly. At glucose 20, q_max 10.02 is bigger than 20/2.3 = 8.7 but 99% is still kept. So it's only a rough guide, not an exact condition.

What the table does show is that below glucose 5 every q_max conflicts, even 4.56, which never conflicts at glucose 10. Above glucose 15 almost nothing conflicts. Before this, it looked like the result only depended on q_max, but that was only because I never swept glucose below 5.

Block 40

Reset and closing. Sets glucose_level back to 10 and prints that glucose changes the answer by itself.

Limitations

The 95% retention cutoff is a choice. The percentages are printed so a different cutoff can be used.

q_max comes from a riboflavin overproducer, not GB03. If the real value is lower, the conflict at glucose 10 gets weaker, but it doesn't change below glucose 5.

The pattern of more oxygen capacity being worse breaks at glucose 1, where retention is 59.8% at q_max 4.56 and 63.1% at 10.02.

Max butanediol at glucose 1 to 3 is only 0.63 to 2.92, compared to 9.32 at glucose 10. The trade-off is sharper at low glucose, but there's a lot less butanediol to trade, so both numbers need to be reported together.

The carbon from root exudates isn't measured anywhere in this project, and after step 6 that's what the conclusion depends on.

FVA at both optima gives a minimum of zero for both products. The model only shows max capacity under a growth constraint, which is necessary but not sufficient. This applies to every result in the project, not just this script.
