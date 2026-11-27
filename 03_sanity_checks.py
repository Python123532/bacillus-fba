# 03_sanity_checks.py
# sanity checks for iYO844 (B. subtilis) before using it for anything
# check 1 = zero input, check 2 = glucose 5-8, check 3 = protons

import warnings
import cobra

warnings.filterwarnings("ignore")

# load model (BiGG version, NOT biomodels)
model = cobra.io.load_json_model("models2/iYO844.json")

# find biomass reaction
biomass_id = None
for r in model.reactions:
    if r.objective_coefficient != 0:
        biomass_id = r.id
print("Model:", model.id, "| biomass:", biomass_id, "| exchanges:", len(model.exchanges))
print()

tol = 1e-6


# ---------------- CHECK 1: zero input ----------------
# close all the exchanges so nothing can come in
with model:
    for rxn in model.boundary:
        rxn.lower_bound = 0
    # 1a: the test as written in the handoff, ATPM left at 9
    sol = model.optimize()
    status1a = sol.status
    if status1a == "optimal":
        growth1a = sol.objective_value
    else:
        growth1a = None

    # 1b: same thing but ATPM set to 0, so the LP can solve and give a growth number
    model.reactions.get_by_id("ATPM").lower_bound = 0
    sol = model.optimize()
    status1b = sol.status
    if status1b == "optimal":
        growth1b = sol.objective_value
    else:
        growth1b = None

# DELIBERATE CHOICE: 1a counts "infeasible" as PASS, even though the handoff's
# pass condition is "growth exactly 0". why:
#   - infeasible means no flux of any kind is possible with zero input, because
#     ATPM forces 9 ATP/gDW/h that nothing can supply. growth > 0 is impossible too.
#   - the failure this check is looking for is free biomass from nothing. that
#     would show up as optimal with growth > 0, which still FAILs here.
#   - the literal "growth = 0" condition is tested separately in 1b (ATPM = 0),
#     and that one has to be optimal with growth = 0 to pass. no weakening.
if status1a == "infeasible" or (status1a == "optimal" and abs(growth1a) < tol):
    result1a = "PASS"
else:
    result1a = "FAIL"
if status1b == "optimal" and abs(growth1b) < tol:
    result1b = "PASS"
else:
    result1b = "FAIL"

print("[1a] Zero input, ATPM=9:", result1a, " status =", status1a)
print("      finding: with no inputs the model can't make the 9 ATP for maintenance, so no flux is possible")
if growth1b is None:
    print("[1b] Zero input, ATPM=0:", result1b, " status =", status1b, "(no growth value)")
else:
    print("[1b] Zero input, ATPM=0:", result1b, " growth = %.2e /h (status %s)" % (growth1b, status1b))


# ---------------- CHECK 2: glucose 5 to 8 ----------------
glucose_levels = [5, 6, 7, 8]
growth_list = []
status_list = []
nh4_list = []

for g in glucose_levels:
    with model:
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = -g
        sol = model.optimize()
        status_list.append(sol.status)
        if sol.status == "optimal":
            growth_list.append(sol.objective_value)
            # check if nh4 is maxed out
            nh4_flux = sol.fluxes["EX_nh4_e"]
            nh4_lb = model.reactions.get_by_id("EX_nh4_e").lower_bound
            if abs(nh4_flux - nh4_lb) < tol:
                nh4_list.append(True)
            else:
                nh4_list.append(False)
        else:
            growth_list.append(None)
            nh4_list.append(False)

all_good = True
for i in range(len(glucose_levels)):
    if status_list[i] != "optimal":
        all_good = False
    elif growth_list[i] < 0.4 or growth_list[i] > 0.7:
        all_good = False

if all_good:
    result2 = "PASS"
else:
    result2 = "FAIL"
good_growths = []
for x in growth_list:
    if x is not None:
        good_growths.append(x)
if len(good_growths) > 0:
    print("[2] Glucose 5-8:", result2, " growth = %.3f-%.3f /h (target 0.4-0.7)"
          % (min(good_growths), max(good_growths)))
else:
    print("[2] Glucose 5-8:", result2, " no level solved optimally")
for i in range(len(glucose_levels)):
    if growth_list[i] is None:
        line = "      glucose %d: no growth value (%s)" % (glucose_levels[i], status_list[i])
    else:
        line = "      glucose %d: %.4f /h (%s)" % (glucose_levels[i], growth_list[i], status_list[i])
    if nh4_list[i] == True:
        line = line + "  <- NH4 uptake at its bound"
    print(line)


# ---------------- CHECK 3: protons ----------------
h_bounds = model.reactions.get_by_id("EX_h_e").bounds

# test a: only protons coming in, can it grow or make atp?
with model:
    for rxn in model.boundary:
        rxn.lower_bound = 0
    model.reactions.get_by_id("EX_h_e").lower_bound = -1000
    model.reactions.get_by_id("ATPM").lower_bound = 0
    growth_h_only = model.slim_optimize()
with model:
    for rxn in model.boundary:
        rxn.lower_bound = 0
    model.reactions.get_by_id("EX_h_e").lower_bound = -1000
    model.reactions.get_by_id("ATPM").lower_bound = 0
    model.objective = "ATPM"
    atp_h_only = model.slim_optimize()

# test b: glucose 6, no oxygen, default medium. how many protons can it pull in?
# (negative flux = import). only glucose and O2 are changed here, the rest of the
# default medium stays open, so print what's open
with model:
    model.reactions.get_by_id("EX_glc__D_e").lower_bound = -6
    model.reactions.get_by_id("EX_o2_e").lower_bound = 0
    open_uptakes = []
    for rxn in model.boundary:
        if rxn.lower_bound < 0 and rxn.id != "EX_h_e":
            open_uptakes.append(rxn.id)
    model.objective = "EX_h_e"
    model.objective_direction = "min"
    min_h_flux = model.slim_optimize()

# test c: same but EVERYTHING closed except glucose and protons, so no other
# exchange can be the route protons come in through
with model:
    for rxn in model.boundary:
        rxn.lower_bound = 0
    model.reactions.get_by_id("EX_glc__D_e").lower_bound = -6
    model.reactions.get_by_id("EX_h_e").lower_bound = -1000
    model.objective = "EX_h_e"
    model.objective_direction = "min"
    min_h_flux_strict = model.slim_optimize()

# slim_optimize gives nan if the solve fails, and nan fails every comparison -> FAIL
ok_a = abs(growth_h_only) < tol and abs(atp_h_only) < tol
ok_b = min_h_flux >= -tol
ok_c = min_h_flux_strict >= -tol
if ok_a and ok_b and ok_c:
    result3 = "PASS"
else:
    result3 = "FAIL"

print("[3] Proton uptake:", result3)
print("      protons-only growth          = %.2e /h   (must be 0)" % growth_h_only)
print("      protons-only max ATP         = %.2e      (must be 0)" % atp_h_only)
print("      min EX_h_e, glc 6, O2 0      = %.3f      (must be >= 0, negative = import)" % min_h_flux)
print("      min EX_h_e, glc + H+ only    = %.3f      (must be >= 0)" % min_h_flux_strict)
print("      open uptakes in the glc 6 test:", ", ".join(open_uptakes))
print("      note: EX_h_e bounds in file are", h_bounds, "(open), but no pathway can use imported protons")

# o2 sweep with protons open and closed. this is its own check (3d): if open
# protons gave free proton-motive force, the open column would stay high as O2
# drops. PASS only if both columns match at every O2 level and growth hits 0 at
# O2 = 0 (glucose alone, no O2, can't support growth in this model).
print("      O2 sweep at glucose 6 (growth /h), protons open | closed:")
o2_levels = [20, 10, 5, 2, 1, 0]
max_diff = 0.0
sweep_ok = True
growth_at_zero_o2 = None
for o in o2_levels:
    with model:
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = -6
        model.reactions.get_by_id("EX_o2_e").lower_bound = -o
        model.reactions.get_by_id("EX_h_e").lower_bound = h_bounds[0]
        growth_open = model.slim_optimize()
    with model:
        model.reactions.get_by_id("EX_glc__D_e").lower_bound = -6
        model.reactions.get_by_id("EX_o2_e").lower_bound = -o
        model.reactions.get_by_id("EX_h_e").lower_bound = 0
        growth_closed = model.slim_optimize()
    print("      O2 %2d: %.3f | %.3f" % (o, round(growth_open, 3) + 0.0, round(growth_closed, 3) + 0.0))
    # nan (failed solve) fails these comparisons, so it counts as FAIL
    diff = abs(growth_open - growth_closed)
    if not (diff < tol):
        sweep_ok = False
    elif diff > max_diff:
        max_diff = diff
    if o == 0:
        growth_at_zero_o2 = growth_open

if not (abs(growth_at_zero_o2) < tol):
    sweep_ok = False
if sweep_ok:
    result3d = "PASS"
else:
    result3d = "FAIL"
print("[3d] O2 sweep, protons open vs closed:", result3d)
print("      max |open - closed| = %.2e /h   (must be < 1e-6, solver tolerance)" % max_diff)
print("      growth at O2 0, open = %.2e /h   (must be 0)" % (round(growth_at_zero_o2, 9) + 0.0))
