# LIMITATIONS
# - X is held constant and the bacteria don't grow, so it's the dose I
#   applied, not a measured steady-state population.
# - The 2.2e-13 g/cell figure is calculated, not weighed. Another source
#   gives a number more than 2x higher. STEP 5 shows retention stays flat
#   from 1e5 to 1e9 CFU/mL, so it doesn't change the result, but the
#   figure isn't precise.
# - q_max was measured in a riboflavin overproducer (Hu 2017), not GB03.
# - None of the reservoirs actually has glucose at 10. The C:O ratio
#   doesn't change in 01, but here the absolute carbon bound does move
#   the answer (STEP 6).
# - The FVA minimum is zero for both products, so this is the maximum
#   capacity under a growth constraint. It shows the products are
#   possible, not that they'd actually happen.

# 05 - reservoir coupling
# DO balance in the reservoir:
#   dC/dt = kLa*(Cstar - C) - qO2*X - r_root
#           aeration          bugs     roots
# C, Cstar in mM, kLa in 1/h, qO2 in mmol/gDW/h, X in gDW/L, r_root in mM/h
#
# steps
# 1 - fixed qO2, sanity check
# 2 - kinetics give the ceiling, FBA picks the uptake
# 3 - add roots, sweep kLa, test H2
# 4 - sweep 4 params
# 5 - sweep X
# 6 - sweep glucose x q_max
#
# assumptions (all from papers, none measured for GB03 or this setup)
# - X comes from a CFU count, not weighed. it's a fixed dose, no growth
# - r_root assumes a root volume
# - Ks_root comes from where root respiration starts dropping
# - Ks_bact is from other species
# - q_max is from a riboflavin strain, not GB03
# - glucose 10 is a placeholder, real carbon comes from root exudates.
#   unlike script 01, the absolute amount matters here (STEP 6)
import cobra
import warnings
import json
from scipy.integrate import solve_ivp

warnings.filterwarnings("ignore")

# 1 mg/L O2 = 1/32 mM
def mgL(mmol):
    return mmol * 32.0

def mmol(mg):
    return mg / 32.0


# parameters - Claude's original values wrong, I checked and fixed them, it validated them after.
# Cstar    0.25 mM, USGS DOTABLES (8.3 mg/L at 25 C)
# Ks_bact  3 uM, oxidase Km in other bacteria is nM to 4 uM. swept 0.1-30 uM in STEP 4
# q_max    10.02 mmol/gDCW/h, Hu 2017 Microb Cell Fact 16:150, slow growth + high DO.
#          15-20 is fermenter growth, only used as an upper bound
# r_root   0.3 mM/h, Chun & Takakura 1994, using 45-100 mL root per L
# Ks_root  0.05 mM, same paper. respiration drops below ~78 uM so Ks is a bit under that
# X        1e6 CFU/mL (Benavides 2025) x 2.2e-13 g/cell (BioNumbers). swept in STEP 5
# root_DO  3 mg/L, lettuce needs 2-4 (Goto; Qin & Ferrarezi 2025)
Cstar = 0.25
Ks_bacteria = 0.003
q_max = 10.02
X = 0.00022
r_root_max = 0.3
Ks_root = 0.05
root_DO_needed = mmol(3.0)
glucose_level = 10.0

print("parameters:")
print("  Cstar", Cstar, " Ks_bacteria", Ks_bacteria, " q_max", q_max, " X", X)
print("  r_root_max", r_root_max, " Ks_root", Ks_root,
      " root_DO_needed", round(mgL(root_DO_needed), 2), "mg/L")

# STEP 1 - fixed qO2
print("")
print("STEP 1: fixed qO2")
kLa = 10.0
qO2_fixed = 5.0

def step1_equation(t, C):
    return [kLa * (Cstar - C[0]) - qO2_fixed * X]

answer = solve_ivp(step1_equation, [0, 10], [Cstar], max_step=0.1)
C_end = answer.y[0][-1]
print("  C after 10 h (solver):", C_end)

# by hand: at steady state dC/dt = 0, so C = Cstar - qO2*X/kLa
C_by_hand = Cstar - qO2_fixed * X / kLa
print("  C at steady state (by hand):", C_by_hand)
if abs(C_end - C_by_hand) < 1e-4:
    print("  they match :)")
else:
    print("  they DON'T match, something is wrong")

# STEP 2 - FBA response 
# NOTE: Claude did this part, I only understand the code, but I did NOT write it.
# kinetics = how much O2 the bugs could grab (ceiling)
# FBA = how much they actually take under that ceiling
# the ODE uses the actual number
# BD and acetoin are max output at that O2 with growth >= 50%
print("")
print("STEP 2: FBA response")

model = cobra.io.load_json_model("models2/iYO844.json")
biomass = model.reactions.get_by_id("BIOMASS_BS_10")
base_medium = dict(model.medium)

# cache by (glucose, ceiling), those are the only LP inputs.
# kinetics and X just pick the ceiling, so the cache works for the whole sweep
cache = {}


def oxygen_ceiling(C, qm, ksb):
    # michaelis-menten
    if C < 0:
        C = 0
    return qm * C / (ksb + C)


def fba_at(ceiling, glucose=None):
    # returns (used, growth, BD, acetoin)
    # when N-limited lots of O2 values give the same growth, so the solver
    # can return any of them. fix growth at max then take the smallest O2.
    if glucose is None:
        glucose = glucose_level
    key = (round(glucose, 9), round(ceiling, 9))
    if key in cache:
        return cache[key]

    md = dict(base_medium)
    md["EX_glc__D_e"] = glucose
    md["EX_o2_e"] = ceiling
    model.medium = md

    model.objective = biomass
    s = model.optimize()
    if s.status == "optimal":
        growth = s.objective_value
    else:
        growth = 0.0

    # smallest O2 that still gives that growth
    old_lb = biomass.lower_bound
    biomass.lower_bound = growth - 1e-9
    model.objective = "EX_o2_e"      # uptake is negative so max = least uptake
    p = model.optimize()
    used = -p.objective_value if p.status == "optimal" else 0.0
    biomass.lower_bound = old_lb
    model.objective = biomass

    old = biomass.lower_bound
    biomass.lower_bound = 0.5 * growth
    model.objective = "EX_btd_RR_e"
    t = model.optimize()
    bd = t.objective_value if t.status == "optimal" else 0.0
    model.objective = "EX_actn__R_e"
    u = model.optimize()
    ac = u.objective_value if u.status == "optimal" else 0.0
    biomass.lower_bound = old
    model.objective = biomass

    out = (used, growth, bd, ac)
    cache[key] = out
    return out


def max_useful_o2(glucose):
    # most O2 the cell will ever use at this glucose
    md = dict(base_medium)
    md["EX_glc__D_e"] = glucose
    md["EX_o2_e"] = 1000.0
    model.medium = md
    model.objective = biomass
    s = model.optimize()
    mu = s.objective_value if s.status == "optimal" else 0.0
    old_lb = biomass.lower_bound
    biomass.lower_bound = mu - 1e-9
    model.objective = "EX_o2_e"
    p = model.optimize()
    U = -p.objective_value if p.status == "optimal" else 0.0
    biomass.lower_bound = old_lb
    model.objective = biomass
    return U


print("  DO mg/L   ceiling   actually used   growth    BD      acetoin")
for C in [0.001, 0.005, 0.02, 0.05, 0.1, 0.156, 0.2, 0.25]:
    ceil = oxygen_ceiling(C, q_max, Ks_bacteria)
    used, mu, bd, ac = fba_at(ceil)
    print(f"  {mgL(C):7.3f}   {ceil:7.3f}   {used:13.3f}   {mu:6.4f}  {bd:6.3f}   {ac:6.3f}")

# STEP 3 - roots + aeration sweep
# NOTE: Claude did this part, I only understand the code, but I did NOT write it.
print("")
print("STEP 3: roots + aeration sweep")


def root_uptake(C, ksr):
    if C < 0:
        C = 0
    return r_root_max * C / (ksr + C)


# running an LP every bisection step is slow, so use a rule instead:
#   ceiling < c_min  -> 0 (can't cover maintenance ATP)
#   c_min to U       -> ceiling
#   above U          -> U
# c_min goes up as glucose goes down. the rule gets checked against a real LP
# at every point that gets reported
U_cache = {}


def useful_cap(glucose):
    key = round(glucose, 9)
    if key not in U_cache:
        U_cache[key] = max_useful_o2(glucose)
    return U_cache[key]


RULE = {}


def calibrate_rule(glucose):
    U = useful_cap(glucose)
    c_min = 0.0
    c = 0.05
    while c <= 20.0001:
        used, mu, bd, ac = fba_at(c, glucose)
        if used > 1e-9 or mu > 1e-9:
            c_min = c
            break
        c = c + 0.05
    # used jumps from 0 at c_min, bisect to find it exactly
    if c_min > 0:
        lo = c_min - 0.05
        hi = c_min
        for i in range(45):
            mid = (lo + hi) / 2
            used, mu, bd, ac = fba_at(mid, glucose)
            if used > 1e-9 or mu > 1e-9:
                hi = mid
            else:
                lo = mid
        c_min = hi
    RULE[round(glucose, 9)] = (U, c_min)
    worst = 0.0
    c = 0.05
    while c <= 20.0001:
        used, mu, bd, ac = fba_at(c, glucose)
        predicted = predict_used(c, glucose)
        if abs(used - predicted) > worst:
            worst = abs(used - predicted)
        c = c + 0.25
    return U, c_min, worst


def predict_used(ceiling, glucose):
    U, c_min = RULE[round(glucose, 9)]
    if ceiling < c_min:
        return 0.0
    return ceiling if ceiling < U else U


print("")
print("  calibrating the uptake rule...")
U0, cmin0, rule_gap = calibrate_rule(glucose_level)
RULE_OK = rule_gap < 1e-6
print(f"  at glucose {glucose_level}: U = {U0:.3f}, c_min = {cmin0:.2f},"
      f"  worst rule error = {rule_gap:.3e}  -> rule holds? {RULE_OK}")
if not RULE_OK:
    print("  (rule failed - using an LP every bisection step)")


def net_gain(C, kla, Xnow, qm, ksb, ksr):
    # how fast O2 goes up at this C, 0 = steady state
    ceil = oxygen_ceiling(C, qm, ksb)
    if RULE_OK:
        used = predict_used(ceil, glucose_level)
    else:
        used, mu, bd, ac = fba_at(ceil)
    return kla * (Cstar - C) - used * Xnow - root_uptake(C, ksr)


def steady_state(kla, Xnow, qm, ksb, ksr):
    # bisection: net_gain is + at C=0 and - at C=Cstar
    lo = 0.0
    hi = Cstar
    if net_gain(hi, kla, Xnow, qm, ksb, ksr) > 0:
        return hi                      # pump beats everything
    for i in range(25):   # 0.25/2^25, finer than we need
        mid = (lo + hi) / 2
        if net_gain(mid, kla, Xnow, qm, ksb, ksr) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


# kLa from 0.001 to 50, log spaced. wide because the useful range moves with X,
# peak_on_edge() catches it if it's still too narrow
kla_values = []
_k = 0.001
while _k <= 50.0001:
    kla_values.append(round(_k, 6))
    _k = _k * 1.28
X_values = [0.00022, 0.0022, 0.03]   # 1e6, 1e7, 1.4e8 CFU/mL


def run_sweep(Xnow, qm, ksb, ksr, loud):
    # one row per kLa: (kla, C, ceiling, used, bd, ac)
    rows = []
    for kla in kla_values:
        C = steady_state(kla, Xnow, qm, ksb, ksr)
        ceil = oxygen_ceiling(C, qm, ksb)
        used, mu, bd, ac = fba_at(ceil)     # real LP here, then compare to the rule
        predicted = predict_used(ceil, glucose_level)
        if abs(used - predicted) > 1e-6:
            print(f"  WARNING kLa {kla}: used {used:.4f}, rule said {predicted:.4f}")
        rows.append((kla, C, ceil, used, bd, ac))
        if loud:
            ok = C >= root_DO_needed
            print(f"  kLa {kla:<5} DO {mgL(C):6.3f} mg/L  ceil {ceil:6.2f}  used {used:6.2f}"
                  f"  BD {bd:5.2f}  AC {ac:5.2f}  roots {ok}")
    return rows


# H2 score: % of max BD you can still get with roots safe.
# plain argmax ties toward the lowest DO, which would bias it toward conflict
def bd_retention(rows, threshold):
    best_bd = rows[0][4]
    for r in rows:
        if r[4] > best_bd:
            best_bd = r[4]
    safe_bd = -1.0
    safe_kla = None
    for r in rows:
        if r[1] >= threshold and r[4] > safe_bd:
            safe_bd = r[4]
            safe_kla = r[0]
    if best_bd <= 0:
        # no BD at all, nothing to trade off
        return 0.0, 0.0, None, 1.0
    if safe_kla is None:
        return best_bd, 0.0, None, 0.0      # nothing safe, lose all of it
    return best_bd, safe_bd, safe_kla, safe_bd / best_bd


def peak_on_edge(rows):
    # True if max BD is at either end of the kLa grid
    best = rows[0][4]
    bi = 0
    for i in range(len(rows)):
        if rows[i][4] > best:
            best = rows[i][4]
            bi = i
    return bi == 0 or bi == len(rows) - 1


# of the kLa values within 0.1% of max BD, take the one with the highest DO
def best_bd_row(rows):
    best_bd = rows[0][4]
    for r in rows:
        if r[4] > best_bd:
            best_bd = r[4]
    best = None
    for r in rows:
        if r[4] >= 0.999 * best_bd:
            if best is None or r[1] > best[1]:
                best = r
    return best


saved = {}
for Xnow in X_values:
    print("")
    print("------ X =", Xnow, "gDW/L ------")
    rows = run_sweep(Xnow, q_max, Ks_bacteria, Ks_root, True)
    best = best_bd_row(rows)
    print(f"  max BD at kLa {best[0]}  DO {mgL(best[1]):.3f} mg/L"
          f"  (highest-DO kLa that still hits ~max)")

    if peak_on_edge(rows):
        print("  WARNING: max BD is on the edge of the kLa grid - widen kla_values")
    best_bd, safe_bd, safe_kla, keep = bd_retention(rows, root_DO_needed)
    if safe_kla is None:
        print(f"  no kLa keeps roots above {mgL(root_DO_needed):.0f} mg/L -> 100% of BD lost")
    else:
        print(f"  best BD with roots OK: kLa {safe_kla}  BD {safe_bd:.2f} of {best_bd:.2f}"
              f"  = {100*keep:.1f}% kept, {100*(1-keep):.1f}% lost")
    if keep < 0.95:
        print("  --> CONFLICT: can't get within 5% of max BD and keep roots safe")
    else:
        print("  --> no real conflict: near-max BD works with roots safe")

    saved[str(Xnow)] = {"kla": [r[0] for r in rows], "DO": [r[1] for r in rows],
                        "ceiling": [r[2] for r in rows], "used": [r[3] for r in rows],
                        "bd": [r[4] for r in rows], "actn": [r[5] for r in rows],
                        "root_ok": [r[1] >= root_DO_needed for r in rows]}

# for script 07 (fig 5)
saved["root_DO_needed"] = root_DO_needed
saved["Cstar"] = Cstar
f = open("coupling.json", "w")
json.dump(saved, f)
f.close()
print("")
print("saved coupling.json")

# STEP 4 - parameter sweep
# conflict = less than 95% of max BD with roots safe
# BD curve doesn't depend on the threshold, so solve once and score 4 times
print("")
print(f"STEP 4: does the conflict survive?   X = {X} gDW/L")
print("  conflict = you CAN'T get within 5% of max BD while roots stay above")
print("  the threshold. number shown is % of max BD you keep.")
print("")
print("  q_max   Ks_bact    Ks_root    2mg      3mg      4mg      5mg")

# 4.56, 10.02 B. subtilis (Hu 2017), 9.8 B. licheniformis (Rebecchi 2018),
# 15 and 20 are fermenter-level upper bounds
q_max_list = [4.56, 9.8, 10.02, 15.0, 20.0]
ks_bact_list = [0.0001, 0.0005, 0.001, 0.003, 0.01, 0.03]   # 0.1 to 30 uM
ks_root_list = [0.01, 0.03, 0.05, 0.08]
threshold_list = [2.0, 3.0, 4.0, 5.0]

tally = {}
for th in threshold_list:
    tally[th] = 0
total = 0
edge_hits = 0
# The for loop(including the nested one) below is generated by Claude.
for qm in q_max_list: 
    for ksb in ks_bact_list:
        for ksr in ks_root_list:
            rows = run_sweep(X, qm, ksb, ksr, False)
            if peak_on_edge(rows):
                edge_hits = edge_hits + 1
                print(f"  WARNING grid edge: q_max {qm} Ks_bact {ksb} Ks_root {ksr}")
            total = total + 1
            cells = ""
            for th in threshold_list:
                best_bd, safe_bd, safe_kla, keep = bd_retention(rows, mmol(th))
                if keep < 0.95:
                    tally[th] = tally[th] + 1
                    cells = cells + f"  {100*keep:5.1f}*"
                else:
                    cells = cells + f"  {100*keep:5.1f} "
            print(f"  {qm:5.1f}   {ksb:7.4f}   {ksr:6.3f}  {cells}")

print("")
print("  * = conflict (kept less than 95% of max BD)")
print("")
print("  grid-edge peaks:", edge_hits)
print("")
print("  CONFLICT RATE over", total, "parameter sets")
for th in threshold_list:
    print(f"    threshold {th:.0f} mg/L : {tally[th]:3d} / {total}"
          f"  ({100.0*tally[th]/total:.0f}%)")
print("")
print("  the 3 mg/L column is the lettuce number - that's the H2 answer")

# STEP 5 - does population size matter?
# bugs are a small part of total O2 draw so I expected X not to matter much.
# Ks_bact is varied too so the result isn't tied to one Ks
print("")
print("STEP 5: X sweep.  threshold 3 mg/L")
print("  CFU/mL      X gDW/L    q_max   Ks_bact   BD kept   conflict?")

cell_dry_mass = 2.2e-13          # g per cell, BNID 115203
cfu_list = [1e5, 1e6, 1e7, 1e8, 1e9]
spread = {}
for cfu in cfu_list:
    Xn = cfu * 1000.0 * cell_dry_mass
    for qm in [4.56, 10.02, 20.0]:
        for ksb in [0.0001, 0.003, 0.03]:
            rows = run_sweep(Xn, qm, ksb, Ks_root, False)
            best_bd, safe_bd, safe_kla, keep = bd_retention(rows, mmol(3.0))
            tag = "YES" if keep < 0.95 else "no"
            edge = "  <-- GRID EDGE" if peak_on_edge(rows) else ""
            print(f"  {cfu:9.0e}   {Xn:9.2e}  {qm:6.2f}  {ksb:8.4f}   "
                  f"{100*keep:6.1f}%   {tag}{edge}")
            key = (qm, ksb)
            if key not in spread:
                spread[key] = []
            spread[key].append(100 * keep)

print("")
print("  spread in retention from 1e5 to 1e9 CFU/mL, per (q_max, Ks):")
worst_spread = 0.0
for key in sorted(spread):
    v = spread[key]
    sp = max(v) - min(v)
    if sp > worst_spread:
        worst_spread = sp
    print(f"    q_max {key[0]:6.2f}  Ks {key[1]:7.4f}  spread {sp:5.2f} points")
print(f"  worst spread over 4 orders of magnitude in X = {worst_spread:.2f} points")
print("")
print("  hydroponic range from the papers is 1e4 - 1e6 CFU/mL")

# STEP 6 - glucose x q_max
# checking the "q_max > glucose/2.3" guess, going down to glucose 1
# since a reservoir probably doesn't have much carbon.
# q_max was measured at slow growth, but glucose 10 is fast growth
print("")
print("STEP 6: glucose x q_max.  threshold 3 mg/L, Ks and X at defaults")
print("  glucose   U      glc/2.3   q_max   max BD   BD kept   conflict?")
print("  (if max BD is ~0 the retention % doesn't mean anything)")

glucose_list = [1.0, 2.0, 3.0, 5.0, 7.5, 10.0, 15.0, 20.0]
for g in glucose_list:
    glucose_level = g
    U_g, cmin_g, gap_g = calibrate_rule(g)
    if gap_g >= 1e-6:
        print(f"  glucose {g}: uptake rule FAILED (gap {gap_g:.2e}), skipping")
        continue
    for qm in [4.56, 9.8, 10.02, 15.0, 20.0]:
        rows = run_sweep(X, qm, Ks_bacteria, Ks_root, False)
        best_bd, safe_bd, safe_kla, keep = bd_retention(rows, mmol(3.0))
        tag = "YES" if keep < 0.95 else "no"
        edge = "  <-- GRID EDGE" if peak_on_edge(rows) else ""
        flat = "  (no BD)" if best_bd < 0.01 else ""
        print(f"  {g:7.1f}  {U_g:6.2f}  {g/2.3:7.2f}  {qm:6.2f}  {best_bd:7.3f}"
              f"   {100*keep:6.1f}%   {tag}{edge}{flat}")

glucose_level = 10.0
print("")
print("  glucose changes the answer by itself. glucose/2.3 is only a rough")
print("  guide - look at the glucose 20 rows.")
