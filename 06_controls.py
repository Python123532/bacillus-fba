# 06 - controls
# do the 2x separation (01) and the low-carbon conflict (05) still show up
# if the question is asked a different way?
#
#   A  ATP objective     maximise ATPM instead of biomass
#   B  ATPM sensitivity  is the low-carbon conflict just maintenance cost?
#   C  growth floor      30 / 50 / 70 / 90 %
#   D  medium            NH4 bound 2.5 / 5 / 10
#   E  second model      lives in its own script, 06e_second_model.py
#
# model is loaded once. every control saves the bounds + objective and puts
# them back after, same as 01. everything prints to stdout, so redirect to
# 06_controls_output.txt

import cobra
import warnings
import math
import time

warnings.filterwarnings("ignore")
start = time.time()

model = cobra.io.load_json_model("models2/iYO844.json")
biomass = model.reactions.get_by_id("BIOMASS_BS_10")
atpm = model.reactions.get_by_id("ATPM")
base_medium = dict(model.medium)
BD, AC = "EX_btd_RR_e", "EX_actn__R_e"

# ATPM comes fixed at (9, 9) in the file, it isn't a floor. maximising it
# would just return 9 every time and control A would test nothing, so A
# opens up the upper bound. saving the originals so they can go back.
ATPM_BOUNDS = atpm.bounds
BIO_BOUNDS = biomass.bounds
print("ATPM ships as", ATPM_BOUNDS, " biomass as", BIO_BOUNDS)


def restore():
    # back to how the model loaded
    atpm.bounds = ATPM_BOUNDS
    biomass.bounds = BIO_BOUNDS
    model.medium = dict(base_medium)
    model.objective = biomass
    model.objective_direction = "max"


# coarser grid than 01 (that one steps by 1 and 0.25), used for A, C, D
GLCS = [3.0, 5.0, 7.0, 9.0, 11.0, 13.0, 15.0, 17.0, 19.0]
O2S = [round(0.5 + 0.5 * i, 2) for i in range(40)]      # 0.5 .. 20.0
EDGE = 0.75 * O2S[-1]


def mean_sd(v):
    m = sum(v) / len(v)
    if len(v) < 2:
        return m, 0.0
    return m, math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1))


def sweep(driver, floor_frac, medium):
    # driver = the reaction that gets held at floor_frac of its own max
    # returns (BD C:O mean, sd, n, AC C:O mean, sd, n)
    rb, ra = [], []
    for g in GLCS:
        best_bd, obd = -1.0, None
        best_ac, oac = -1.0, None
        for o in O2S:
            md = dict(medium)
            md["EX_glc__D_e"] = g
            md["EX_o2_e"] = o
            model.medium = md

            model.objective = driver
            s = model.optimize()
            top = s.objective_value if s.status == "optimal" else 0.0

            lo = driver.lower_bound
            driver.lower_bound = floor_frac * top # Claude made an error here with it, I later fixed it.
            model.objective = BD
            t = model.optimize()
            bd = t.objective_value if t.status == "optimal" else -1.0
            model.objective = AC
            u = model.optimize()
            ac = u.objective_value if u.status == "optimal" else -1.0
            driver.lower_bound = lo
            model.objective = driver

            if bd > best_bd:
                best_bd, obd = bd, o
            if ac > best_ac:
                best_ac, oac = ac, o
        if obd is not None and best_bd > 0 and obd < EDGE:
            rb.append(g / obd)
        if oac is not None and best_ac > 0 and oac < EDGE:
            ra.append(g / oac)
    if not rb or not ra:
        return None
    mb, sb = mean_sd(rb)
    ma, sa = mean_sd(ra)
    return mb, sb, len(rb), ma, sa, len(ra)


def report(tag, r):
    if r is None:
        print(f"  {tag}: no usable points")
        return
    mb, sb, nb, ma, sa, na = r
    print(f"  {tag}")
    print(f"    2,3-BD  C:O* = {mb:.3f} +/- {sb:.3f}  n={nb}")
    print(f"    acetoin C:O* = {ma:.3f} +/- {sa:.3f}  n={na}")
    print(f"    separation   = {mb/ma:.3f}x")


# baseline on the coarse grid so the controls compare against like for like
print("")
print("=" * 62)
print("BASELINE  biomass objective, growth floor 50%, coarse grid")
print("=" * 62)
restore()
base_r = sweep(biomass, 0.5, base_medium)
report("baseline", base_r)
print("  (01 on its finer grid gives 2.298 / 1.157 / 1.986x)")

# control A
print("")
print("=" * 62)
print("CONTROL A  ATP objective instead of biomass")
print("=" * 62)
print("  tests whether the 2x separation needs a growth objective at all")
print("  JUSTIFICATION Schuetz, Kuepfer & Sauer 2007, Mol Syst Biol 3:119.")
print("  across 11 objectives in E. coli no single one fit every condition.")
print("  nutrient-scarce chemostat conditions were best fit by maximising ATP")
print("  or biomass yield, unlimited batch growth by nonlinear ATP-yield-per-")
print("  flux. a nutrient-poor reservoir resembles the nutrient-scarce case,")
print("  so both biomass and ATP objectives are defensible and both get reported.")
print("  NOTE ATPM ships fixed at (9, 9). the upper bound is freed to 1000")
print("  here, otherwise 'maximise ATPM' returns 9 everywhere and the")
print("  control is vacuous. biomass is left free, so the cell need not grow.")
restore()
atpm.upper_bound = 1000.0
a_r = sweep(atpm, 0.5, base_medium)
report("ATP objective, ATP floor 50%", a_r)
if a_r and base_r:
    print(f"    baseline separation {base_r[0]/base_r[3]:.3f}x -> "
          f"ATP separation {a_r[0]/a_r[3]:.3f}x")
restore()

# control C
print("")
print("=" * 62)
print("CONTROL C  growth floor 30 / 50 / 70 / 90 %")
print("=" * 62)
print("  tests whether the separation depends on where the growth floor sits")
print("  POST HOC pass rule, NOT pre-registered: separation within +/-10% of")
print("  2.00, i.e. 1.80 to 2.20. this band was written down AFTER the 70% and")
print("  90% numbers were already known, so it is a stated criterion and not a")
print("  prediction. by it, 30% and 50% pass and 70% and 90% fail.")
for frac in [0.3, 0.5, 0.7, 0.9]:
    restore()
    report(f"growth floor {int(frac*100)}%", sweep(biomass, frac, base_medium))

# control D
print("")
print("=" * 62)
print("CONTROL D  ammonium bound 2.5 / 5 / 10")
print("=" * 62)
print("  NH4 is binding at high glucose (03 found it at its bound by")
print("  glucose 8), so the ratio is checked against the nitrogen supply")
for nh4 in [2.5, 5.0, 10.0]:
    restore()
    med = dict(base_medium)
    med["EX_nh4_e"] = nh4
    report(f"NH4 bound {nh4}", sweep(biomass, 0.5, med))
restore()

# control B - is the low-carbon conflict just maintenance cost?
# redoes the 05 step 6 logic at glucose 1-3 with ATPM fixed at five levels.
# i rewrote the 05 pieces here instead of importing them because 05 runs its
# whole sweep on import and has no ATPM argument. the check at the bottom
# compares against 05's numbers at ATPM = 9.
Cstar = 0.25
Ks_bacteria = 0.003
q_max = 10.02
X = 0.00022
r_root_max = 0.3
Ks_root = 0.05
root_DO = 3.0 / 32.0

KLAS = []
_k = 0.001
while _k <= 50.0001:
    KLAS.append(round(_k, 6))
    _k = _k * 1.28

fcache = {}
rule = {}


def fba_at(ceiling, glucose, atpm_lb):
    key = (round(glucose, 9), round(ceiling, 9), atpm_lb)
    if key in fcache:
        return fcache[key]
    md = dict(base_medium)
    md["EX_glc__D_e"] = glucose
    md["EX_o2_e"] = ceiling
    model.medium = md
    atpm.bounds = (atpm_lb, atpm_lb)   # maintenance can't be skipped, so fix it

    model.objective = biomass
    s = model.optimize()
    growth = s.objective_value if s.status == "optimal" else 0.0

    lb = biomass.lower_bound
    biomass.lower_bound = growth - 1e-9 # Claude gave me the wrong bounds at first since I was confused, but after looking a little more into it I arrived at 1e-9 which it agreed with.
    model.objective = "EX_o2_e"              # uptake is negative, so max = least O2 used
    p = model.optimize()
    used = -p.objective_value if p.status == "optimal" else 0.0
    biomass.lower_bound = lb
    model.objective = biomass

    lb = biomass.lower_bound
    biomass.lower_bound = 0.5 * growth
    model.objective = BD
    t = model.optimize()
    bd = t.objective_value if t.status == "optimal" else 0.0
    biomass.lower_bound = lb
    model.objective = biomass

    out = (used, growth, bd)
    fcache[key] = out
    return out


def calibrate(glucose, atpm_lb):
    # U = most O2 it ever draws, c_min = lowest ceiling where the LP is feasible
    md = dict(base_medium)
    md["EX_glc__D_e"] = glucose
    md["EX_o2_e"] = 1000.0
    model.medium = md
    atpm.bounds = (atpm_lb, atpm_lb)   # maintenance can't be skipped, so fix it
    model.objective = biomass
    s = model.optimize()
    mu = s.objective_value if s.status == "optimal" else 0.0
    lb = biomass.lower_bound
    biomass.lower_bound = mu - 1e-9
    model.objective = "EX_o2_e"
    p = model.optimize()
    U = -p.objective_value if p.status == "optimal" else 0.0
    biomass.lower_bound = lb
    model.objective = biomass

    c_min, c = 0.0, 0.05
    while c <= 20.0001:
        used, growth, bd = fba_at(c, glucose, atpm_lb)
        if used > 1e-9 or growth > 1e-9:
            c_min = c
            break
        c = c + 0.05
    if c_min > 0:                      # uptake jumps from 0 to c_min, bisect to find where
        lo, hi = c_min - 0.05, c_min
        for _ in range(45):
            mid = (lo + hi) / 2
            used, growth, bd = fba_at(mid, glucose, atpm_lb)
            if used > 1e-9 or growth > 1e-9:
                hi = mid
            else:
                lo = mid
        c_min = hi
    rule[(round(glucose, 9), atpm_lb)] = (U, c_min)

    worst, c = 0.0, 0.05
    while c <= 20.0001:
        used, growth, bd = fba_at(c, glucose, atpm_lb)
        pred = predict(c, glucose, atpm_lb)
        worst = max(worst, abs(used - pred))
        c = c + 0.25
    return U, c_min, worst


def predict(ceiling, glucose, atpm_lb):
    U, c_min = rule[(round(glucose, 9), atpm_lb)]
    if ceiling < c_min:
        return 0.0
    return ceiling if ceiling < U else U


def ceiling_at(C):
    if C < 0:
        C = 0
    return q_max * C / (Ks_bacteria + C)


def root_draw(C):
    if C < 0:
        C = 0
    return r_root_max * C / (Ks_root + C)


def steady(kla, glucose, atpm_lb):
    def net(C):
        return kla * (Cstar - C) - predict(ceiling_at(C), glucose, atpm_lb) * X \
               - root_draw(C)
    if net(Cstar) > 0:
        return Cstar
    lo, hi = 0.0, Cstar
    for _ in range(25):
        mid = (lo + hi) / 2
        if net(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def retention(glucose, atpm_lb):
    best, safe = 0.0, -1.0
    for kla in KLAS:
        C = steady(kla, glucose, atpm_lb)
        used, growth, bd = fba_at(ceiling_at(C), glucose, atpm_lb)
        if bd > best:
            best = bd
        if C >= root_DO and bd > safe:
            safe = bd
    if best <= 0:
        return 0.0, 0.0, 1.0
    if safe < 0:
        return best, 0.0, 0.0
    return best, safe, safe / best


print("")
print("=" * 62)
print("CONTROL B  ATPM sensitivity at low carbon")
print("=" * 62)
print("  05 STEP 6 found every q_max conflicting below glucose 5. is that")
print("  just the maintenance cost, which the cell cannot pay on little O2?")
print("  ATPM fixed at each level.  q_max 10.02, X 2.2e-4,")
print("  threshold 3 mg/L.")
print("")
print("  glucose   ATPM_lb   c_min    max BD    BD kept   conflict?")
# ATPM levels come from data, not round numbers.
# 03-6 converts Tannler 2008's measured maintenance (0.39 +/- 0.08 mmol
# glucose/gDW/h) through the model's own ATP yield of 24 mol ATP/mol glucose,
# giving 7.44 to 11.28 mmol ATP/gDW/h. the shipped 9.0 sits inside that CI.
# 2.90 is the lower CI scaled by 0.39 for 30 C -> 20 C (Tijhuis 1993,
# Arrhenius Ea ~69 kJ/mol), because a reservoir is far colder than a fermenter.
# 0 is a bound, not a measurement.
ATPM_LEVELS = [11.28, 9.0, 7.44, 2.90, 0.0]
print("  levels: 11.28 and 7.44 = Tannler 95% CI via 03-6; 9.0 = shipped;")
print("          2.90 = lower CI x 0.39 for 30C->20C (Tijhuis 1993); 0 = bound")
print("")
for g in [1.0, 2.0, 3.0]:
    for lb_atpm in ATPM_LEVELS:
        U, c_min, worst = calibrate(g, lb_atpm)
        if worst >= 1e-6:
            print(f"  {g:7.1f}   {lb_atpm:7.1f}   uptake rule failed "
                  f"(gap {worst:.1e}), skipped")
            continue
        best, safe, keep = retention(g, lb_atpm)
        tag = "YES" if keep < 0.95 else "no"
        print(f"  {g:7.1f}   {lb_atpm:7.1f}  {c_min:6.3f}  {best:8.3f}   "
              f"{100*keep:6.1f}%   {tag}")
restore()
print("")
print("  cross-check: at ATPM 9 this should reproduce 05 STEP 6 at q_max")
print("  10.02, which was 63.1% / 53.1% / 54.1% for glucose 1 / 2 / 3")

# control E
print("")
print("=" * 62)
print("CONTROL E  second model")
print("=" * 62)
print("  run separately in 06e_second_model.py, output in")
print("  06e_second_model_output.txt. failed in both other models.")

print("")
print("=" * 62)
print("took", round(time.time() - start), "seconds")
