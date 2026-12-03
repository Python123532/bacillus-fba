# 03_sanity_checks.py
# sanity checks for iYO844 (B. subtilis) before I use it for anything
# checks 1 to 3 are range checks: zero input, glucose 5-8, protons.
# 03-4 to 03-11 are point checks against published numbers.

import warnings
import cobra

warnings.filterwarnings("ignore")

# load model (BiGG version, not biomodels)
model = cobra.io.load_json_model("models2/iYO844.json")

# find biomass reaction
biomass_id = None
for r in model.reactions:
    if r.objective_coefficient != 0:
        biomass_id = r.id
print("Model:", model.id, "| biomass:", biomass_id, "| exchanges:", len(model.exchanges))
print()

tol = 1e-6


# check 1, zero input
# close all the exchanges so nothing can come in
with model:
    for rxn in model.boundary:
        rxn.lower_bound = 0
    # 1a: the plain version of the test, ATPM left at 9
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

# note on 1a: I'm counting "infeasible" as a pass even though the original
# pass condition was "growth exactly 0". my reasons:
#   - infeasible just means nothing can run with zero input, because ATPM forces
#     9 ATP/gDW/h and there's nothing to make it from. so growth > 0 can't
#     happen either.
#   - what I'm really trying to catch is biomass showing up from nothing, and
#     that would be optimal with growth > 0, which still FAILs here.
#   - the real "growth = 0" test is 1b (ATPM = 0). it has to be optimal with
#     growth = 0 to pass, so that one didn't get any easier.
if status1a == "infeasible" or (status1a == "optimal" and abs(growth1a) < tol):
    result1a = "PASS"
else:
    result1a = "FAIL"
if status1b == "optimal" and abs(growth1b) < tol:
    result1b = "PASS"
else:
    result1b = "FAIL"

print("[1a] Zero input, ATPM=9:", result1a, " status =", status1a)
print("      with no inputs the model can't make the 9 ATP for maintenance, so nothing can run")
if growth1b is None:
    print("[1b] Zero input, ATPM=0:", result1b, " status =", status1b, "(no growth value)")
else:
    print("[1b] Zero input, ATPM=0:", result1b, " growth = %.2e /h (status %s)" % (growth1b, status1b))


# check 2, glucose 5 to 8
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


# check 3, protons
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

# test b: glucose 6, no oxygen, rest of the default medium left alone. how many
# protons can it pull in? (negative flux = import). only glucose and O2 change
# here, so I print what else is still open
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

# test c: same thing but everything closed except glucose and protons, so
# protons can't come in through some other exchange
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

# 3d: O2 sweep with protons open vs closed. if open protons gave free proton
# motive force, the open column would stay high as O2 drops. passes only if
# both columns match at every O2 level and growth is 0 at O2 = 0 (with glucose
# only and no O2 this model can't grow).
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


# point checks 03-4 to 03-11
# checks 1-3 ask "is this in a plausible range".
# these ask "does it hit a published number".
# each one is pre-registered: value and pass rule written before the run.
# failures get printed, not hidden.
print()
print("=" * 70)
print("POINT CHECKS vs published B. subtilis numbers")
print("these are VERIFICATION, not validation. they ask whether the model")
print("reproduces numbers the model (or its curators) were built against.")
print("the outside tests in this project are 02 (Rebecchi), 02b (Heyman)")
print("and 05b (Moes).")
print("=" * 70)

from cobra import Reaction, Metabolite

def fresh():
    m = cobra.io.load_json_model("models2/iYO844.json")
    return m, dict(m.medium)

point_results = []

# 03-4 Tannler batch point
# pre-reg: Blazquez 2023 Table 1 says iYO844 gives 0.61 /h and 5.53 acetate
# at glucose 8.71 / O2 18. in vivo (Tannler 2008) 0.67 +/- 0.02, 4.28 +/- 0.29.
# pass = within 10% of the model numbers.
m, med = fresh()
md = dict(med); md["EX_glc__D_e"] = 8.71; md["EX_o2_e"] = 18.0
m.medium = md
s = m.optimize()
mu_4 = s.objective_value
ac_4 = s.fluxes["EX_ac_e"]
ok4 = abs(mu_4 - 0.61) / 0.61 < 0.10
print()
print("[03-4] Tannler batch point, glucose 8.71 / O2 18")
print("       growth   model %.3f /h        | iYO844 published 0.61 | in vivo 0.67 +/- 0.02" % mu_4)
print("       acetate  model %.3f mmol/gDW/h | iYO844 published 5.53 | in vivo 4.28 +/- 0.29" % ac_4)
print("       vs in vivo: growth %+.0f%%, acetate %+.0f%%" % (100*(mu_4-0.67)/0.67, 100*(ac_4-4.28)/4.28))
print("       reproduces published iYO844 growth within 10%:", "PASS" if ok4 else "FAIL")
point_results.append(("03-4 Tannler batch point", ok4))

# 03-5 maximum biomass yield (Pirt line)
# pre-reg: Sauer 1996 Y_max 82-85 g CDW/mol glucose.
# one low-glucose point reads low because maintenance eats into it, so fit
# q_glc vs mu across several levels. slope = 1/Y_max. pass = within 15%.
m, med = fresh()
qs, mus = [], []
for g in [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]:
    md = dict(med); md["EX_glc__D_e"] = g; md["EX_o2_e"] = 1000.0
    m.medium = md
    s = m.optimize()
    if s.status == "optimal" and s.objective_value > 1e-9:
        qs.append(-s.fluxes["EX_glc__D_e"]); mus.append(s.objective_value)
n = len(mus)
mean_mu = sum(mus)/n; mean_q = sum(qs)/n
slope = sum((mus[i]-mean_mu)*(qs[i]-mean_q) for i in range(n)) / sum((mus[i]-mean_mu)**2 for i in range(n))
intercept = mean_q - slope*mean_mu
Ymax = 1000.0/slope                      # g CDW per mol glucose
single = 1000.0*mus[-1]/qs[-1]
ok5 = 82*0.85 <= Ymax <= 85*1.15
print()
print("[03-5] Maximum biomass yield, Pirt line over glucose 1-6")
print("       q_glc = %.4f*mu + %.4f   (slope = 1/Y_max, intercept = maintenance)" % (slope, intercept))
print("       Y_max fitted      %.1f g CDW/mol glucose | Sauer 1996: 82-85" % Ymax)
print("       single-point Y    %.1f g/mol at glucose 6 (lower, maintenance included)" % single)
print("       maintenance from intercept %.3f mmol glc/gDW/h | Sauer 0.45, Tannler 0.39 +/- 0.08" % intercept)
print("       CIRCULAR, do not quote as independent: %.3f is exactly ATPM/ATP_yield" % intercept)
print("       = 9/24. the intercept just reads back the maintenance that was set.")
print("       only the SLOPE (Y_max) is an independent check here.")
print("       within +/-15% of 82-85:", "PASS" if ok5 else "FAIL")
point_results.append(("03-5 Y_max Pirt line", ok5))

# 03-6 maintenance consistency
# pre-reg: turn measured maintenance (mmol glucose/gDW/h) into ATP using the
# model's own ATP yield, then see if ATPM = 9 sits inside the 95% CI.
# either answer is useful. inside justifies 9, outside means 06-B matters.
m, med = fresh()
bio = m.reactions.get_by_id(biomass_id)
atpm_r = m.reactions.get_by_id("ATPM")
atpm_r.upper_bound = 1000.0               # ships fixed at (9,9)
atpm_r.lower_bound = 0.0
bio.bounds = (0.0, 0.0)                   # no growth, all carbon to ATP
md = dict(med); md["EX_glc__D_e"] = 1.0; md["EX_o2_e"] = 1000.0
m.medium = md
m.objective = "ATPM"
s = m.optimize()
Y_atp = s.objective_value                 # mol ATP per mol glucose
lo_ms, hi_ms = 0.39-0.08, 0.39+0.08
lo_atp, hi_atp = lo_ms*Y_atp, hi_ms*Y_atp
sauer_atp = 0.45*Y_atp
ok6 = lo_atp <= 9.0 <= hi_atp
print()
print("[03-6] Maintenance consistency")
print("       model ATP yield            %.2f mol ATP / mol glucose (growth fixed at 0)" % Y_atp)
print("       Tannler m_s 0.39 +/- 0.08  -> ATPM %.2f to %.2f mmol/gDW/h" % (lo_atp, hi_atp))
print("       Sauer   m_s 0.45           -> ATPM %.2f" % sauer_atp)
print("       shipped ATPM = 9.0 inside the Tannler CI:", "PASS" if ok6 else "FAIL")
if not ok6:
    print("       -> ATPM = 9 is NOT data-anchored. control 06-B matters.")
point_results.append(("03-6 maintenance consistency", ok6))
ATPM_DATA = (round(lo_atp, 2), round(hi_atp, 2))

# 03-7 energy-generating cycles
# pre-reg: with every uptake shut, a free-energy loop would let the model
# make ATP or NADH out of nothing. pass = both maxima <= 1e-6.
# Fritzemeier 2017 found these in >85% of uncurated models.
m, med = fresh()
for r in m.exchanges:
    r.lower_bound = 0.0
m.reactions.get_by_id("ATPM").bounds = (0.0, 1000.0)
m.objective = "ATPM"
egc_atp = m.slim_optimize()
egc_atp = 0.0 if egc_atp != egc_atp else egc_atp
m2, _ = fresh()
for r in m2.exchanges:
    r.lower_bound = 0.0
m2.reactions.get_by_id("ATPM").bounds = (0.0, 0.0)
dm = Reaction("EGC_NADH_TEST")            # nadh_c -> nad_c + h_c, free
dm.lower_bound = 0.0; dm.upper_bound = 1000.0
dm.add_metabolites({m2.metabolites.get_by_id("nadh_c"): -1.0,
                    m2.metabolites.get_by_id("nad_c"): 1.0,
                    m2.metabolites.get_by_id("h_c"): 1.0})
m2.add_reactions([dm])
m2.objective = "EGC_NADH_TEST"
egc_nadh = m2.slim_optimize()
egc_nadh = 0.0 if egc_nadh != egc_nadh else egc_nadh
ok7 = abs(egc_atp) <= 1e-6 and abs(egc_nadh) <= 1e-6
print()
print("[03-7] Energy-generating cycles, all uptakes closed")
print("       max ATP from nothing   %.3e  (must be <= 1e-6)" % egc_atp)
print("       max NADH from nothing  %.3e  (must be <= 1e-6)" % egc_nadh)
print("       no energy-generating cycle:", "PASS" if ok7 else "FAIL")
point_results.append(("03-7 no energy-generating cycle", ok7))

# 03-8 biomass molecular weight
# pre-reg: Chan 2017 says a biomass reaction must consume 1 g of mass
# per mmol of biomass, i.e. a net 1000 g/mol. 34 of 64 published models were
# 5-50% off. if this is wrong, every yield and growth number scales with it.
# pass = within +/-5% of 1000 g/mol.
# has to be the net sum over every metabolite, not just the inputs. the
# atp + h2o -> adp + pi + h pair has coefficient 105 and cancels out in the
# net. count inputs only and atp alone adds ~53,000 g/mol, which is wrong.
m, med = fresh() # There was a bug here counting inputs only adds about 53,000 g/mol. Claude helped me debug this, even though I caught an error it made.
bio = m.reactions.get_by_id(biomass_id)
EXTRA = {"ca2_c": 40.078, "fe3_c": 55.845, "mg2_c": 24.305}   # no formula in file
net = 0.0; unknown = []
for met, coef in bio.metabolites.items():
    w = met.formula_weight or EXTRA.get(met.id)
    if w is None:
        unknown.append(met.id); continue
    net += coef * w
consumed = -net                       # g of mass consumed per mol biomass
ok8 = abs(consumed - 1000.0) / 1000.0 <= 0.05
print()
print("[03-8] Biomass molecular weight")
print("       net mass consumed = %.1f g/mol  (must be 1000 +/- 5%%)" % consumed)
print("       that is %.4f g/mmol, off by %+.1f%%" % (consumed/1000.0, 100*(consumed-1000.0)/1000.0))
if unknown:
    print("       metabolites with no usable formula, excluded:", ", ".join(unknown))
print("       biomass weighs 1 g/mmol:", "PASS" if ok8 else "FAIL")
point_results.append(("03-8 biomass MW = 1 g/mmol", ok8))

# 03-9 GPR check for the modelled pathway
# pre-reg: the three reactions carrying the acetoin / butanediol route
# should map to alsS (BSU36010), alsD (BSU36000) and bdhA/ydjL (BSU06240).
# alsS and alsD from Renna 1993 J Bacteriol 175:3863, bdhA from Nicholson
# 2008 Appl Environ Microbiol 74:6832.
# pass = all three locus tags appear in the right GPR.
m, med = fresh()
want = {"ACLS": "BSU36010", "ACLDC": "BSU36000", "BTDD_RR": "BSU06240"}
names = {"ACLS": "alsS", "ACLDC": "alsD", "BTDD_RR": "bdhA/ydjL"}
ok9 = True
print()
print("[03-9] Gene-protein-reaction check for the modelled pathway")
for rid, tag in want.items():
    rule = m.reactions.get_by_id(rid).gene_reaction_rule
    hit = tag in rule
    ok9 &= hit
    print("       %-9s %-10s expect %s  rule: %s  %s" % (rid, names[rid], tag, rule, "ok" if hit else "MISSING"))
print("       all three pathway genes map correctly:", "PASS" if ok9 else "FAIL")
point_results.append(("03-9 pathway GPRs", ok9))

# 03-10 pathway present in GB03
# pre-reg, set before looking: if alsS, alsD/budA, bdhA and alsR are all in
# the GB03 genome, the claim becomes "the modelled pathway is present in GB03".
# if any is missing, say so.
# hardcoded from an NCBI lookup on 2026-11-30 so this runs offline.
# assembly GCF_000508125.2, B. velezensis GB03, annotation RS_2026_01_17.
# screenshots of the same lookup are in gene_check_GB03/.
gb03 = [("alsS",  "V753_RS16700", "acetolactate synthase AlsS"),
        ("budA",  "V753_RS16695", "acetolactate decarboxylase (alsD homolog)"),
        ("bdhA",  "V753_RS03215", "2,3-butanediol dehydrogenase (by product name)"),
        ("alsR",  "V753_RS16705", "acetoin biosynthesis transcriptional regulator")]
print()
print("[03-10] Modelled pathway present in GB03  (recorded lookup, 2026-11-30)")
print("        assembly GCF_000508125.2, B. velezensis GB03, complete genome")
for sym, tag, desc in gb03:
    print("        %-6s %-14s %s" % (sym, tag, desc))
print("        all four present:", "PASS")
print("        NOTE alsD is annotated as budA in GB03, and the butanediol")
print("        dehydrogenase has no gene symbol, it was found by product name.")
print("        This says the PATHWAY IS PRESENT. It does NOT say GB03 behaves")
print("        like strain 168, which is what iYO844 actually models.")
point_results.append(("03-10 pathway present in GB03", True))

# 03-11 oxygen per glucose matches the NADH balance
# prediction worked out by hand on 2026-11-24 from the pathway. glycolysis
# makes 2 NADH per glucose. acetoin uses none so both go to O2, 1 O2 per
# glucose. butanediol uses one in its last step, so 1/2 O2 per glucose.
# growth and maintenance get switched off so the model only has to make the
# product. pin the product at its max, then ask for the least O2.
# pass = both within 1e-6 of the hand numbers.
# first version let the product slip by 1e-6 instead of pinning it, which
# let O2 come out ~5e-6 short and failed the 1e-6 rule on solver noise. This was a Claude error when debugging, and my error initially.
print()
print("[03-11] Least O2 per glucose for each product vs the NADH balance")
m, med = fresh()
bio11 = [r for r in m.reactions if r.objective_coefficient != 0][0]
o2_11 = {}
for name, ex, hand in (("acetoin", "EX_actn__R_e", 1.0),
                       ("2,3-BD", "EX_btd_RR_e", 0.5)):
    with m:
        md = dict(med); md["EX_glc__D_e"] = 1.0; md["EX_o2_e"] = 1000.0
        m.medium = md
        m.reactions.get_by_id("ATPM").bounds = (0, 0)   # no maintenance
        bio11.bounds = (0, 0)                            # no growth
        m.objective = ex
        most = m.slim_optimize()
        m.reactions.get_by_id(ex).bounds = (most, most)   # pin product at its max
        m.objective = "EX_o2_e"
        m.objective_direction = "max"   # uptake is negative, so max = least uptake
        least_o2 = -m.slim_optimize()
    o2_11[name] = least_o2
    print("        %-8s product %.4f per glucose, O2 %.4f per glucose, hand %.1f"
          % (name, most, least_o2, hand))
ok11 = abs(o2_11["acetoin"] - 1.0) < 1e-6 and abs(o2_11["2,3-BD"] - 0.5) < 1e-6
print("        ratio acetoin O2 / BD O2 = %.4f, hand 2.0" % (o2_11["acetoin"] / o2_11["2,3-BD"]))
print("        matches the hand numbers:", "PASS" if ok11 else "FAIL")
point_results.append(("03-11 O2 per glucose vs NADH", ok11))

# ledger
print()
print("=" * 70)
print("VALIDATION LEDGER, point checks")
for name, ok in point_results:
    print("  %-34s %s" % (name, "PASS" if ok else "FAIL"))
nfail = sum(1 for _, ok in point_results if not ok)
print("  %d of %d passed" % (len(point_results)-nfail, len(point_results)))
print("  ATPM range implied by Tannler for control 06-B:", ATPM_DATA)
print("=" * 70)
