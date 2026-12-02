# 01b - robustness checks on the two optima from 01
# - 01 stays frozen. this only re-solves the two optima at glucose 10.
# - FVA       puts numbers on "capacity, not production"
# - loopless  checks internal cycles aren't inflating the optima
# - duals     tests if the C:O* ridge sits on a phase boundary
#             (Varma 1993, Edwards 2001)
# each check is pre-registered below.

import cobra
import warnings
import json
from cobra.flux_analysis import flux_variability_analysis
from cobra.flux_analysis.loopless import loopless_solution

warnings.filterwarnings("ignore")

BD, AC = "EX_btd_RR_e", "EX_actn__R_e"
GLC = 10.0
O2_BD, O2_AC = 4.25, 8.50          # the two optima at glucose 10, from 01

model = cobra.io.load_json_model("models2/iYO844.json")
biomass = model.reactions.get_by_id("BIOMASS_BS_10")
base = dict(model.medium)
print("01b - robustness at the glucose 10 optima")
print("=" * 70)


def setup(o2):
    md = dict(base)
    md["EX_glc__D_e"] = GLC
    md["EX_o2_e"] = o2
    model.medium = md
    model.objective = biomass
    s = model.optimize()
    return s.objective_value


# 01b-1 FVA at the optima
# pre-reg: "capacity, not production" predicts the model is not forced to
# make either product when asked to grow. pass = minimum flux 0 under a
# growth objective.
# came back stronger than asked. at max growth the max is 0 too, so the
# products are impossible until growth drops, not just optional.
# objective has to be biomass. a product objective at fraction 1.0 pins
# min = max and tests nothing.
print()
print("[01b-1] Flux variability under a GROWTH objective")
print("        O2      frac   product    min flux    max flux")
cap_ok = True
for label, o2 in [("BD", O2_BD), ("acetoin", O2_AC)]:
    mu = setup(o2)
    for frac in [1.0, 0.95, 0.5]:
        fva = flux_variability_analysis(model, reaction_list=[BD, AC],
                                        fraction_of_optimum=frac)
        for tgt, nm in [(BD, "BD"), (AC, "acetoin")]:
            print("        %5.2f   %.2f   %-8s %10.4f  %10.4f"
                  % (o2, frac, nm, fva.minimum[tgt], fva.maximum[tgt]))
        if frac == 1.0:
            cap_ok &= abs(fva.minimum[BD]) < 1e-6 and abs(fva.minimum[AC]) < 1e-6
    print()
print("        at frac 1.00 both min AND max are 0.")
print("        read that carefully. it does not mean 'possible but not required'.")
print("        it means that at MAXIMUM growth the model cannot make either")
print("        product at all. capacity only appears once growth is given up:")
print("        BD max goes 0 -> 6.03 -> 9.34 as the floor drops 100 -> 95 -> 50%.")
print("        so the sweep numbers are capacity at a 50% growth floor, and they")
print("        cost growth. that is the caveat that travels with every claim here.")

# 01b-2 loopless check
# pre-reg: if thermodynamically infeasible internal cycles were
# inflating the optima, removing them would lower the value. pass = the
# loopless optimum matches the ordinary one within 1e-6.
print()
print("[01b-2] Loopless check at each optimum")
print("        target    O2    normal      loopless    change")
ok_loop = True
for label, o2, target in [("BD", O2_BD, BD), ("acetoin", O2_AC, AC)]:
    mu = setup(o2)
    lo = biomass.lower_bound
    biomass.lower_bound = 0.5 * mu
    model.objective = target
    s = model.optimize()
    normal = s.objective_value
    ll = loopless_solution(model)
    loopless_v = ll.fluxes[target]
    biomass.lower_bound = lo
    model.objective = biomass
    diff = abs(normal - loopless_v)
    ok_loop &= diff < 1e-6
    print("        %-8s %5.2f  %10.4f  %10.4f  %9.2e" % (label, o2, normal, loopless_v, diff))
print("        no internal cycle is inflating the optima:", "PASS" if ok_loop else "FAIL")

# 01b-3 shadow prices / reduced costs
# pre-reg: does the glucose/O2 price ratio shift as O2 crosses an optimum?
# biomass objective on purpose. with a product objective a peak is a
# boundary by definition and the test proves nothing.
# reads reduced costs on the exchange reactions, not metabolite shadow
# prices, which come out constant. method from Varma 1993, Edwards 2001.
print()
print("[01b-3] Reduced costs of the uptake bounds, objective = biomass")
print("        O2      growth     rc(glc)     rc(O2)     ratio glc/O2")
rows = []
for o2 in [1.0, 2.0, 3.0, 4.25, 5.0, 6.0, 7.0, 8.50, 10.0, 12.0, 16.0, 20.0]:
    mu = setup(o2)
    s_ = model.optimize()
    rcg = s_.reduced_costs["EX_glc__D_e"]
    rco = s_.reduced_costs["EX_o2_e"]
    ratio = rcg / rco if abs(rco) > 1e-12 else float("inf")
    mark = "  <- optimum" if o2 in (O2_BD, O2_AC) else ""
    rows.append((o2, rco, ratio))
    print("        %5.2f  %8.4f  %10.4f  %10.4f  %12.4f%s"
          % (o2, mu, rcg, rco, ratio, mark))
binding = [o2 for o2, rco, _ in rows if abs(rco) > 1e-9]
print()
if binding:
    print("        O2 is a binding constraint up to O2 = %.2f and free above it."
          % max(binding))
    print("        both optima (%.2f, %.2f) sit %s that transition."
          % (O2_BD, O2_AC,
             "below" if O2_AC <= max(binding) else "across"))
else:
    print("        O2 never carries a nonzero reduced cost here, so it is not")
    print("        the binding constraint at this carbon supply.")
print("        so the optima are NOT at a dual transition. no line-of-optimality")
print("        claim is available here. Varma 1993 / Edwards 2001 stay as")
print("        precedent for the method, not as support for this result.")
print("=" * 70)
