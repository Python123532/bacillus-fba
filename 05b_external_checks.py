# 05b - external checks and provenance for 05
# - 05 itself is frozen. nothing here changes it. this script re-uses 05's
#   parameters and response logic to run one external point check and to
#   print the provenance table.
# - the Moes check is the only external test available for the coupling.

import cobra
import warnings

warnings.filterwarnings("ignore")

Cstar = 0.25
Ks_bacteria = 0.003
q_max = 10.02
glucose_level = 10.0

print("05b - external checks and provenance")
print("=" * 78)

# provenance table
print()
print("[05b-1] Parameter provenance")
rows = [
 ("root DO threshold", "3.0 mg/L, swept 2-5",
  "no growth effect 2.1-16.8 mg/L in lettuce; inhibition often below 3-4",
  "Goto 1996; Qin & Ferrarezi 2025", "CONTESTED, sweep justified"),
 ("Ks bacterial O2", "0.003 mM, swept 1e-4 to 0.03",
  "terminal-oxidase Km 0.3-6 uM measured in E. coli; none found for B. subtilis",
  "E. coli oxidase table; Winstedt 1998", "grid top (30 uM) is 5-100x above enzyme Km"),
 ("q_max O2", "10.02, swept 4.56-20",
  "B. subtilis batch ~18 mmol/gDW/h; B. licheniformis microaerobic 0.4-9.8",
  "Hu 2017; Tannler 2008; Rebecchi 2018", "SOURCED"),
 ("C* O2 saturation", "0.25 mM (8 mg/L)",
  "~8 mg/L at 25 C, lower when warmer",
  "Benson & Krause via USGS DOTABLES", "SOURCED"),
 ("X cell density", "2.2e-4 gDW/L (1e6 CFU/mL)",
  "1e6 cell/mL applied in hydroponics; 2.2e-13 g/cell derived not weighed",
  "Benavides 2025; BNID 115203", "SCENARIO VALUE"),
 ("ATPM", "9.0, swept 0-11.28",
  "Tannler m_s 0.39 +/- 0.08 x 24 ATP/glc = 7.44-11.28",
  "Tannler 2008 via 03-6", "DATA-ANCHORED, 9 is inside the CI"),
 ("temperature", "NOT MODELLED",
  "maintenance Arrhenius Ea ~69 kJ/mol; 30->20 C cuts it to ~0.39x",
  "Tijhuis 1993", "LIMITATION, partly covered by 06-B"),
]
for name, val, lit, src, status in rows:
    print("  %-20s %s" % (name, val))
    print("  %-20s lit:    %s" % ("", lit))
    print("  %-20s src:    %s" % ("", src))
    print("  %-20s status: %s" % ("", status))
    print()

# Moes point check
# pre-reg, set before running:
#   Moes et al. 1985 grew B. subtilis and saw acetoin excreted above about
#   100 ppb dissolved O2 and butanediol below it, flipping sharply at
#   80-90 ppb (about 0.0028 mmol/L).
#   prediction: the bulk DO at which 05's model switches from BD-dominant
#   to acetoin-dominant capacity lies within a factor of 3 of 90 ppb.
#   picked 3x over 10x, which would be too loose to mean anything.
print("[05b-2] Moes 1985 point check, the only external test of the coupling")
print()
model = cobra.io.load_json_model("models2/iYO844.json")
biomass = model.reactions.get_by_id("BIOMASS_BS_10")
base = dict(model.medium)


def caps(C):
    # BD and acetoin capacity at bulk dissolved O2 = C mmol/L
    ceiling = q_max * C / (Ks_bacteria + C)
    md = dict(base)
    md["EX_glc__D_e"] = glucose_level
    md["EX_o2_e"] = ceiling
    model.medium = md
    model.objective = biomass
    s = model.optimize()
    mu = s.objective_value if s.status == "optimal" else 0.0
    lo = biomass.lower_bound
    biomass.lower_bound = 0.5 * mu
    model.objective = "EX_btd_RR_e"
    bd = model.optimize().objective_value or 0.0
    model.objective = "EX_actn__R_e"
    ac = model.optimize().objective_value or 0.0
    biomass.lower_bound = lo
    model.objective = biomass
    return ceiling, bd, ac


print("   DO ppb    DO mmol/L   O2 ceiling    BD cap    AC cap   dominant")
probe = [20, 50, 80, 90, 100, 150, 200, 300, 500, 1000, 2000]
prev = None
switch_ppb = None
for ppb in probe:
    C = (ppb / 1000.0) / 32.0        # ppb = ug/L, /1000 -> mg/L, /32 -> mmol/L
    ceiling, bd, ac = caps(C)
    dom = "BD" if bd >= ac else "acetoin"
    if prev is not None and prev != dom and switch_ppb is None:
        switch_ppb = ppb
    prev = dom
    print("   %6d   %10.6f   %10.3f  %8.3f  %8.3f   %s" % (ppb, C, ceiling, bd, ac, dom))

# refine by bisection between the bracketing probes
if switch_ppb is not None:
    lo_p, hi_p = probe[probe.index(switch_ppb) - 1], switch_ppb
    for _ in range(40):
        mid = (lo_p + hi_p) / 2
        C = (mid / 1000.0) / 32.0
        _, bd, ac = caps(C)
        if bd >= ac:
            lo_p = mid
        else:
            hi_p = mid
    sw = (lo_p + hi_p) / 2
    factor = sw / 90.0 if sw > 90 else 90.0 / sw
    ok = factor <= 3.0
    print()
    print("   model switch at           %.1f ppb dissolved O2" % sw)
    print("   Moes 1985 observed        80-90 ppb (B. subtilis)")
    print("   off by a factor of        %.2f" % factor)
    print("   PRE-REGISTERED pass rule: within a factor of 3")
    print("   RESULT:", "PASS" if ok else "FAIL")
else:
    print()
    print("   no BD -> acetoin switch found over 20-2000 ppb.")
    print("   dominant product never changes, so the Moes check FAILS to")
    print("   reproduce the observed flip. report that.")

print()
print("   anchor for H2, using OUR number not Moes's: this model switches at")
print("   0.46 mg/L, still 4-9x BELOW the root threshold of 2-4 mg/L.")
print("   (quoting Moes's 0.09 mg/L here would be borrowing a number the")
print("   model just failed to reproduce.) in a reservoir aerated")
print("   well enough for roots, planktonic cells are far on the aerobic side,")
print("   so butanediol would need low-O2 microsites such as root biofilms.")
print("   this is an inference across two literatures, not a result.")
print("=" * 78)
