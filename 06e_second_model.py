# 06-E  second model control
#
# the whole project runs on one model, iYO844. if the 2x separation is a quirk
# of that one reconstruction, nothing else in the project would catch it.
# this runs 01's sweep, unchanged, on two other B. subtilis models.
#
# models from the GEMcompare collection (Granados, MIT licence)
#   https://github.com/felipeg210303/GEMcompare
#   iBsu1147  Hao et al. 2013, Mol BioSyst 9:2034
#   iBB1018   Blazquez 2023
#
# pre-reg, set before running: if the separation in either model lands inside
# 1.80 to 2.20, the same band used in 06-C, the result carries over. anything
# else is a fail and gets reported as one.
import cobra, warnings, numpy as np, json
warnings.filterwarnings("ignore")

SPECS = [("iBsu1147", "iBsu1147.xml",  "bio00006",         "EX_23btdl_e", "EX_actn__R_e"),
         ("iBB1018",  "iBB1018.xml",   "BiomassRepsolRed", "EX_btd_RR_e", "EX_actn__R_e")]

glcs = np.arange(3.0, 20.1, 1.0)
o2s  = np.arange(0.5, 20.01, 0.25)
EDGE_HI = 0.75 * o2s[-1]
EDGE_LO = o2s[0]
out = {}

def sweep(m, bio, base, BD, AC, grid):
    res = {"bd": [], "actn": []}
    for g in glcs:
        rb, ra = [], []
        for o in grid:
            md = dict(base); md["EX_glc__D_e"] = float(g); md["EX_o2_e"] = float(o)
            m.medium = md
            lo = bio.lower_bound
            m.objective = bio
            s = m.optimize(); mu = s.objective_value if s.status == "optimal" else 0.0
            vals = []
            for tgt in (BD, AC):
                bio.lower_bound = 0.5 * mu
                m.objective = tgt
                t = m.optimize()
                vals.append(t.objective_value if t.status == "optimal" else np.nan)
                bio.lower_bound = lo
            rb.append(vals[0]); ra.append(vals[1])
            m.objective = bio
        res["bd"].append(rb); res["actn"].append(ra)
    return res

for name, fn, biod, BD, AC in SPECS:
    m = cobra.io.read_sbml_model(fn)
    bio = m.reactions.get_by_id(biod)
    base = dict(m.medium)
    res = sweep(m, bio, base, BD, AC, o2s)

    rb, ra, note = [], [], {"bd_hi": 0, "bd_lo": 0, "bd_zero": 0,
                            "ac_hi": 0, "ac_lo": 0, "ac_zero": 0}
    for i, g in enumerate(glcs):
        for arr, keep, tag in ((res["bd"][i], rb, "bd"), (res["actn"][i], ra, "ac")):
            a = np.array(arr, float)
            if np.nanmax(a) <= 1e-9:
                note[tag + "_zero"] += 1; continue
            o = o2s[int(np.nanargmax(a))]
            # 01 only filtered the top of the grid. a peak stuck on the bottom
            # means the real optimum is below the grid and the number is junk,
            # so it gets dropped too.
            if o >= EDGE_HI: note[tag + "_hi"] += 1
            elif o <= EDGE_LO: note[tag + "_lo"] += 1
            else: keep.append(g / o)
    rb, ra = np.array(rb), np.array(ra)

    print("=" * 64)
    print(f"{name}   {len(m.reactions)} reactions, {len(m.genes)} genes")
    print(f"  rows dropped: {note}")
    for tag, arr in (("2,3-BD ", rb), ("acetoin", ra)):
        if len(arr):
            sd = arr.std(ddof=1) if len(arr) > 1 else 0.0
            print(f"  {tag} C:O* = {arr.mean():.3f} +/- {sd:.3f}  n={len(arr)}/18")
        else:
            print(f"  {tag} C:O* = no usable value")
    if len(rb) and len(ra):
        sep = rb.mean() / ra.mean()
        verdict = "PASS" if 1.80 <= sep <= 2.20 else "FAIL"
        print(f"  separation = {sep:.3f}x   {verdict} against the 1.80-2.20 rule")
    else:
        print("  separation = cannot be computed.  FAIL by default, the control "
              "cannot be run in this model")
    out[name] = {"bd": rb.tolist(), "ac": ra.tolist(), "note": note}

# why each one came out the way it did
print()
print("=" * 64)
print("DIAGNOSIS")

m = cobra.io.read_sbml_model("iBsu1147.xml")
bio = m.reactions.get_by_id("bio00006"); base = dict(m.medium)
fine = np.concatenate([np.arange(0.02, 0.5, 0.02), np.arange(0.5, 20.01, 0.25)])
print(f"\niBsu1147, pushing the oxygen grid down to {fine[0]} to look for the peak")
for g in (5.0, 10.0, 15.0):
    best = (-1.0, None)
    for o in fine:
        md = dict(base); md["EX_glc__D_e"] = g; md["EX_o2_e"] = float(o); m.medium = md
        lo = bio.lower_bound; m.objective = bio
        s = m.optimize(); mu = s.objective_value if s.status == "optimal" else 0.0
        bio.lower_bound = 0.5 * mu
        m.objective = m.reactions.get_by_id("EX_23btdl_e")
        t = m.optimize(); v = t.objective_value if t.status == "optimal" else 0.0
        bio.lower_bound = lo; m.objective = bio
        if v > best[0]: best = (v, o)
    flag = "  STILL ON THE FLOOR" if best[1] <= fine[0] + 1e-9 else ""
    print(f"  glc {g:4.1f}: best BD {best[0]:6.3f} at O2 {best[1]:.2f}{flag}")
print("  at glucose 10 and 15 butanediol keeps climbing as oxygen falls, so")
print("  there is no optimum to compare. only low glucose shows a real peak.")

m2 = cobra.io.read_sbml_model("iBB1018.xml")
print("\niBB1018, why no acetoin comes out")
for rid in ("ACLS", "ACLDC", "ACTNabc", "EX_actn__R_e"):
    try:
        r = m2.reactions.get_by_id(rid)
        print(f"  {rid:14s} {r.reaction}   bounds {r.bounds}")
    except KeyError:
        print(f"  {rid:14s} absent")
print("  the pathway to acetoin is there and it can be made inside the cell.")
print("  the only reaction crossing the membrane, ACTNabc, runs inwards only,")
print("  so acetoin can never get out. that is a gap in the reconstruction,")
print("  not biology.")

json.dump(out, open("control_e.json", "w"))
print()
print("iYO844 for comparison: BD 2.298, acetoin 1.157, separation 1.986x")
