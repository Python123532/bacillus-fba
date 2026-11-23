# 01_sweep_fine.py  -- C:O sweep on iYO844 (corrected version from HANDOFF_02)
# Needs: models2/iYO844.json (BiGG copy, NOT the BioModels copy)
#   mkdir -p models2 && curl -L -o models2/iYO844.json https://bigg.ucsd.edu/static/models/iYO844.json
# Output: fine.json + printed ratios. Expected:
#   2,3-BD C:O* = 2.298 +/- 0.093 n=18 | acetoin 1.157 +/- 0.079 n=14 | separation 1.986x
import cobra, warnings, numpy as np, json
warnings.filterwarnings("ignore")
BD, AC = "EX_btd_RR_e", "EX_actn__R_e"

m = cobra.io.load_json_model("models2/iYO844.json")       # load ONCE
bio = [r for r in m.reactions if r.objective_coefficient != 0][0]
base = dict(m.medium)

glcs = np.arange(3.0, 20.1, 1.0)        # 18 levels
o2s  = np.arange(0.5, 20.01, 0.25)      # 79 levels
res = {"glc": glcs.tolist(), "o2": o2s.tolist(), "bd": [], "actn": [], "mu": []}

for g in glcs:
    rb, ra, rm = [], [], []
    for o in o2s:
        md = dict(base); md["EX_glc__D_e"] = float(g); md["EX_o2_e"] = float(o)
        m.medium = md
        lo = bio.lower_bound
        m.objective = bio
        s = m.optimize(); mu = s.objective_value if s.status == "optimal" else 0.0
        rm.append(mu); vals = []
        for tgt in (BD, AC):
            bio.lower_bound = 0.5 * mu          # growth held >= 50% of max
            m.objective = tgt
            t = m.optimize()
            vals.append(t.objective_value if t.status == "optimal" else np.nan)
            bio.lower_bound = lo
        rb.append(vals[0]); ra.append(vals[1])
        m.objective = bio
    res["bd"].append(rb); res["actn"].append(ra); res["mu"].append(rm)

json.dump(res, open("fine.json", "w"))

# Edge rule: optimum within 25% of the O2 grid ceiling is a grid artefact -> censored.
EDGE = 0.75 * o2s[-1]
rb, ra = [], []
for i, g in enumerate(glcs):
    b = np.array(res["bd"][i], float); a = np.array(res["actn"][i], float)
    ob = o2s[int(np.nanargmax(b))]; oa = o2s[int(np.nanargmax(a))]
    if ob < EDGE: rb.append(g / ob)
    if oa < EDGE: ra.append(g / oa)
rb, ra = np.array(rb), np.array(ra)
print(f"2,3-BD  C:O* = {rb.mean():.3f} +/- {rb.std(ddof=1):.3f}  n={len(rb)}")
print(f"acetoin C:O* = {ra.mean():.3f} +/- {ra.std(ddof=1):.3f}  n={len(ra)}")
print(f"separation   = {rb.mean()/ra.mean():.3f}x   (analytical prediction 2.000)")
# No inferential stats here: deterministic LP outputs have no sampling distribution.