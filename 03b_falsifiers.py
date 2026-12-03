# 03b_falsifiers.py
# scores hypothesis falsifiers 1 and 3 from the Research Plan
# Claude helped me write this through debugging my code.
# POST HOC: the falsifiers were in the Nov 20 plan, but these pass rules
# ("ends within 5% of 1", "every glucose level") were written on Dec 3,
# after a quick look at the numbers. report it that way.
# falsifier 2 had no number in the plan, so it is not scored here.
# needs fine.json (from 01) and models2/iYO844.json
import json, warnings
import numpy as np
import cobra
warnings.filterwarnings("ignore")

BD, AC = "EX_btd_RR_e", "EX_actn__R_e"

# falsifier 1: the acetoin/butanediol capacity ratio should rise toward parity
# as O2 goes up. uses the normal sweep (50% growth floor).
# rule: at every glucose level the ratio at the top O2 is higher than at the
# lowest O2, and ends within 5% of 1.0
d = json.load(open("fine.json"))
glc = np.array(d["glc"]); o2 = np.array(d["o2"])
bd = np.array(d["bd"], float); ac = np.array(d["actn"], float)

print("03b-1  falsifier 1: acetoin/BD ratio rises toward parity")
print("  glucose   ratio at low O2   ratio at O2=20   rises?  ends within 5%?")
f1_ok = True
for i, g in enumerate(glc):
    r = ac[i] / bd[i]
    ok = np.isfinite(r)
    j = int(np.argmax(ok))              # first O2 with a solution
    if j > 0:
        print(f"  (glucose {g:.0f}: no solution at O2 {o2[0]}, growth is 0, "
              f"so the first defined O2, {o2[j]}, is used)")
    first, last = r[j], r[-1]
    rises = last > first
    near = abs(last - 1.0) <= 0.05
    f1_ok = f1_ok and rises and near
    print(f"  {g:5.0f}     {first:8.3f}          {last:8.3f}       "
          f"{'yes' if rises else 'NO ':3s}     {'yes' if near else 'NO'}")
print(f"  VERDICT: {'PASS' if f1_ok else 'FAIL'} (POST HOC rule)")
print()

# falsifier 3: capacity per glucose at a fixed C:O should not change with scale
# when maintenance is negligible. maintenance and growth set to 0.
# rule: spread (max - min) / max under 10% at every O2/glucose ratio tested
m = cobra.io.load_json_model("models2/iYO844.json")
bio = [r for r in m.reactions if r.objective_coefficient != 0][0]
base = dict(m.medium)
m.reactions.ATPM.bounds = (0, 0)
bio.bounds = (0, 0)
m.objective = BD

print("03b-3  falsifier 3: BD per glucose at fixed O2/glucose, maintenance off")
print("  O2/glc   BD per glucose at glucose 3, 5, 10, 15, 20        spread")
f3_ok = True
for f in (0.25, 0.5, 0.75, 1.0):
    vals = []
    for g in (3, 5, 10, 15, 20):
        md = dict(base); md["EX_glc__D_e"] = float(g); md["EX_o2_e"] = float(g * f)
        m.medium = md
        s = m.optimize()
        vals.append(s.objective_value / g if s.status == "optimal" else np.nan)
    spread = 100 * (max(vals) - min(vals)) / max(vals)
    f3_ok = f3_ok and spread < 10
    print(f"  {f:4.2f}     " + "  ".join(f"{v:.4f}" for v in vals) + f"     {spread:.2f}%")
print(f"  VERDICT: {'PASS' if f3_ok else 'FAIL'} (POST HOC rule)")
print("  note: a linear model with no fixed costs scales exactly, so this is")
print("  close to guaranteed. treat it as a setup check, not strong evidence.")
print()
# same test with maintenance left at its normal 9 (not scored, just to show
# what the "maintenance negligible" condition is doing)
m.reactions.ATPM.bounds = (9.0, 9.0)
print("03b-3b same test, maintenance back at 9 (not scored)")
for f in (0.25, 0.5, 0.75, 1.0):
    vals = []
    for g in (3, 5, 10, 15, 20):
        md = dict(base); md["EX_glc__D_e"] = float(g); md["EX_o2_e"] = float(g * f)
        m.medium = md
        s = m.optimize()
        vals.append(s.objective_value / g if s.status == "optimal" else np.nan)
    spread = 100 * (max(vals) - min(vals)) / max(vals)
    print(f"  {f:4.2f}     " + "  ".join(f"{v:.4f}" for v in vals) + f"     {spread:.2f}%")
print("  the fixed cost only bites at low glucose and low O2, where it eats")
print("  part of the glucose. that is why the hypothesis says maintenance negligible.")
print()
print("03b-2  falsifier 2: UNSCORED. the plan gave no percentage for the parity point.")
