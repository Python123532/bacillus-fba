# 02b  second external check, Heyman 2019
#
# Heyman, Lamm, Tulke, Regestein and Buchs 2019, Microb Cell Fact 18:78
# doi 10.1186/s12934-019-1126-9, open access
#
# they grew Bacillus licheniformis DSM 8785 in shake flasks and changed the
# oxygen supply by changing the filling volume. gives a second outside dataset
# for the oxygen question, independent of Rebecchi.
#
# POST HOC. I read their numbers before writing the pass rule, so this is a
# comparison, not a prediction. reported either way.
#
# needs fine.json, so run 01 first.
import json, numpy as np

# numbers from the Results text, not read off a figure.
# max BD drops roughly linearly, 80 g/L at OTRmax 4 to 65 g/L at 16.
# acetoin goes 2 to 12 g/L between OTRmax 4 and 13, then 28 g/L at 16.
H = {"otr":      [4.0, 13.0, 16.0],
     "bd_gL":    [80.0, None, 65.0],
     "actn_gL":  [2.0, 12.0, 28.0]}

print("HEYMAN 2019 EXTERNAL CHECK")
print("B. licheniformis DSM 8785, shake flask, oxygen set by filling volume")
print()
print("  OTRmax mmol/L/h |   BD g/L | acetoin g/L")
for i, o in enumerate(H["otr"]):
    b = H["bd_gL"][i]
    print(f"    {o:5.1f}         | {('%6.1f' % b) if b else '     .'} | {H['actn_gL'][i]:7.1f}")
print()

# 02b-1  direction
print("02b-1  direction of each product against oxygen")
print("  rule: butanediol must fall as oxygen rises, acetoin must rise.")
bd_falls = H["bd_gL"][2] < H["bd_gL"][0]
ac_rises = H["actn_gL"][2] > H["actn_gL"][0]
print(f"  observed: BD {H['bd_gL'][0]:.0f} -> {H['bd_gL'][2]:.0f} g/L, "
      f"acetoin {H['actn_gL'][0]:.0f} -> {H['actn_gL'][2]:.0f} g/L over OTRmax 4 to 16")

d = json.load(open("fine.json"))
glcs = np.array(d["glc"], float); o2s = np.array(d["o2"], float)
EDGE = 0.75 * o2s[-1]
rb, ra = [], []
for i, g in enumerate(glcs):
    b = np.array(d["bd"][i], float); a = np.array(d["actn"][i], float)
    ob = o2s[int(np.nanargmax(b))]; oa = o2s[int(np.nanargmax(a))]
    if ob < EDGE: rb.append(g / ob)
    if oa < EDGE: ra.append(g / oa)
bd_co, ac_co = np.mean(rb), np.mean(ra)
model_sep = bd_co / ac_co
# a higher C:O means less oxygen per carbon
print(f"  model: BD C:O* {bd_co:.3f} vs acetoin {ac_co:.3f}. BD wants the higher")
print(f"         carbon to oxygen ratio, so BD peaks at less oxygen than acetoin.")
model_bd_low = bd_co > ac_co      # model puts BD at less oxygen than acetoin
agree = bd_falls and ac_rises and model_bd_low
print(f"  VERDICT: {'PASS' if agree else 'FAIL'}, "
      f"model and data {'agree' if agree else 'do not agree'} on which product "
      f"each oxygen level favours.")
print()

# 02b-2  size of the gap
print("02b-2  size of the separation")
print("  rule: the observed separation must land inside 1.80 to 2.20, the band")
print("        used in 06-C and 06-E.")
print("  BD falls across the whole tested range, so its best oxygen is at or")
print("  below 4. acetoin climbs across the whole range, so its best oxygen is")
print("  at or above 16. the separation is therefore AT LEAST 16/4.")
obs_lower_bound = H["otr"][2] / H["otr"][0]
print(f"  observed: separation >= {obs_lower_bound:.2f}x")
print(f"  model:    separation  = {model_sep:.3f}x")
ok = 1.80 <= obs_lower_bound <= 2.20
print(f"  VERDICT: {'PASS' if ok else 'FAIL'}. the model puts the two optima "
      f"{model_sep:.2f}x apart,")
gap_word = "under-predicts" if model_sep < obs_lower_bound else "does not under-predict"
print(f"           the data put them at least {obs_lower_bound:.0f}x apart. the model "
      f"{gap_word} the gap.")
print()

print("WHAT THIS CHECK CANNOT DO")
print("  B. licheniformis, not B. subtilis. the model is a B. subtilis 168")
print("    reconstruction, so this is a cross species comparison, same weakness")
print("    the Rebecchi check has.")
print("  OTRmax is how much oxygen the flask can deliver, not how much a cell")
print("    takes up. the model axis is uptake per gram of cells.")
print("  Heyman report end of batch concentrations in g/L. the model reports")
print("    fluxes. only the direction and the ratio survive that gap.")
print("  neither optimum sits inside their tested window, so 4x is a floor on")
print("    the separation and not a measurement of it. the real figure could be")
print("    much larger. it only can't be smaller if flask supply maps onto the")
print("    model's axis the way this comparison assumes, and BD has two points.")
print("  glucose supply is not matched between the two.")
