# 02_validation_fit.py
# fits a logistic curve to the standard-medium runs in Table 1 of Rebecchi 2018 (Biotechnol Biofuels 11:145)
# each row is (test ID, qO2 at start, qO2 at end, BD g/L, acetoin g/L)
# should get: x0 = 7.76, 95% CI [6.16, 9.37], k = 0.43, pseudo-R^2 = 0.618, inside window: YES
import numpy as np
from scipy.optimize import curve_fit

D = [("SM-5",0.4,0.2,19.7,0.2), ("SM-V3",0.5,0.2,17.5,0.0), ("SM-6",0.6,0.3,18.0,0.1),
     ("SM-2",0.7,0.4,17.6,0.0), ("SM-3",0.7,0.5,15.6,0.0), ("SM-4",1.2,0.8,17.0,0.1),
     ("SM-V2",1.5,0.6,16.8,1.4), ("SM-7",2.3,1.4,17.1,0.8), ("SM-8",2.6,1.7,18.4,1.7),
     ("SM-9",3.6,2.6,16.3,2.4), ("SM-V1",4.3,1.6,19.7,2.1), ("SM-V4",5.0,2.4,19.3,3.8),
     ("SM-V7",6.1,4.5,3.2,9.9), ("SM-V5",7.9,2.7,19.0,2.7), ("SM-10",8.4,5.2,2.0,11.0),
     ("SM-V6",9.8,4.1,7.3,10.5)]

x = np.array([d[1] for d in D])                      # qO2 at the start
y = np.array([d[4]/(d[3]+d[4]) for d in D])          # fraction of product that is acetoin

lg = lambda x, x0, k: 1/(1+np.exp(-k*(x-x0)))
p, cov = curve_fit(lg, x, y, p0=[6, 1.5], maxfev=20000)
x0, k = p; ci = 1.96*np.sqrt(np.diag(cov))[0]
r2 = 1 - np.sum((y-lg(x,*p))**2)/np.sum((y-y.mean())**2)

print(f"observed crossover x0 = {x0:.2f}  95% CI [{x0-ci:.2f}, {x0+ci:.2f}]")
print(f"steepness k = {k:.2f}   pseudo-R^2 = {r2:.3f}")
print("model predicted window: 4.25 -> 8.50")
print(f"inside window? {'YES' if 4.25 <= x0 <= 8.50 else 'NO'}")


# extra stats checks, added 2026-11-30
# each pass rule was written before the run. failures get printed too.
# the mixed strategy reading in 02-6 came after, so it prints as POST HOC.
import math
import random
import warnings
from scipy.optimize import OptimizeWarning
warnings.simplefilter("ignore", OptimizeWarning)   # some bootstrap resamples can't be fit

print()
print("=" * 70)
print("STATISTICS UPGRADES")
print("=" * 70)

LO, HI = 4.25, 8.50

# 02-1 chance-coverage null
# pre-reg: "x0 landed inside 4.25-8.50" is only impressive if the
# window is narrow relative to the range tested. compute what fraction of
# the observed qO2 range the window covers. then use a sharper test: a
# point prediction, the geometric midpoint of the two capacity optima.
xmin, xmax = min(x), max(x)
lin_cov = (HI - LO) / (xmax - xmin)
log_cov = (math.log(HI) - math.log(LO)) / (math.log(xmax) - math.log(xmin))
point_pred = math.sqrt(LO * HI)
print()
print("[02-1] Chance-coverage null")
print("       tested qO2 range            %.1f to %.1f" % (xmin, xmax))
print("       window %.2f-%.2f covers     %.0f%% of that range on a linear axis" % (LO, HI, 100*lin_cov))
print("                                   %.0f%% on a log axis" % (100*log_cov))
print("       so a crossover placed at random lands inside about %.0f%% of the time." % (100*lin_cov))
print("       landing inside is therefore WEAK evidence on its own.")
print("       sharper test, point prediction = geometric midpoint sqrt(%.2f x %.2f) = %.2f" % (LO, HI, point_pred))
print("       observed x0 %.2f, off the point prediction by %+.2f (%.0f%%)"
      % (x0, x0 - point_pred, 100*abs(x0-point_pred)/point_pred))
print("       point prediction inside the 95% CI of x0:",
      "YES" if (x0-ci) <= point_pred <= (x0+ci) else "NO")
# added 2026-12-02, after the result above was known, so POST HOC.
# the CI above uses 1.96. with only 16 runs the usual small-sample choice is
# a t value with n - 2 = 14 degrees of freedom. the verdict flips, so both
# get printed.
from scipy import stats
t14 = stats.t.ppf(0.975, len(x) - 2)
ci_t = t14 * np.sqrt(np.diag(cov))[0]
print("       same check with a t interval (t = %.3f, 14 df): [%.2f, %.2f]"
      % (t14, x0 - ci_t, x0 + ci_t))
print("       point prediction inside the t interval:",
      "YES" if (x0-ci_t) <= point_pred <= (x0+ci_t) else "NO")
print("       POST HOC note: the verdict depends on which interval is used.")

# 02-2 bootstrap x0
# pre-reg: resample the 16 runs with replacement 2000 times, refit,
# report the percentile CI next to the curve-fit CI. with only 16 runs the
# two can disagree.
random.seed(0)
boots = []
idx = list(range(len(x)))
for _ in range(2000):
    pick = [random.choice(idx) for _ in idx]
    xb = np.array([x[i] for i in pick]); yb = np.array([y[i] for i in pick])
    if len(set(yb.tolist())) < 2:
        continue
    try:
        pb, _c = curve_fit(lg, xb, yb, p0=[6, 1.5], maxfev=20000)
        if 0 < pb[0] < 30:
            boots.append(pb[0])
    except Exception:
        continue
boots.sort()
if not boots:
    raise SystemExit('bootstrap produced no fits')
b_lo = boots[int(0.025*len(boots))]; b_hi = boots[int(0.975*len(boots))]
b_med = boots[len(boots)//2]
print()
print("[02-2] Bootstrap on x0, 2000 resamples")
print("       converged            %d of 2000" % len(boots))
print("       bootstrap median     %.2f" % b_med)
print("       bootstrap 95%% CI     [%.2f, %.2f]" % (b_lo, b_hi))
print("       point prediction %.2f inside the bootstrap CI:" % point_pred,
      "YES" if b_lo <= point_pred <= b_hi else "NO")
print("       curve_fit 95%% CI     [%.2f, %.2f]" % (x0-ci, x0+ci))
print("       bootstrap CI is %s than the curve_fit CI"
      % ("WIDER" if (b_hi-b_lo) > 2*ci else "narrower"))
print("       still inside the model window:", "YES" if LO <= b_med <= HI else "NO")

# 02-3 leave-one-out
# pre-reg: refit 16 times dropping one run each time. report the
# range of x0 and flag any single run that moves it outside the window.
# SM-V5 (high qO2, BD-dominant, against the trend) is the candidate.
loo = []
for drop in range(len(x)):
    xk = np.array([x[i] for i in range(len(x)) if i != drop])
    yk = np.array([y[i] for i in range(len(y)) if i != drop])
    try:
        pk, _c = curve_fit(lg, xk, yk, p0=[6, 1.5], maxfev=20000)
        loo.append((D[drop][0], pk[0]))
    except Exception:
        loo.append((D[drop][0], float("nan")))
vals = [v for _, v in loo if v == v]
outside = [(nm, v) for nm, v in loo if v == v and not (LO <= v <= HI)]
print()
print("[02-3] Leave-one-out, 16 refits")
print("       x0 range             %.2f to %.2f" % (min(vals), max(vals)))
print("       most influential run %s, moves x0 to %.2f"
      % max(loo, key=lambda t: abs(t[1]-x0) if t[1] == t[1] else -1))
if outside:
    for nm, v in outside:
        print("       dropping %s moves x0 to %.2f, OUTSIDE the window" % (nm, v))
    print("       result depends on single runs:", "YES")
else:
    print("       no single run moves x0 outside %.2f-%.2f:" % (LO, HI), "ROBUST")

# 02-4 model comparison by AIC
# pre-reg: if the logistic does not clearly beat a constant, the
# "switch" is weakly supported by these 16 runs. delta-AIC >= 10 is decisive,
# 4-7 is considerable support (Burnham & Anderson).
def _aic(resid, k):
    n = len(resid)
    rss = float(np.sum(resid**2))
    return n*math.log(rss/n) + 2*k, rss

r_const = y - y.mean()
aic_c, rss_c = _aic(r_const, 1)
A = np.vstack([x, np.ones(len(x))]).T
coef, *_ = np.linalg.lstsq(A, y, rcond=None)
r_lin = y - A.dot(coef)
aic_l, rss_l = _aic(r_lin, 2)
r_log = y - lg(x, *p)
aic_g, rss_g = _aic(r_log, 2)
best = min(aic_c, aic_l, aic_g)
print()
print("[02-4] Model comparison by AIC")
print("       constant   RSS %.4f   AIC %+7.2f   dAIC %5.2f" % (rss_c, aic_c, aic_c-best))
print("       linear     RSS %.4f   AIC %+7.2f   dAIC %5.2f" % (rss_l, aic_l, aic_l-best))
print("       logistic   RSS %.4f   AIC %+7.2f   dAIC %5.2f" % (rss_g, aic_g, aic_g-best))
print("       logistic beats constant by dAIC %.2f" % (aic_c-aic_g))
print("       logistic beats linear by dAIC %.2f" % (aic_l-aic_g))
print("       what this supports: acetoin fraction DEPENDS on qO2 (logistic and")
print("       linear both crush the constant). what it does NOT support: that the")
print("       dependence is a sharp SWITCH. logistic vs linear is a tie, so these")
print("       16 runs cannot tell a switch from a straight line.")

# 02-5 measurement uncertainty on the x axis
# pre-reg: qO2 is reported as an onset and an end value. refit with
# each and with the midpoint. report all three x0. if the window verdict
# flips between them, say so.
variants = [("onset", [d[1] for d in D]),
            ("end", [d[2] for d in D]),
            ("midpoint", [(d[1]+d[2])/2 for d in D])]
print()
print("[02-5] Which qO2 column is used")
print("       column      x0      95% CI            inside window?")
flips = []
for nm, xv in variants:
    xa = np.array(xv, float)
    try:
        pv, cv = curve_fit(lg, xa, y, p0=[6, 1.5], maxfev=20000)
        civ = 1.96*math.sqrt(cv[0][0])
        ins = LO <= pv[0] <= HI
        flips.append(ins)
        print("       %-10s %6.2f  [%5.2f, %5.2f]   %s" % (nm, pv[0], pv[0]-civ, pv[0]+civ, "YES" if ins else "NO"))
    except Exception as e:
        print("       %-10s fit failed (%s)" % (nm, type(e).__name__))
print("       verdict is the same for every column:", "YES" if len(set(flips)) == 1 else "NO, IT FLIPS")

# 02-6 RQ, a second independent observable
# pre-reg: Rebecchi report RQ 1.8-2.5 over their BD-favoured band
# (qO2 1.4-7.9). the model can predict RQ = CO2 out / O2 in at each qO2.
# pass = model RQ inside 1.8-2.5 somewhere in the BD-favoured window, with
# RQ falling as qO2 rises. this tests a different output than product
# fraction, from data already transcribed.
print()
print("[02-6] RQ prediction, independent observable")
try:
    import cobra as _cobra, warnings as _w
    _w.filterwarnings("ignore")
    _m = _cobra.io.load_json_model("models2/iYO844.json")
    _bio = _m.reactions.get_by_id("BIOMASS_BS_10")
    _base = dict(_m.medium)
    print("       qO2    RQ(growth-max)   RQ(BD-max at 50% growth)")
    rq_bd = []; rq_gm = []
    for q in [1.4, 2.0, 3.0, 4.25, 6.0, 7.9]:
        md = dict(_base); md["EX_glc__D_e"] = 10.0; md["EX_o2_e"] = q
        _m.medium = md
        _m.objective = _bio
        s1 = _m.optimize()
        rq1 = s1.fluxes["EX_co2_e"] / -s1.fluxes["EX_o2_e"] if s1.fluxes["EX_o2_e"] < -1e-9 else float("nan")
        lb = _bio.lower_bound; _bio.lower_bound = 0.5*s1.objective_value
        _m.objective = "EX_btd_RR_e"
        s2 = _m.optimize()
        rq2 = s2.fluxes["EX_co2_e"] / -s2.fluxes["EX_o2_e"] if s2.fluxes["EX_o2_e"] < -1e-9 else float("nan")
        _bio.lower_bound = lb; _m.objective = _bio
        rq_bd.append(rq2); rq_gm.append(rq1)
        print("       %4.2f   %12.2f   %12.2f" % (q, rq1, rq2))
    inband = [v for v in rq_bd if v == v and 1.8 <= v <= 2.5] + \
             [v for v in rq_gm if v == v and 1.8 <= v <= 2.5]
    fall_gm = all(rq_gm[i] >= rq_gm[i+1] - 1e-9 for i in range(len(rq_gm)-1))
    fall_bd = all(rq_bd[i] >= rq_bd[i+1] - 1e-9 for i in range(len(rq_bd)-1))
    print("       Rebecchi report RQ 1.8-2.5 over qO2 1.4-7.9")
    print("       model RQ enters 1.8-2.5 in either column:", "YES" if inband else "NO")
    print("       RQ falls with qO2, growth-max column:", "YES" if fall_gm else "NO")
    print("       RQ falls with qO2, BD-max column:", "YES" if fall_bd else "NO, it ticks back up")
    print("       PRE-REGISTERED RESULT: FAIL. neither column reproduces the band.")
    print()
    print("       POST HOC, label it as such: the observed 1.8-2.5 sits BETWEEN")
    print("       growth-max (~1.1) and BD-max (4.4-10.4). real cells are running")
    print("       a mixed strategy, neither pure growth nor pure product. that is")
    print("       a reading of the gap, not a prediction the model made.")
    print("       caveats: different species, rich medium vs glucose minimal.")
except Exception as _e:
    print("       could not run:", type(_e).__name__, _e)

# 02-7 the carbon-axis gap
print()
print("[02-7] What this dataset can and cannot test")
print("       Rebecchi Table 1 columns: N, Q_G, kLa, OTR, qO2, RQ, dissolved CO2,")
print("       BD, acetoin, glycerol, ethanol, CDW.  There is NO per-run glucose uptake.")
print("       So this dataset tests the OXYGEN axis at an assumed carbon supply.")
print("       It does NOT test the C:O ratio itself, which is the actual claim.")
print("       Further gaps: B. licheniformis not B. subtilis; rich medium")
print("       (beef extract 10 g/L, peptone 10 g/L, glucose 40 g/L) at 30 C,")
print("       against the model's glucose minimal medium.")
print("=" * 70)
