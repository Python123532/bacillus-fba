# 07 - figures 1-6
# run 01 first (makes fine.json) and 05 first (makes coupling.json).
# fig 4's 16 rows are typed in by hand from Rebecchi 2018 Table 1, and fig 6's
# numbers come from the Heyman 2019 text. those are the only places data is
# typed in instead of loaded.
# one function per figure, each saves its own png.

import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")          # write to file, no window
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

DPI = 220
BG = "#fcfcfb"
BD_C = "#2a78d6"
AC_C = "#eb6834"

O2_UNIT = "O$_2$ uptake bound (mmol gDW$^{-1}$ h$^{-1}$)"
GLC_UNIT = "glucose uptake bound (mmol gDW$^{-1}$ h$^{-1}$)"
CAP_UNIT = "capacity (mmol gDW$^{-1}$ h$^{-1}$)"


def new_fig(w, h):
    fig, ax = plt.subplots(figsize=(w, h))
    fig.patch.set_facecolor(BG)
    ax.set_facecolor(BG)
    return fig, ax


def save(fig, name):
    fig.tight_layout()
    fig.savefig(name, dpi=DPI, facecolor=BG)
    plt.close(fig)
    print("saved", name)


def load_fine():
    with open("fine.json") as f:
        d = json.load(f)
    return (np.array(d["glc"], float), np.array(d["o2"], float),
            np.array(d["bd"], float), np.array(d["actn"], float))


def optima(glc, o2, grid):
    # best O2 for each glucose, using 01's edge rule: throw out any optimum
    # at or above 0.75 x the top of the O2 grid
    edge = 0.75 * o2[-1]
    gs, os_ = [], []
    for i in range(len(glc)):
        row = grid[i]
        if np.all(np.isnan(row)):
            continue
        best = o2[int(np.nanargmax(row))]
        if best < edge:
            gs.append(glc[i])
            os_.append(best)
    return np.array(gs), np.array(os_)


def fig1_envelope():
    # BD and acetoin capacity vs O2 at glucose 10, with the peaks marked
    glc, o2, bd, ac = load_fine()
    i = int(np.where(glc == 10.0)[0][0])
    b, a = bd[i], ac[i]
    ob, oa = o2[int(np.nanargmax(b))], o2[int(np.nanargmax(a))]

    fig, ax = new_fig(7, 4.6)
    ax.plot(o2, b, color=BD_C, lw=2, label="2,3-butanediol")
    ax.plot(o2, a, color=AC_C, lw=2, label="acetoin")
    ax.axvline(ob, color=BD_C, ls="--", lw=1)
    ax.axvline(oa, color=AC_C, ls="--", lw=1)
    ax.plot([ob], [np.nanmax(b)], "o", color=BD_C, ms=7, zorder=5)
    ax.plot([oa], [np.nanmax(a)], "o", color=AC_C, ms=7, zorder=5)
    ax.annotate(f"optimum {ob:.2f}", (ob, np.nanmax(b)),
                textcoords="offset points", xytext=(8, 6), color=BD_C, fontsize=9)
    ax.annotate(f"optimum {oa:.2f}", (oa, np.nanmax(a)),
                textcoords="offset points", xytext=(8, 6), color=AC_C, fontsize=9)
    ax.set_xlabel(O2_UNIT)
    ax.set_ylabel(CAP_UNIT)
    ax.set_title("Fig 1. Capacity envelope at glucose 10, optima 2.00x apart")
    ax.set_ylim(0, max(np.nanmax(b), np.nanmax(a)) * 1.15)   # room for labels
    ax.legend(frameon=False)
    save(fig, "fig1_envelope.png")


def fig2_ratio():
    # C:O* against glucose for both products, with the stoichiometric 2.00 and 1.00
    glc, o2, bd, ac = load_fine()
    gb, ob = optima(glc, o2, bd)
    ga, oa = optima(glc, o2, ac)
    rb, ra = gb / ob, ga / oa

    fig, ax = new_fig(7, 4.6)
    ax.axhline(2.00, color=BD_C, ls="--", lw=1, alpha=0.7)
    ax.axhline(1.00, color=AC_C, ls="--", lw=1, alpha=0.7)
    ax.plot(gb, rb, "o-", color=BD_C, lw=1.5, ms=5, label="2,3-butanediol")
    ax.plot(ga, ra, "s-", color=AC_C, lw=1.5, ms=5, label="acetoin")
    ax.text(glc[-1], 2.00, " stoichiometry 2.00", va="bottom", ha="right",
            color=BD_C, fontsize=9)
    ax.text(glc[-1], 1.00, " stoichiometry 1.00", va="bottom", ha="right",
            color=AC_C, fontsize=9)
    ax.set_xlabel(GLC_UNIT)
    ax.set_ylabel("C:O* at the optimum (dimensionless)")
    ax.set_title(f"Fig 2. C:O* stays near the stoichiometric value\n"
                 f"BD {rb.mean():.3f}, acetoin {ra.mean():.3f}, "
                 f"separation {rb.mean()/ra.mean():.3f}x")
    ax.set_ylim(0, 3)
    ax.legend(frameon=False, loc="upper right")
    save(fig, "fig2_ratio.png")


def fig3_heatmap():
    # BD capacity over the glucose x O2 plane, optimum ridge drawn on top
    glc, o2, bd, ac = load_fine()
    grid = np.where(np.isnan(bd), 0.0, bd)
    gb, ob = optima(glc, o2, bd)

    fig, ax = new_fig(7.4, 4.8)
    do, dg = o2[1] - o2[0], glc[1] - glc[0]   # half a step either side
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap="viridis",
                   extent=[o2[0] - do / 2, o2[-1] + do / 2,
                           glc[0] - dg / 2, glc[-1] + dg / 2])
    cb = fig.colorbar(im, ax=ax)
    cb.set_label("2,3-butanediol " + CAP_UNIT)
    ax.plot(ob, gb, "o-", color="white", lw=1.6, ms=4, label="optimum ridge")
    ax.plot(glc / 2.0, glc, "--", color=BD_C, lw=1.4, label="C:O = 2.00")
    ax.axvline(0.75 * o2[-1], color="0.4", ls=":", lw=1.2,
               label="censoring edge (0.75 x max)")
    ax.set_xlabel(O2_UNIT)
    ax.set_ylabel(GLC_UNIT)
    ax.set_title("Fig 3. Butanediol capacity over the glucose x O$_2$ plane")
    ax.legend(frameon=False, loc="upper right", fontsize=8, labelcolor="black")
    save(fig, "fig3_heatmap.png")


# the one block i typed by hand: Rebecchi 2018 Table 1, standard medium, 16 runs
# (name, qO2 onset, qO2 end, BD g/L, acetoin g/L)
REBECCHI = [
    ("SM-5", 0.4, 0.2, 19.7, 0.2), ("SM-V3", 0.5, 0.2, 17.5, 0.0),
    ("SM-6", 0.6, 0.3, 18.0, 0.1), ("SM-2", 0.7, 0.4, 17.6, 0.0),
    ("SM-3", 0.7, 0.5, 15.6, 0.0), ("SM-4", 1.2, 0.8, 17.0, 0.1),
    ("SM-V2", 1.5, 0.6, 16.8, 1.4), ("SM-7", 2.3, 1.4, 17.1, 0.8),
    ("SM-8", 2.6, 1.7, 18.4, 1.7), ("SM-9", 3.6, 2.6, 16.3, 2.4),
    ("SM-V1", 4.3, 1.6, 19.7, 2.1), ("SM-V4", 5.0, 2.4, 19.3, 3.8),
    ("SM-V7", 6.1, 4.5, 3.2, 9.9), ("SM-V5", 7.9, 2.7, 19.0, 2.7),
    ("SM-10", 8.4, 5.2, 2.0, 11.0), ("SM-V6", 9.8, 4.1, 7.3, 10.5),
]


def fig4_validation(): # Claude basically got the scaling for the Rebecchi fit entirely wrong when I tried debugging and I looked at it, and edited the code myself since it was wrong. The logistic fit itself was wrong when I made it, Claude helped me fix it.
    # acetoin fraction vs qO2, logistic fit, x0 with its CI, model window shaded
    x = np.array([r[1] for r in REBECCHI])
    y = np.array([r[4] / (r[3] + r[4]) for r in REBECCHI])

    def logistic(v, x0, k):
        return 1.0 / (1.0 + np.exp(-k * (v - x0)))

    p, cov = curve_fit(logistic, x, y, p0=[6, 1.5], maxfev=20000)
    x0, k = p
    ci = 1.96 * math.sqrt(cov[0][0])
    r2 = 1 - np.sum((y - logistic(x, *p)) ** 2) / np.sum((y - y.mean()) ** 2)

    lo, hi = 4.25, 8.50
    xs = np.linspace(0, 11, 400)

    fig, ax = new_fig(7, 4.6)
    ax.axvspan(lo, hi, color=BD_C, alpha=0.12,
               label=f"model window {lo}-{hi}")
    ax.plot(xs, logistic(xs, *p), color="#444444", lw=2, label="logistic fit")
    ax.plot(x, y, "o", color=AC_C, ms=7, zorder=5,
            label="Rebecchi 2018 (n=16)")
    ax.errorbar([x0], [0.5], xerr=[[ci], [ci]], fmt="D", color="#444444",
                ms=6, capsize=5, zorder=6,
                label=f"$x_0$ = {x0:.2f}  95% CI [{x0-ci:.2f}, {x0+ci:.2f}]")
    ax.set_xlabel("qO$_2$ at onset (mmol gCDW$^{-1}$ h$^{-1}$)")
    ax.set_ylabel("acetoin fraction, AC / (AC + BD)  (dimensionless)")
    ax.set_title(f"Fig 4. Acetoin fraction rises with oxygen uptake\n"
                 f"Rebecchi 2018, pseudo-R$^2$ = {r2:.2f}")
    ax.set_xlim(0, 11)
    ax.set_ylim(-0.05, 1.05)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    save(fig, "fig4_validation.png")


def fig5_coupling():
    # BD and DO vs aeration, one line per X, root-safe region shaded
    with open("coupling.json") as f:
        c = json.load(f)
    thresh = c["root_DO_needed"] * 32.0
    xkeys = [k for k in c if k not in ("root_DO_needed", "Cstar")]
    xkeys.sort(key=float)
    styles = ["-", "--", ":"]

    fig, ax = new_fig(7.6, 4.8)
    ax2 = ax.twinx()
    ax2.set_facecolor(BG)

    for n, k in enumerate(xkeys):
        d = c[k]
        kla = np.array(d["kla"], float)
        cfu = float(k) / (2.2e-13 * 1000.0)
        ax.plot(kla, d["bd"], styles[n], color=BD_C, lw=2,
                label=f"BD, X = {float(k):.1e} gDW/L ({cfu:.1e} CFU/mL)")
        ax2.plot(kla, np.array(d["DO"], float) * 32.0, styles[n],
                 color="0.45", lw=1.3)

    top = max(max(np.array(c[k]["DO"], float) * 32.0) for k in xkeys) * 1.15

    # shade the aeration range that keeps roots above the line, for the
    # default X. shading the DO band instead covered most of the panel and
    # made it look like everything was safe.
    d0 = c[xkeys[0]]
    kla0 = np.array(d0["kla"], float)
    do0 = np.array(d0["DO"], float) * 32.0
    safe = kla0[do0 >= thresh]
    if len(safe) > 0:
        ax.axvspan(safe.min(), kla0.max(), color="#4a9e5c", alpha=0.10)
        ax.annotate(f"roots OK, X = {float(xkeys[0]):.1e}",
                    (safe.min(), ax.get_ylim()[1]), xytext=(6, -12),
                    textcoords="offset points", color="#2e6b3c", fontsize=9)
    ax2.axhline(thresh, color="#4a9e5c", lw=1.6, ls="--")
    ax2.text(kla0.max(), thresh, f" root minimum {thresh:.0f} mg/L ",
             va="bottom", ha="right", color="#2e6b3c", fontsize=9)

    ax.set_xscale("log")           # kLa grid is log-spaced
    ax.set_xlabel("aeration k$_L$a (h$^{-1}$), log scale")
    ax.set_ylabel("2,3-butanediol " + CAP_UNIT, color=BD_C)
    ax2.set_ylabel("dissolved O$_2$ (mg L$^{-1}$), grey", color="0.35")
    ax2.set_ylim(0, top)
    ax.tick_params(axis="y", labelcolor=BD_C)
    ax2.tick_params(axis="y", labelcolor="0.35")
    bd0 = np.array(d0["bd"], float)
    lost = 100 * (1 - bd0[do0 >= thresh].max() / bd0.max())
    ax.set_title(f"Fig 5. Roots need more aeration than butanediol's best,\n"
                 f"costing {lost:.1f}% of butanediol at the default settings")
    ax.legend(frameon=False, fontsize=8, loc="upper center",
              bbox_to_anchor=(0.5, -0.16), ncol=1)
    save(fig, "fig5_coupling.png")


def fig6_heyman():
    # Heyman 2019, B. licheniformis shake flasks, oxygen set by fill volume.
    # same numbers as 02b. BD only has the two ends, the paper calls the drop
    # between them linear, so that stretch is drawn dashed.
    otr_bd, bd = [4.0, 16.0], [80.0, 65.0]
    otr_ac, ac = [4.0, 13.0, 16.0], [2.0, 12.0, 28.0]

    fig, ax = new_fig(7, 4.6)
    ax.plot(otr_bd, bd, "--", color=BD_C, lw=2,
            label="butanediol, middle not reported")
    ax.plot(otr_bd, bd, "o", color=BD_C, ms=8, label="2,3-butanediol")
    ax.plot(otr_ac, ac, "-", color=AC_C, lw=2)
    ax.plot(otr_ac, ac, "o", color=AC_C, ms=8, label="acetoin")
    ax.set_xlabel("max oxygen transfer capacity (mmol L$^{-1}$ h$^{-1}$)")
    ax.set_ylabel("final concentration (g L$^{-1}$)")
    ax.set_title("Fig 6. More oxygen, less butanediol and more acetoin "
                 "(Heyman 2019)")
    ax.set_xlim(2, 18)
    ax.set_ylim(0, 90)
    ax.text(2.4, 45, "$\\it{B.\\ licheniformis}$, shake flasks\n"
            "direction matches the model\n"
            "gap is at least 4x, model says 1.99x",
            fontsize=8, color="#444444", va="center")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    save(fig, "fig6_heyman.png")


if __name__ == "__main__":
    fig1_envelope()
    fig2_ratio()
    fig3_heatmap()
    fig4_validation()
    fig5_coupling()
    fig6_heyman()
    print("all figures done")
