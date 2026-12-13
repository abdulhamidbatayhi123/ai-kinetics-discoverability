"""Paper 2 (Digital Discovery version): two figures drawn only from results files (nothing is estimated here).

fig_p2_choice: which of three candidate laws (LDF, quadratic driving force, pseudo-second-order) the likelihood
    chose, as fractions of the 45 estimation replicates (rep >= 15), against Da; Pe ~94, exact isotherm;
    a-d = (Langmuir, step) x (noise 0.5 %, 2 %). Source: results/p2_e6_modelselect.json (post hoc analysis E6).
fig_p2_obs: success against Da with 200 observation times per run (dashed; the main grid, results/p2_figdata.json,
    and E6 for the choice among laws) and with about 2,000 (solid; results/p2_e11_summary.json, pool "both", the
    analysis E11 declared before it ran): discovery by the best method (blue), choice of the LDF law among three
    (black) and identifiability of k (vermilion); same four slices.

    P2_FIG_TARGET=rsc python fig_p2_choice_obs.py
"""
import json
import re
from collections import Counter

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import p2_figstyle as S  # noqa: E402

E6 = "results/p2_e6_modelselect.json"
E11 = "results/p2_e11_summary.json"
FD = "results/p2_figdata.json"
PANELS = (("langmuir", "0.005"), ("langmuir", "0.02"), ("step", "0.005"), ("step", "0.02"))
ISO = {"langmuir": "Langmuir", "step": "MOF-303-like step"}
LAWS = (("ldf", "LDF (true law)", S.OI["black"]), ("qdf", "quadratic driving force", S.OI["sky"]),
        ("pso", "pseudo-second-order", S.OI["orange"]))


def e6_counts():
    rows = json.load(open(E6, encoding="utf-8"))["rows"]
    out = {}
    for key, r in rows.items():
        cell, sig, eps, rep = key.split("|")
        if int(rep) < 15:
            continue
        iso = cell.split("_")[0]
        da = float(re.search(r"da([\d.e+]+)", cell).group(1))
        out.setdefault((iso, sig, eps), {}).setdefault(da, Counter())[r["best"]] += 1
    return out


def fig_choice():
    cnt = e6_counts()
    fig, axs = plt.subplots(1, 4, figsize=(S.W2, 58 * S.MM), layout="constrained", sharey=True)
    for ax, (iso, sig), letter in zip(axs, PANELS, "abcd"):
        by = cnt[(iso, sig, "0.0")]
        das = sorted(by)
        x = np.arange(len(das))
        bottom = np.zeros(len(das))
        for law, lab, col in LAWS:
            frac = np.array([by[d][law] / sum(by[d].values()) for d in das])
            ax.bar(x, frac, bottom=bottom, color=col, width=0.8, label=lab, edgecolor="white", linewidth=0.3)
            bottom += frac
        ax.set_xticks(x)
        lg = [round(2 * np.log10(d)) / 2 for d in das]
        ax.set_xticklabels([f"{v:g}".replace("-", "\u2212") if v == int(v) else "" for v in lg])
        ax.set_xlabel("log$_{10}$ Da")
        ax.set_title(f"{ISO[iso]}, noise {float(sig) * 100:g} %", fontsize=S.SMALL_PT)
        S.letter(ax, letter, x=-0.12)
    axs[0].set_ylabel("fraction of replicates\nin which the law was chosen")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=S.SMALL_PT)
    return fig


def fig_obs():
    e11 = json.load(open(E11, encoding="utf-8"))
    fd = json.load(open(FD, encoding="utf-8"))["h2b"]
    cnt = e6_counts()
    fig, axs = plt.subplots(1, 4, figsize=(S.W2, 62 * S.MM), layout="constrained", sharey=True)
    for ax, (iso, sig), letter in zip(axs, PANELS, "abcd"):
        sl = fd[f"sigma={sig}|eps=0.0|{iso}|pe=1.0"]
        for key, col in (("disc", S.ROLE["disc"]), ("ident", S.ROLE["ident"])):
            d = np.array([(a, b / n) for a, b, n in sl[key]])
            ax.plot(np.log10(d[:, 0]), d[:, 1], color=col, ls="--", lw=0.9, marker="o", ms=2.2, mfc="white")
        by = cnt[(iso, sig, "0.0")]
        das = sorted(by)
        ax.plot(np.log10(das), [by[d]["ldf"] / sum(by[d].values()) for d in das], color=S.OI["black"], ls="--",
                lw=0.9, marker="s", ms=2.2, mfc="white")
        e = e11[f"{iso}|sigma={sig}|both"]
        for key, col, mk in (("disc_by_da", S.ROLE["disc"], "o"), ("select_by_da", S.OI["black"], "s"),
                             ("ident_by_da", S.ROLE["ident"], "^")):
            xs = sorted(e[key], key=float)
            ax.plot(np.log10([float(v) for v in xs]), [e[key][v] for v in xs], color=col, ls="-", lw=1.2,
                    marker=mk, ms=2.6)
        ax.axhline(0.5, color=S.ROLE["muted"], lw=0.5)
        ax.set_xlabel("log$_{10}$ Da")
        ax.set_title(f"{ISO[iso]}, noise {float(sig) * 100:g} %", fontsize=S.SMALL_PT)
        S.letter(ax, letter, x=-0.12)
    axs[0].set_ylabel("fraction of replicates")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=S.ROLE["disc"], lw=1.2, label="law discovered (best method)"),
         Line2D([], [], color=S.OI["black"], lw=1.2, label="LDF chosen among three laws"),
         Line2D([], [], color=S.ROLE["ident"], lw=1.2, label="rate constant identifiable"),
         Line2D([], [], color=S.ROLE["muted"], lw=1.2, ls="-", label="about 2,000 observations"),
         Line2D([], [], color=S.ROLE["muted"], lw=0.9, ls="--", label="200 observations")]
    fig.legend(handles=h, loc="outside lower center", ncol=3, fontsize=S.SMALL_PT)
    return fig


if __name__ == "__main__":
    S.apply()
    for p in S.save(fig_choice(), "paper2/fig_p2_choice", inputs=[E6]):
        print("wrote", p)
    for p in S.save(fig_obs(), "paper2/fig_p2_obs", inputs=[E6, E11, FD]):
        print("wrote", p)
