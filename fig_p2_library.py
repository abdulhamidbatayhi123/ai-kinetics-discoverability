"""Paper 2 (Digital Discovery version), figure: why discovery fails first (post hoc, E16 and E5). Results files only.

a, fitted discovery boundary against identifiability boundary in every slice with noise, for the three libraries
   (results/p2_e16_summary.json); triangles at the top edge: success of at least 50 % at every level; thin vertical
   lines lead to the last crossing of 50 % (results/p2_e17_lastlevel.json) where that lies higher.
b, what the fits returned, per library (results/p2_e16_failures.json).
c, at the step-isotherm levels where the success rule was met, the share where the same method did not also
   return it on data from the other law, L2 (E16 rule c).
d, smaller over larger singular value of the standardised pair {q, q*} on exact data (results/p2_e5_conditioning.json).

    P2_FIG_TARGET=rsc python fig_p2_library.py
"""
import json

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import p2_figstyle as S  # noqa: E402

SUM, FAILS, E5 = "results/p2_e16_summary.json", "results/p2_e16_failures.json", "results/p2_e5_conditioning.json"
LAST = "results/p2_e17_lastlevel.json"
LIB = {"full": ("eight terms (main test)", "o", S.OI["blue"]), "lin5": ("five terms", "s", S.OI["orange"]),
       "pair": ("only the two true terms", "^", S.OI["dark"])}
KIND = (("ok", "right terms, ratio within 10 %", S.OI["blue"]), ("misses", "true term missing", S.OI["orange"]),
        ("adds", "extra terms added", S.OI["sky"]), ("only the pair", "right terms, wrong ratio", S.OI["dark"]))
PE = {0.2: ("Pe ≈ 470", "-"), 1.0: ("Pe ≈ 94", "--"), 5.0: ("Pe ≈ 19", ":")}
ISO = {"langmuir": ("Langmuir", "o", S.OI["dark"]), "step": ("step", "s", S.ROLE["muted"])}


def main():
    S.apply()
    fig, ax = plt.subplots(2, 2, figsize=(S.W2, 128 * S.MM), layout="constrained")
    (a, b), (c, d) = ax
    summ, fails = json.load(open(SUM, encoding="utf-8")), json.load(open(FAILS, encoding="utf-8"))
    last = json.load(open(LAST, encoding="utf-8"))["slices"]
    x = np.array([1.3, 3.05])
    a.fill_between(x, x - .25, x + .25, color=S.OI["light"], lw=0, zorder=0)
    a.plot(x, x, color=S.OI["grey"], lw=.6, zorder=1)
    for lib, (lab, mk, col) in LIB.items():
        pts, top = [], []
        for k, v in summ["slices"].items():
            if k.startswith("sigma=0.0|") or not v["da_ident"] or not v[lib]["da"]:
                continue
            (top if v[lib]["da"] == ">1000" else pts).append((np.log10(v["da_ident"]),
                                                            3.22 if v[lib]["da"] == ">1000" else np.log10(v[lib]["da"])))
            up = None if lib == "pair" else last[k]["selected" if lib == "full" else "lin5"]["last_crossing"]
            if up and v[lib]["da"] != ">1000" and up > v[lib]["da"]:
                a.plot([np.log10(v["da_ident"])] * 2, [np.log10(v[lib]["da"]), np.log10(up)], color=col, lw=.5, alpha=.55, zorder=1)
        n = len(pts) + len(top)
        a.plot(*np.array(pts).T, mk, ms=3, mfc="none", mew=.7, color=col, label=f"{lab} ({n})")
        if top:
            a.plot(*np.array(top).T, mk, ms=3, color=col, mew=.7)
    a.axhline(3.1, color=S.OI["grey"], lw=.5, ls=":")
    a.set(xlim=(1.45, 3.05), ylim=(-1.15, 3.4), xlabel="log$_{10}$ Da where k stops being identifiable",
          ylabel="log$_{10}$ Da where discovery fails")
    a.text(1.48, 3.16, "> 1,000", fontsize=S.SMALL_PT, va="bottom")
    fig.legend(*a.get_legend_handles_labels(), loc="outside upper left", ncol=3, title=None)

    y = np.arange(3)[::-1]
    left = np.zeros(3)
    for key, lab, col in KIND:
        w = np.array([fails["tally"][lib]["all"]["percent"].get(key, 0) for lib in LIB])
        b.barh(y, w, left=left, height=.58, color=col, edgecolor="white", lw=.5, label=lab)
        left += w
    b.set_yticks(y, ["eight\nterms", "five\nterms", "two\nterms"])
    b.set(xlim=(0, 100), xlabel="fits (%)", ylim=(-.5, 3.35))
    b.legend(ncol=2, loc="upper left", handlelength=1, columnspacing=1)

    for i, lib in zip(y, LIB):
        q = summ["headline"][f"c_specificity_{lib}"]
        p = 100 * q["informative"] / q["successful"]
        c.barh(i, p, height=.58, color=LIB[lib][2])
        c.text(p + 1.5, i, f"{q['informative']} of {q['successful']}", va="center", fontsize=S.SMALL_PT)
    c.axvline(200 / 3, color=S.OI["grey"], lw=.7, ls="--")
    c.set_yticks(y, ["eight\nterms", "five\nterms", "two\nterms"])
    c.set(xlim=(0, 122), xlabel="levels where the success is informative (%)")
    c.set_xticks((0, 25, 50, 75, 100))

    cells = json.load(open(E5, encoding="utf-8"))["cells"]
    for iso, (ilab, mk, col) in ISO.items():
        for pe, (plab, ls) in PE.items():
            rows = sorted((v["Da"], v["q_qstar_min_over_max_sv"]) for v in cells.values()
                          if v["iso"] == iso and abs(v["pe_mult"] - pe) < 1e-9)
            u, w = np.array(rows).T
            d.plot(np.log10(u), w, ls=ls, marker=mk, ms=2.4, color=col, label=f"{ilab}, {plab}")
    d.set_yscale("log")
    d.set(xlabel="log$_{10}$ Da", ylabel="smaller / larger singular value\nof the pair {q, q*}")
    d.legend(loc="lower left")
    for axis, s in zip((a, b, c, d), "abcd"):
        S.letter(axis, s)
    return fig


if __name__ == "__main__":
    for p in S.save(main(), "paper2/fig_p2_library", inputs=[SUM, FAILS, E5, LAST]):
        print("wrote", p)
