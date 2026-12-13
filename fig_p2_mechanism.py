"""Paper 2 (Digital Discovery version), figure: why discovery fails first. Drawn from results files only.

a, the conditioning of the law's two terms: the smaller over the larger singular value of the standardised pair
   {q, q*_meas} on the exact data, against Da, for both isotherms and the three Peclet numbers
   (results/p2_e5_conditioning.json, post hoc analysis E5).

    P2_FIG_TARGET=rsc python fig_p2_mechanism.py
"""
import json

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import p2_figstyle as S  # noqa: E402

E5 = "results/p2_e5_conditioning.json"
FD = "results/p2_figdata.json"
PE = {0.2: ("Pe ≈ 470", "-"), 1.0: ("Pe ≈ 94", "--"), 5.0: ("Pe ≈ 19", ":")}
ISO = {"langmuir": ("Langmuir", "o", S.OI["dark"]), "step": ("step", "s", S.ROLE["muted"])}
EPS = ("0.0", "0.005", "0.02", "0.05")


def main():
    S.apply()
    fig, a = plt.subplots(figsize=(S.W1, 62 * S.MM), layout="constrained")
    cells = json.load(open(E5, encoding="utf-8"))["cells"]
    for iso, (ilab, mk, col) in ISO.items():
        for pe, (plab, ls) in PE.items():
            rows = sorted((v["Da"], v["q_qstar_min_over_max_sv"]) for v in cells.values()
                          if v["iso"] == iso and abs(v["pe_mult"] - pe) < 1e-9)
            x, y = np.array(rows).T
            a.plot(np.log10(x), y, ls=ls, marker=mk, ms=2.4, color=col, label=f"{ilab}, {plab}")
    a.set_yscale("log")
    a.set_xlabel("log$_{10}$ Da")
    a.set_ylabel("smaller / larger singular value\nof the pair {q, q*}")
    a.legend(fontsize=S.SMALL_PT, ncol=1, loc="lower left")
    return fig


if __name__ == "__main__":
    for p in S.save(main(), "paper2/fig_p2_mechanism", inputs=[E5]):
        print("wrote", p)
