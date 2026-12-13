"""Paper 2 (Digital Discovery version), figure: the ground-truth column solution itself.

Rows: the Langmuir sorbent and the MOF-303-like step isotherm, both at Pe ~94 (D_L x 1) and Da = 10.
Columns: gas concentration c/c_in, loading q/q_max and bed temperature T - T_in along the column (z/L), at
t/t_stoich = 0.25, 0.5, 0.75 and 1.0 (light to dark). Read from the stored fields data/p2/<cell>.npz
(regenerated from data/p2/manifest.json by p2_generate.py); t_stoich, c_in, q_max and T_in from the manifest.
Nothing is fitted or estimated here.

    P2_FIG_TARGET=rsc python fig_p2_solution.py   -> paper2_cs/figures/fig_p2_solution.{pdf,png,prov.json}
"""
import json

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import p2_figstyle as S  # noqa: E402

CELLS = (("langmuir_L1_pe1_da10", "Langmuir sorbent"), ("step_L1_pe1_da10", "MOF-303-like step isotherm"))
FRACS = (0.25, 0.5, 0.75, 1.0)
SHADES = ("#c6dbef", "#6baed6", "#2171b5", "#08306b")
MAN = "data/p2/manifest.json"


def cell_meta(man, name):
    cells = man["cells"] if isinstance(man.get("cells"), dict) else {c["name"]: c for c in man["cells"]}
    return cells[name]


def main():
    S.apply()
    man = json.load(open(MAN, encoding="utf-8"))
    fig, axs = plt.subplots(2, 3, figsize=(S.W2, 92 * S.MM), layout="constrained", sharex=True)
    inputs = [MAN]
    for i, (name, label) in enumerate(CELLS):
        meta = cell_meta(man, name)
        path = f"data/p2/{name}.npz"
        inputs.append(path)
        d = np.load(path)
        z, t = d["z"], d["t"]
        L = z[-1] + (z[1] - z[0]) / 2
        ts, c_in, q_max, T_in = meta["t_stoich_s"], meta["c_in"], meta["q_max"], meta["T_in"]
        for f, col in zip(FRACS, SHADES):
            j = int(np.argmin(np.abs(t - f * ts)))
            lab = f"t/t$_{{stoich}}$ = {f:g}"
            axs[i, 0].plot(z / L, d["c"][:, j] / c_in, color=col, label=lab)
            axs[i, 1].plot(z / L, d["q"][:, j] / q_max, color=col)
            axs[i, 2].plot(z / L, d["T"][:, j] - T_in, color=col)
        axs[i, 0].set_ylabel(f"{label}\nc / c$_{{in}}$")
        axs[i, 1].set_ylabel("q / q$_{max}$")
        axs[i, 2].set_ylabel("T − T$_{in}$ (K)")
        for k in range(3):
            S.letter(axs[i, k], "abcdef"[3 * i + k])
    for k in range(3):
        axs[1, k].set_xlabel("position along the column, z / L")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncol=4, fontsize=S.SMALL_PT)
    return fig, inputs


if __name__ == "__main__":
    fig, inputs = main()
    for p in S.save(fig, "paper2/fig_p2_solution", inputs=inputs):
        print("wrote", p)
