"""How discovery fails with each library, and an independent recomputation of E16's boundaries (post hoc, descriptive;
written 2026-12-29 after E16's outcome was read). No fit is rerun: the stored terms are tallied for the method E16 chose
in each slice, on the estimation replicates of the 72 slices with noise. A failed fit "misses" a true term, "adds" terms
to both true ones, or returns "only the pair" with a ratio or sign outside the success rule. The boundaries are refitted
with scipy's minimiser (not p2.analysis). Reads results/p2_o1.json, results/e16_rows, results/p2_e16_summary.json;
writes results/p2_e16_failures.json.

    python p2_e16_failures.py
"""
import collections
import json
import math

import numpy as np
from scipy.optimize import minimize

import p2_e15_equilibrium as E
from p2.io_utils import write_atomic

TRUE = {"q", "qstar"}
EST = range(E.N_SEL, E.N_REP)


def kind(row):
    if "error" in row:
        return "error"
    if row["success"]:
        return "ok"
    s = set(row["support"]) if "support" in row else {t for t, v in row.get("coef", {}).items() if v}
    return "only the pair" if s == TRUE else "adds" if TRUE < s else "misses"


def refit(x, y):
    b = minimize(lambda b: np.sum(np.logaddexp(0, (b[0] + b[1] * x) * (1 - 2 * y))), [0, -1], method="BFGS").x
    return -b[0] / b[1] if b[1] < 0 else None


def main():
    by = {(c["iso"], c["law"], c["pe_mult"], c["Da"]): n for n, c in E.cells().items()}
    das = sorted({k[3] for k in by})
    full = json.load(open("results/p2_o1.json"))["rows"]
    rows = {n: json.load(open(f"results/e16_rows/{n}.json"))["rows"] for k, n in by.items() if k[1] == "L1"}
    slices = json.load(open("results/p2_e16_summary.json"))["slices"]
    tally, words, gaps, diff = {}, {}, {}, []
    for arm in ("full", "lin5", "pair"):
        c, w, g = {t: collections.Counter() for t in ("all", "exact isotherm", "isotherm error")}, collections.Counter(), []
        for key, v in slices.items():
            s, e, iso, pe = key.split("|")
            s, e, pe = float(s[6:]), float(e[4:]), float(pe[3:])
            if s == 0:
                continue
            m, x, y = v[arm]["method"], [], []
            for da in das:
                n = by[iso, "L1", pe, da]
                for r in EST:
                    row = full[f"{n}|{s}|{e}|{r}|{m}"] if arm == "full" else rows[n][f"{s}|{e}|{r}|{arm}|{m}"]
                    k = kind(row)
                    c["all"][k] += 1
                    c["isotherm error" if e else "exact isotherm"][k] += 1
                    x.append(math.log10(da))
                    y.append(float(row["success"]))
            d, i = v[arm]["da"], v["da_ident"]
            if d is None or i is None:
                w["no boundary"] += 1
                continue
            if d == ">1000":                               # success at every level: at least the top of the range
                w["after" if math.log10(1000 / i) >= .25 else "with or after"] += 1
                continue
            diff.append(abs(refit(np.array(x), np.array(y)) - math.log10(d)))
            gap = math.log10(d / i)
            g.append(gap)
            w["before" if gap <= -.25 else "after" if gap >= .25 else "with"] += 1
        tally[arm] = {t: {"n": sum(q.values()), "percent": {a: 100 * b / sum(q.values()) for a, b in q.items()}}
                      for t, q in c.items()}
        words[arm], gaps[arm] = dict(w), {"n": len(g), "min_med_max": [float(q) for q in np.quantile(g, (0, .5, 1))]}
    out = {"_what": __doc__.splitlines()[0], "tally": tally, "against_identifiability": words, "gap_decades": gaps,
           "independent_refit": {"n": len(diff), "max_abs_diff_decade": float(max(diff))}}
    write_atomic(out, "results/p2_e16_failures.json")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
