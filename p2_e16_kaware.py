"""E16 read with the pre-registered k-aware rule (amendment A1.6): success also needs the fitted k = -coef(q) within a
factor of two of the truth. Post hoc, written 2027-01-02 after E16's outcome was read and an independent reader asked for
it. No fit is rerun: same rows, slices, selection (replicates 0-14), estimation (15-59) and boundary code as
p2_e16_summary.py, whose published boundaries are reproduced first (the script stops if one differs). Reads
results/e16_rows (unpack results/e16_rows.tar.xz), results/p2_e16_summary.json, results/p2_verdicts.json; writes
results/p2_e16_kaware.json.

    python p2_e16_kaware.py
"""
import collections
import itertools
import json
import warnings

import numpy as np

import p2_e15_equilibrium as E
from p2.io_utils import write_atomic
from p2_e16_summary import EST, INF, SEL, crossing, pick

warnings.filterwarnings("ignore", category=FutureWarning)
ARMS = ("lin5", "pair")


def main():
    man = E.cells()
    by = {(c["iso"], c["pe_mult"], c["Da"]): n for n, c in man.items() if c["law"] == "L1"}
    das = sorted({k[2] for k in by})
    ident = json.load(open("results/p2_verdicts.json"))["H2b"]
    published = json.load(open("results/p2_e16_summary.json"))["slices"]
    hit = {}                                                # (slice, Da, replicate, arm, method) -> (ratio, ratio and k)
    for (iso, pe, da), n in by.items():
        k = man[n]["k_LDF"]
        for key, r in json.load(open(f"results/e16_rows/{n}.json"))["rows"].items():
            s, e, rep, arm, m = (key + "||||").split("|", 4)
            if arm in ARMS:
                ok = bool(r["success"])
                hit[iso, pe, float(s), float(e), da, int(rep), arm, m.strip("|")] = (
                    ok, ok and k / 2 <= -r["coef"].get("q", 0.0) <= 2 * k)
    out = {"_what": " ".join(__doc__.split("\n\n")[0].split())}
    for arm, (i, rule) in itertools.product(ARMS, enumerate(("ratio", "ratio_and_k"))):
        words, gaps, cells, by_da = collections.Counter(), [], collections.defaultdict(list), collections.Counter()
        slices = {}
        for iso, pe, s, e in itertools.product(("langmuir", "step"), (0.2, 1.0, 5.0), E.SIGMAS[1:], E.EPSS):
            f = lambda m, reps: {da: [hit[iso, pe, s, e, da, r, arm, m][i] for r in reps] for da in das}
            m = pick({m: f(m, SEL) for m in E.METHODS})
            est = f(m, EST)
            d, key = crossing(est), f"sigma={s}|eps={e}|{iso}|pe={pe}"
            a = ident[key]["da_ident"]
            if not i:
                old = published[key][arm]["da"]
                assert (d == INF and old == ">1000") or d == old or abs(d / old - 1) < 1e-9, (key, d, old)
            for da in das:
                by_da[str(da)] += sum(est[da])
            slices[key] = {"method": m, "da": ">1000" if d == INF else d}
            if d is None or a is None:
                words["no boundary"] += 1
                continue
            g = float(np.log10((1000 if d == INF else d) / a))   # ">1000": a lower bound of the gap
            gaps.append(g)
            cells[f"sigma={s}|eps={e}"].append(g)
            words["before" if g <= -.25 else "after" if g >= .25 else "with"] += 1
        out[f"{arm}|{rule}"] = {"against_identifiability": dict(words), "n": len(gaps),
                                "gap_min_med_max": [float(x) for x in np.quantile(gaps, (0, .5, 1))],
                                "gap_median_by_cell": {c: {"n": len(v), "median": float(np.median(v))} for c, v in cells.items()},
                                "successes_by_da_of_3240": dict(by_da), "slices": slices}
    # the fits that E16 counted (its own method in each slice): how many of the ratio successes also have k right
    tally = {arm: {str(da): [0, 0] for da in das} for arm in ARMS}
    for key, v in published.items():
        s, e, iso, pe = key.split("|")
        s, e, pe = float(s[6:]), float(e[4:]), float(pe[3:])
        for arm, da, r in itertools.product(ARMS, das, EST if s else ()):
            a = hit[iso, pe, s, e, da, r, arm, v[arm]["method"]]
            tally[arm][str(da)][0] += a[0]
            tally[arm][str(da)][1] += a[1]
    out["ratio_successes_and_with_k"] = tally
    write_atomic(out, "results/p2_e16_kaware.json")
    for k, v in out.items():
        if "|" in k:
            print(k, v["against_identifiability"], [round(x, 2) for x in v["gap_min_med_max"]], {c: (x["n"], round(x["median"], 2)) for c, x in v["gap_median_by_cell"].items()})
    print(json.dumps(tally))


if __name__ == "__main__":
    main()
