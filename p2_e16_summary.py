"""E16's declared reading (EXPLORATORY_P2.md): boundaries per library, the split of the gap, specificity on law L2
and the adequacy check. Reads results/e16_rows, results/p2_o1.json, results/p2_extra_l2.json, results/p2_verdicts.json;
writes results/p2_e16_summary.json. Written before the run ended, without looking at its rows.

    python p2_e16_summary.py
"""
import collections
import itertools
import json
import warnings

import numpy as np

import p2_e15_equilibrium as E
from p2.analysis import boundary, select_best
from p2.io_utils import write_atomic

warnings.filterwarnings("ignore", category=FutureWarning)
SEL, EST = range(E.N_SEL), range(E.N_SEL, E.N_REP)
INF = float("inf")
GATE, USEFUL = 1.10, 0.80


def crossing(f, corrected=True):
    """50 % crossing; with the declared correction, inf when success is at least 50 % at every level."""
    if corrected and all(np.mean(v) >= 0.5 for v in f.values()):
        return INF
    return boundary(f, n_boot=0)[0]


def pick(by_method):
    pts = {m: crossing(f) for m, f in by_method.items()}
    pts = {m: v for m, v in pts.items() if v is not None}
    mean = lambda m: np.mean([np.mean(v) for v in by_method[m].values()])
    return max(pts, key=lambda m: (pts[m], mean(m))) if pts else max(by_method, key=mean)


def main():
    man = E.cells()
    by = {(c["iso"], c["law"], c["pe_mult"], c["Da"]): n for n, c in man.items()}
    das = sorted({k[3] for k in by})
    rows = {n: json.load(open(f"{E.OUTDIR.replace('e15', 'e16')}/{n}.json"))["rows"] for n in man}
    errors = sum("error" in r for d in rows.values() for r in d.values())
    full = json.load(open("results/p2_o1.json"))["rows"]
    full2 = json.load(open("results/p2_extra_l2.json"))["rows"]
    base = json.load(open("results/p2_verdicts.json"))["H2b"]

    def hits(arm, iso, law, pe, s, e, m, reps):
        out = {}
        for da in das:
            n = by[iso, law, pe, da]
            if arm == "full" and law == "L1":
                out[da] = [bool(full[f"{n}|{s}|{e}|{r}|{m}"]["success"]) for r in reps]
            elif arm == "full":                           # support {q, qstar}: an upper bound on false LDF
                out[da] = [set(full2[f"{n}|{s}|{e}|{r}|{m}"]["support"]) == {"q", "qstar"} for r in reps]
            else:
                out[da] = [bool(rows[n].get(f"{s}|{e}|{r}|{arm}|{m}", {}).get("success", False)) for r in reps]
        return out

    slices = {}
    for iso, pe, s, e in itertools.product(("langmuir", "step"), (0.2, 1.0, 5.0), E.SIGMAS, E.EPSS):
        key = f"sigma={s}|eps={e}|{iso}|pe={pe}"
        rec = {"da_ident": base[key]["da_ident"]}
        arms = ("full", "lin5", "pair") + (("lin5+c*q", "lin5+q^2", "lin5+c^2") if pe == 1.0 else ())
        for arm in arms:
            sel = {m: hits(arm, iso, "L1", pe, s, e, m, SEL) for m in E.METHODS}
            m = pick(sel)
            f = hits(arm, iso, "L1", pe, s, e, m, EST)
            old = select_best(sel)
            hit = [d for d in das if np.mean(f[d]) >= 0.5]
            rec[arm] = {"method": m, "da": crossing(f), "fraction": {str(d): float(np.mean(v)) for d, v in f.items()},
                        "last_level_50": max(hit) if hit else None,
                        "uncorrected": {"method": old, "da": boundary(hits(arm, iso, "L1", pe, s, e, old, EST), n_boot=0)[0]}}
            if iso == "step" and arm in ("full", "lin5", "pair"):
                rec[arm]["false_ldf_L2"] = {str(d): float(np.mean(v))
                                            for d, v in hits(arm, iso, "L2", pe, s, e, m, EST).items()}
        # rule (d): the adequacy check, for the best weak method of lin5
        mw = pick({m: hits("lin5", iso, "L1", pe, s, e, m, SEL) for m in E.METHODS if m.endswith("weak")})
        ad = {"method": mw, "accepted_L1": {}, "rejected_L2": {}, "ratio_L1": {}, "ratio_L2": {}, "n_L1": {}, "n_L2": {}}
        for law, tag in (("L1", "accepted_L1"), ("L2", "rejected_L2")):
            if (iso, law, pe, das[0]) not in by:
                continue
            for d in das:
                rr = [rows[by[iso, law, pe, d]].get(f"{s}|{e}|{r}|lin5|{mw}", {}) for r in EST]
                q = [x["adequacy"] for x in rr if x.get("success") and "adequacy" in x]
                ad["ratio_" + law][str(d)], ad["n_" + law][str(d)] = q, len(q)
                ok = [x <= GATE for x in q] if law == "L1" else [x > GATE for x in q]
                ad[tag][str(d)] = float(np.mean(ok)) if ok else None
        rec["adequacy"] = ad
        slices[key] = rec
    parts = {k: dict(zip(("s", "e", "iso", "pe"), (float(k.split("|")[0][6:]), float(k.split("|")[1][4:]),
                                                      k.split("|")[2], float(k.split("|")[3][3:])))) for k in slices}
    lg = lambda a, b: float(np.log10(a / b)) if a and b and np.isfinite(a) and np.isfinite(b) else None
    noisy = {k: v for k, v in slices.items() if parts[k]["s"] > 0}
    head = {"errors": errors}
    for tag, pes in (("new_pe", (0.2, 5.0)), ("all_pe", (0.2, 1.0, 5.0))):
        g = [lg(v["lin5"]["da"], v["full"]["da"]) for k, v in noisy.items() if parts[k]["pe"] in pes]
        g = [x for x in g if x is not None]
        head["a_" + tag] = {"n_both": len(g), "share_ge_0.25": float(np.mean([x >= .25 for x in g])) if g else None,
                            "min_med_max": [float(x) for x in np.quantile(g, (0, .5, 1))] if g else None}
    head["n_boundary_noisy"] = {a: sum(v[a]["da"] is not None for v in noisy.values()) for a in ("full", "lin5", "pair")}
    split = {}
    for s, e in itertools.product(E.SIGMAS[1:], E.EPSS):
        vs = [v for k, v in noisy.items() if (parts[k]["s"], parts[k]["e"]) == (s, e)]
        cell = {}
        for name, a, b in (("ident-pair", "ident", "pair"), ("pair-lin5", "pair", "lin5"), ("lin5-full", "lin5", "full"),
                           ("ident-lin5", "ident", "lin5"), ("ident-full", "ident", "full")):
            get = lambda v, x: v["da_ident"] if x == "ident" else v[x]["da"]
            d = [lg(get(v, a), get(v, b)) for v in vs]
            d = [x for x in d if x is not None]
            cell[name] = {"n": len(d), "median": float(np.median(d)) if d else None}
        split[f"sigma={s}|eps={e}"] = cell
    head["b_split"] = split
    for arm in ("full", "lin5", "pair"):
        c = collections.Counter()
        for k, v in noisy.items():
            for d, fl in v[arm].get("false_ldf_L2", {}).items():
                if v[arm]["fraction"][d] >= 0.5:
                    c["successful"] += 1
                    c["informative"] += fl <= 0.10
        head[f"c_specificity_{arm}"] = dict(c)
    acc = collections.defaultdict(list)
    for k, v in noisy.items():
        for d, fr in v["lin5"]["fraction"].items():
            if fr >= 0.5:
                acc["L1"] += v["adequacy"]["ratio_L1"].get(d, [])
                acc["L2"] += v["adequacy"]["ratio_L2"].get(d, [])
    a1 = float(np.mean([x <= GATE for x in acc["L1"]])) if acc["L1"] else None
    r2 = float(np.mean([x > GATE for x in acc["L2"]])) if acc["L2"] else None
    head["d_adequacy"] = {"n_true_laws": len(acc["L1"]), "true_accepted": a1, "n_false_ldf": len(acc["L2"]),
                          "false_rejected": r2, "useful": bool(a1 is not None and r2 is not None and min(a1, r2) >= USEFUL)}
    clean = lambda x: ({k: clean(v) for k, v in x.items()} if isinstance(x, dict) else [clean(v) for v in x]
                       if isinstance(x, list) else ">1000" if x == INF else x)
    write_atomic({"_what": __doc__.splitlines()[0], "headline": clean(head), "slices": clean(slices)},
                 "results/p2_e16_summary.json")
    print(json.dumps(clean(head), indent=1))


if __name__ == "__main__":
    main()
