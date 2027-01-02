"""E17 (EXPLORATORY_P2.md): the boundaries of the main test and of the library tests read as the last level, and the last
crossing, of at least 50 % success, beside the registered falling-logistic boundary. Post hoc; no fit is rerun. Reads
results/p2_o1.json, p2_extra_m5.json (errors-in-variables), p2_extra_m7.json (symbolic regression), p2_extra_o1ident.json, p2_verdicts.json, p2_e16_summary.json and results/e16_rows
(unpack results/e16_rows.tar.xz); writes results/p2_e17_lastlevel.json. Stops if a published boundary is not reproduced.

    python p2_e17_lastlevel.py
"""
import collections
import itertools
import json
import warnings

import numpy as np

import p2_e15_equilibrium as E
from p2.io_utils import write_atomic
from p2_e16_summary import EST, SEL, crossing, pick

warnings.filterwarnings("ignore")
INF = float("inf")


def last_level(f):
    hit = [d for d, v in f.items() if np.mean(v) >= 0.5]
    return max(hit) if hit else None


def last_crossing(f):
    """Da at which success, linear in log10 Da after the last level with at least 50 %, falls to 50 %; inf at the top."""
    d, das = last_level(f), sorted(f)
    if d is None:
        return None
    if d == das[-1]:
        return INF
    n = das[das.index(d) + 1]
    a, b = np.mean(f[d]), np.mean(f[n])
    return float(10 ** (np.log10(d) + (a - 0.5) / (a - b) * np.log10(n / d)))


def gap(d, i):
    return None if not d or not i else INF if d == INF else float(np.log10(d / i))


def head(g):
    g = [x for x in g if x is not None]
    w = collections.Counter("before" if x <= -.25 else "after" if x >= .25 else "with" for x in g)
    return {"n": len(g), "words": dict(w), "min_med_max": [float(np.min(g)), float(np.median(g)), float(np.max(g))] if g else None}


def main():
    load = lambda n: json.load(open(f"results/{n}", encoding="utf-8"))
    man = E.cells()
    by = {(c["iso"], c["pe_mult"], c["Da"]): n for n, c in man.items() if c["law"] == "L1"}
    das = sorted({k[2] for k in by})
    o1, m5, m7, idr = load("p2_o1.json")["rows"], load("p2_extra_m5.json")["rows"], load("p2_extra_m7.json")["rows"], load("p2_extra_o1ident.json")["rows"]
    V, K = load("p2_verdicts.json")["H2b"], load("p2_e16_summary.json")["slices"]
    e16 = {n: load(f"e16_rows/{n}.json")["rows"] for n in by.values()}
    out = {}
    for iso, pe, s, e in itertools.product(("langmuir", "step"), (0.2, 1.0, 5.0), E.SIGMAS, E.EPSS):
        key = f"sigma={s}|eps={e}|{iso}|pe={pe}"
        cell = lambda da: f"{by[iso, pe, da]}|{s}|{e}"
        full = lambda m, reps: {d: [bool(o1[f"{cell(d)}|{r}|{m}"]["success"]) for r in reps] for d in das}
        ident = {d: [bool(idr[f"{cell(d)}|{r}|profile|o1"]["success"]) for r in EST] for d in das}
        rec = {"da_ident": V[key]["da_ident"], "ident_last_crossing": last_crossing(ident), "ident_last_level": last_level(ident),
               "fitted": V[key]["da_disc"], "fitted_gap": V[key]["gap_decades"], "method": V[key]["best_method"]}
        every = {m: full(m, EST) for m in E.METHODS}
        if f"{cell(1.0)}|15|m7|strong" in m7:
            every["m7|strong"] = {d: [bool(m7[f"{cell(d)}|{r}|m7|strong"]["success"]) for r in EST] for d in das}
        every["eiv"] = {d: [bool(m5[f"{cell(d)}|{r}|eiv_best_subset|strong"]["success"]) for r in EST] for d in das}
        f = every[V[key]["best_method"]]
        new = crossing(f, corrected=False)
        assert (new is None) == (rec["fitted"] is None) and (new is None or abs(new / rec["fitted"] - 1) < 1e-6), (key, new, rec["fitted"])
        rec["selected"] = {"fraction": {str(d): float(np.mean(f[d])) for d in das}, "last_level": last_level(f), "last_crossing": last_crossing(f),
                           "band": bool(np.mean(f[das[0]]) < .5 and last_level(f))}
        lv = {m: last_crossing(g) for m, g in every.items()}
        best = max((m for m in lv if lv[m]), key=lambda m: (lv[m], sum(map(sum, every[m].values()))), default=None)
        rec["any"] = {"method": best, "last_level": last_level(every[best]) if best else None, "last_crossing": lv[best] if best else None}
        rec["eiv"] = {"fraction": {str(d): float(np.mean(every["eiv"][d])) for d in das}, "last_level": last_level(every["eiv"]), "last_crossing": lv["eiv"]}
        rec["ran_m7"] = "m7|strong" in every
        arm = lambda a, m, reps, k=False: {d: [bool((x := e16[by[iso, pe, d]].get(f"{s}|{e}|{r}|{a}|{m}", {})).get("success", False)) and
                                              (not k or man[by[iso, pe, d]]["k_LDF"] / 2 <= -x["coef"].get("q", 0.) <= 2 * man[by[iso, pe, d]]["k_LDF"])
                                              for r in reps] for d in das}
        m = K[key]["lin5"]["method"]
        g = arm("lin5", m, EST)
        new, old = crossing(g), K[key]["lin5"]["da"]
        assert new == old or (new == INF and old == ">1000") or abs(new / old - 1) < 1e-6, (key, new, old)
        allm = {x: arm("lin5", x, EST) for x in E.METHODS}
        lv = {x: last_crossing(h) for x, h in allm.items()}
        rec["lin5"] = {"fitted": old, "method": m, "last_level": last_level(g), "last_crossing": last_crossing(g),
                       "band": bool(np.mean(g[das[0]]) < .5 and last_level(g)), "any_last_crossing": max((v for v in lv.values() if v), default=None)}
        mk = pick({x: arm("pair", x, SEL, True) for x in E.METHODS})
        h = arm("pair", mk, EST, True)
        rec["pair_k"] = {"method": mk, "last_level": last_level(h), "last_crossing": last_crossing(h),
                         "successes": int(sum(map(sum, h.values()))), "identifiable": int(sum(map(sum, ident.values())))}
        out[key] = rec
    noisy = {k: v for k, v in out.items() if not k.startswith("sigma=0.0|")}
    ver = {k: v for k, v in out.items() if v["fitted_gap"] is not None}
    H = {}
    for tag, pool in (("37 verdict slices", ver), ("72 noisy slices", noisy), ("90 inexact slices", {k: v for k, v in out.items() if not k.startswith("sigma=0.0|eps=0.0|")})):
        H[tag] = {"fitted": head([v["fitted_gap"] for v in pool.values()])}
        for who in ("selected", "any"):
            for how in ("last_level", "last_crossing"):
                H[tag][f"{who}|{how}"] = head([gap(v[who][how], v["da_ident"]) for v in pool.values()])
        H[tag]["any|last_crossing, identifiability read the same way"] = head([gap(v["any"]["last_crossing"], v["ident_last_crossing"]) if v["ident_last_crossing"] != INF else None for v in pool.values()])
        H[tag]["any|last_level, identifiability by its last level"] = head([gap(v["any"]["last_level"], v["ident_last_level"]) for v in pool.values()])
        H[tag]["bands among slices with success"] = [sum(v["selected"]["band"] for v in pool.values()), sum(v["selected"]["last_level"] is not None for v in pool.values())]
    H["any method, by method, 37"] = dict(collections.Counter(v["any"]["method"] for v in ver.values()))
    H["37: last-level gap of any method smaller than 1.6"] = sum((gap(v["any"]["last_level"], v["da_ident"]) or -INF) > -1.6 for v in ver.values())
    H["37: any method, both limits as last levels, steps of the grid between them"] = {str(a): b for a, b in sorted(collections.Counter(das.index(v["ident_last_level"]) - das.index(v["any"]["last_level"]) for v in ver.values() if v["any"]["last_level"]).items())}
    H["37: no method reaches 50 % at any level"] = [k for k, v in ver.items() if v["any"]["last_level"] is None]
    L = {"n_fitted": sum(v["lin5"]["fitted"] is not None for v in noisy.values()), "n_last": sum(v["lin5"]["last_level"] is not None for v in noisy.values()),
         "bands": sum(v["lin5"]["band"] for v in noisy.values()), "bands_fitted": sum(v["lin5"]["band"] and v["lin5"]["fitted"] is not None for v in noisy.values())}
    fin = lambda x: x if x != ">1000" else INF
    for how in ("fitted", "last_level", "last_crossing", "any_last_crossing"):
        L[how] = {"all": head([gap(fin(v["lin5"][how]), v["da_ident"]) for v in noisy.values()])}
        for s, e in itertools.product(E.SIGMAS[1:], E.EPSS):
            vs = [v for k, v in noisy.items() if k.startswith(f"sigma={s}|eps={e}|")]
            da = [fin(v["lin5"][how]) for v in vs if v["lin5"][how]]
            L[how][f"sigma={s}|eps={e}"] = {**head([gap(fin(v["lin5"][how]), v["da_ident"]) for v in vs]), "da": [min(da), max(da)] if da else None}
    rise = [(k, np.log10(v["lin5"]["last_crossing"] / v["selected"]["last_crossing"])) for k, v in noisy.items()
            if v["lin5"]["last_crossing"] and v["selected"]["last_crossing"] and INF not in (v["lin5"]["last_crossing"], v["selected"]["last_crossing"])]
    L["rise over eight terms, last crossing"] = {"n": len(rise), "min_med_max": [float(x) for x in np.quantile([r for _, r in rise], (0, .5, 1))], "n_up": sum(r > 0 for _, r in rise),
                                                 "n_eight": sum(v["selected"]["last_level"] is not None for v in noisy.values())}
    cost = [float(np.log10(noisy[k.replace("eps=0.02", "eps=0.0")]["lin5"]["last_crossing"] / v["lin5"]["last_crossing"])) for k, v in noisy.items()
            if k.startswith("sigma=0.005|eps=0.02|") and v["lin5"]["last_crossing"]]
    L["cost of 2 % isotherm error at 0.5 % noise, last crossing"] = [min(cost), float(np.median(cost)), max(cost)]
    H["five terms, 72 noisy slices"] = L
    steps = collections.Counter(das.index(v["ident_last_level"]) - das.index(v["pair_k"]["last_level"]) for v in noisy.values())
    H["two terms with k, levels below identifiability"] = {str(a): b for a, b in sorted(steps.items())}
    H["two terms with k, fewer/equal/more successes than identifiable"] = [sum(v["pair_k"]["successes"] < v["pair_k"]["identifiable"] for v in noisy.values()),
        sum(v["pair_k"]["successes"] == v["pair_k"]["identifiable"] for v in noisy.values()), sum(v["pair_k"]["successes"] > v["pair_k"]["identifiable"] for v in noisy.values())]
    span = lambda x: [float(np.min(x)), float(np.median(x)), float(np.max(x))]
    both = lambda who, arm: {k: float(np.log10(v["lin5"][arm] / v[who]["last_crossing"])) for k, v in noisy.items()
                             if v["lin5"][arm] and v[who]["last_crossing"] and INF not in (v["lin5"][arm], v[who]["last_crossing"])}
    ra, rb = both("selected", "last_crossing"), both("any", "any_last_crossing")
    L["rise, last crossing, where the fitted boundary exists for both"] = {"n": sum(noisy[k]["fitted"] is not None for k in ra), "min_med_max": span([x for k, x in ra.items() if noisy[k]["fitted"] is not None])}
    L["rise, last crossing, at least 0.25 decade"] = sum(x >= .25 for x in ra.values())
    L["rise, best method of each library chosen afterwards"] = {"n": len(rb), "n_up": sum(x > 0 for x in rb.values()), "median": float(np.median(list(rb.values())))}
    H["eight terms, last crossing more than 0.25 decade above the fitted boundary, 72"] = [
        sum(np.log10(v["selected"]["last_crossing"] / v["fitted"]) > .25 for v in noisy.values() if v["fitted"] and v["selected"]["last_crossing"]),
        sum(bool(v["fitted"] and v["selected"]["last_crossing"]) for v in noisy.values())]
    H["eight terms, noisy slices where any method reaches 50 % at Da >= 10"] = sum((v["any"]["last_level"] or 0) > 9.9 for v in noisy.values())
    H["eight terms, highest last level and last crossing of any method, 72"] = [max(v["any"]["last_level"] or 0 for v in noisy.values()), max(v["any"]["last_crossing"] or 0 for v in noisy.values())]
    H["errors-in-variables, all 96 slices: where at least half succeed"] = {k: {d: x for d, x in v["eiv"]["fraction"].items() if x >= .5} for k, v in out.items() if v["eiv"]["last_level"]}
    def below(pool, who, fit):
        b = [np.log10(v[who]["last_level"] / fit(v)) for v in pool.values() if v[who]["band"] and fit(v) and fit(v) != INF]
        c = [np.log10(v[who]["last_crossing"] / fit(v)) for v in pool.values() if v[who]["band"] and fit(v) and fit(v) != INF]
        return {"bands with a fitted boundary": len(b), "last level above it": sum(x > 0 for x in b), "by more than 0.25 decade": sum(x > .25 for x in b), "last crossing above it": sum(x > 0 for x in c), "last level minus fitted": sorted(map(float, b))}
    H["bands, 37, selected"] = below(ver, "selected", lambda v: v["fitted"])
    H["bands, five terms, 72 noisy"] = below(noisy, "lin5", lambda v: fin(v["lin5"]["fitted"]))
    med = {}
    for s, e in itertools.product(E.SIGMAS[1:], E.EPSS):
        vs = [v for k, v in noisy.items() if k.startswith(f"sigma={s}|eps={e}|")]
        row = lambda g: [float(np.median(g)), len(g)] if (g := [-x for x in g if x is not None]) else None
        med[f"sigma={s}|eps={e}"] = {"eight fitted": row([v["fitted_gap"] for v in vs]), "eight last": row([gap(v["selected"]["last_crossing"], v["da_ident"]) for v in vs]),
                                     "eight any": row([gap(v["any"]["last_crossing"], v["da_ident"]) for v in vs]), "five fitted": row([gap(fin(v["lin5"]["fitted"]), v["da_ident"]) for v in vs]),
                                     "five last": row([gap(v["lin5"]["last_crossing"], v["da_ident"]) for v in vs]), "five any": row([gap(v["lin5"]["any_last_crossing"], v["da_ident"]) for v in vs])}
    H["median gap by noise and isotherm error [decades, slices]"] = med
    e15 = load("p2_e15_summary.json")["slices"]
    g15 = {k: gap(last_crossing({float(d): [f] for d, f in v["eq"]["fraction"].items()}), v["da_ident"]) for k, v in e15.items() if not k.startswith("sigma=0.0|eps=0.0|")}
    H["E15, 90 inexact slices, last crossing"] = head(list(g15.values()))
    clean = lambda x: ({k: clean(v) for k, v in x.items()} if isinstance(x, dict) else [clean(v) for v in x] if isinstance(x, list) else ">1000" if x == INF else x.item() if isinstance(x, np.generic) else x)
    write_atomic({"_what": " ".join(__doc__.split("\n\n")[0].split()), "headline": clean(H), "slices": clean(out)}, "results/p2_e17_lastlevel.json")
    print(json.dumps(clean(H), indent=1))


if __name__ == "__main__":
    main()
