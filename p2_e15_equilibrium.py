"""E15 (post hoc, declared in EXPLORATORY_P2.md before running): an equilibrium-consistent library.

Every candidate term carries the driving force d = q*_meas(c, T) - q, so each candidate law has zero rate at the
measured equilibrium by construction. Observations, weak and strong forms, support selection, solvers and settings
are those of the grid (p2.run_o1, p2.methods), unchanged; only the library differs. Arms:
  eq    {d, d*c/c_in, d*q/q_max, d*(T - T_in)/T_in, d*d/q_max}; the LDF law is the single term d
  lin5  {1, c, q, T, qstar}: a free library of the same size (control: is a gain only due to fewer terms?)
Success: eq, support exactly {d} with a positive coefficient; lin5, the grid's own success_L1.
False LDF: the same eq fit on law L2 (rate falls across the step), where returning {d} alone is wrong.

    python p2_e15_equilibrium.py selftest | run [workers] | summary
"""
import itertools
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from p2 import run_o1 as R
from p2.analysis import boundary, select_best
from p2.features import derivative
from p2.io_utils import write_atomic
from p2.metric import success_L1
from p2.weak import weak_system

SIGMAS = (0.0, 0.005, 0.02, 0.05)
EPSS = (0.0, 0.005, 0.02, 0.05)
N_REP, N_SEL = 60, 15
FORMS = ("strong", "weak")
OUTDIR = "results/e15_rows"
SUMMARY = "results/p2_e15_summary.json"
TOL = 0.25


def lib_eq(c, q, T, qs, m):
    d = qs - q
    return {"d": d, "d*c": d * c / m["c_in"], "d*q": d * q / m["q_max"],
            "d*T": d * (T - m["T_in"]) / m["T_in"], "d*d": d * d / m["q_max"]}


def lib_lin5(c, q, T, qs, m):
    return {"1": np.ones_like(c), "c": c, "q": q, "T": T, "qstar": qs}


LIBS = {"eq": lib_eq, "lin5": lib_lin5}


_WEIGHTS = {}


def _weak_weights(t, support):
    """The two linear maps of p2.weak.weak_system, read off by feeding it unit vectors: rows of q and of a column."""
    key = (support, len(t), float(t[0]), float(t[-1]))
    if key not in _WEIGHTS:
        I = np.eye(len(t))
        cols, bs = zip(*(weak_system({"x": I[i]}, I[i], t, support=support) for i in range(len(t))))
        _WEIGHTS[key] = (np.array([c["x"] for c in cols]).T, np.array(bs).T)
    return _WEIGHTS[key]


def weak_fast(F, q, t, support):
    G, B = _weak_weights(t, support)
    return {k: G @ v for k, v in F.items()}, B @ q


_DRAWS = {}


def _draw_counts(n, m, n_models, seed):
    """How often each row is drawn, per bootstrap model: the draws depend only on these four numbers."""
    key = (n, m, n_models, seed)
    if key not in _DRAWS:
        rng = np.random.default_rng(seed)
        _DRAWS[key] = np.array([np.bincount(rng.choice(n, m, replace=True), minlength=n)
                                for _ in range(n_models)], float)
    return _DRAWS[key]


def ensemble_fast(F, y, n_models=100, frac=0.6, threshold=0.05, inclusion=0.6, seed=0, alpha=1e-6):
    """p2.methods.ensemble with the same bootstrap draws, solved from weighted cross-products instead of
    resampled rows (the same normal equations; the selftest compares the two)."""
    names, n = list(F), len(y)
    m = int(frac * n)
    W = _draw_counts(n, m, n_models, seed)
    X = np.column_stack([F[k] for k in names]).astype(float)
    p = X.shape[1]
    mean = W @ X / m
    XX = (W @ (X[:, :, None] * X[:, None, :]).reshape(n, -1)).reshape(n_models, p, p)
    Xy = W @ (X * np.asarray(y)[:, None])
    fits_ = []
    for b in range(n_models):
        sd = np.sqrt(np.maximum(np.diag(XX[b]) / m - mean[b] ** 2, 0.0))
        sd[sd == 0] = 1.0
        A, r = XX[b] / np.outer(sd, sd), Xy[b] / sd
        keep = np.ones(p, bool)
        for _ in range(20):
            beta = np.zeros(p)
            beta[keep] = np.linalg.solve(A[np.ix_(keep, keep)] + alpha * np.eye(keep.sum()), r[keep])
            new = np.abs(beta) >= threshold * np.abs(beta).max()
            if (new == keep).all():
                break
            keep = new
        fits_.append({names[j]: beta[j] / sd[j] for j in range(p) if keep[j]})
    out = {}
    for name in names:
        vals = [f[name] for f in fits_ if name in f]
        if len(vals) / n_models >= inclusion:
            out[name] = float(np.median(vals))
    return out


def success_eq(co):
    return {k for k, v in co.items() if v != 0.0} == {"d"} and co["d"] > 0


def _series(obs):
    ch, m = obs["channels"], {**obs["meta"], "c_in": obs["c_in"]}
    for j in range(ch["q"].shape[0]):
        c, q, T = ch["c"][j], ch["q"][j], ch["T"][j]
        yield c, q, T, obs["qstar_meas"](c, T), m


def fits(obs, arm, fast=None):
    """{solver|form: coefficients}; the weak support is chosen by R.choose_support's rule."""
    fast = arm == "eq" if fast is None else fast      # lin5 runs the grid's own code, unchanged
    wsys = weak_fast if fast else weak_system
    solvers = {**R.SOLVERS, "ensemble": ensemble_fast} if fast else R.SOLVERS
    lib, t = LIBS[arm], obs["t"]
    ser = list(_series(obs))
    strong = R._stack([(lib(*s), derivative(s[1], t)) for s in ser])
    weak = {w: [wsys(lib(*s), s[1], t, support=w) for s in ser] for w in R.WEAK_SUPPORTS}
    held = [j for j in range(len(ser)) if j % R.HOLDOUT_EVERY == R.HOLDOUT_EVERY // 2]
    out = {}
    for name, solve in solvers.items():
        out[f"{name}|strong"] = solve(*strong)
        scores = {}
        for w, bl in weak.items():
            Ftr, ytr = R._stack([b for j, b in enumerate(bl) if j not in held])
            if len(ytr) < R.MIN_ROWS_PER_TERM * len(Ftr):
                continue
            Fte, yte = R._stack([bl[j] for j in held])
            co = solve(Ftr, ytr)
            pred = sum(co.get(k, 0.0) * Fte[k] for k in Fte)
            scores[w] = float(np.linalg.norm(pred - yte) / max(np.linalg.norm(yte), 1e-300))
        w = min(scores, key=scores.get) if scores else R.WEAK_SUPPORTS[0]
        out[f"{name}|weak"] = solve(*R._stack(weak[w]))
    return out


def arms(c):
    """eq on every cell; the size control lin5 on law L1 at Pe ~ 94 only (cost)."""
    return ("eq", "lin5") if c["law"] == "L1" and c["pe_mult"] == 1.0 else ("eq",)


def run_cell(name):
    from p2_observe import observe
    path = f"{OUTDIR}/{name}.json"
    if os.path.exists(path):
        return name + " (kept)"
    if os.name == "nt":
        import ctypes                                     # below-normal priority: other work comes first
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass(ctypes.c_void_p(k.GetCurrentProcess()), 0x4000)
    rows, todo = {}, arms(cells()[name])
    for s, e, r in itertools.product(SIGMAS, EPSS, range(N_REP)):
        obs = observe(name, r, s, e, "O1")
        for arm in todo:
            try:
                for m, co in fits(obs, arm).items():
                    ok = success_eq(co) if arm == "eq" else success_L1(co)
                    rows[f"{s}|{e}|{r}|{arm}|{m}"] = {"success": bool(ok), "coef": {k: float(v) for k, v in co.items()}}
            except Exception as ex:                       # recorded, never dropped
                rows[f"{s}|{e}|{r}|{arm}|error"] = {"success": False, "error": f"{type(ex).__name__}: {ex}"}
    write_atomic({"cell": name, "rows": rows}, path)
    return name


def cells():
    man = json.load(open("data/p2/manifest.json"))["cells"]
    return {n: c for n, c in sorted(man.items()) if c["iso"] in ("langmuir", "step") and not c.get("refined")}


def run(workers):
    os.makedirs(OUTDIR, exist_ok=True)
    with ProcessPoolExecutor(workers) as ex:
        for i, n in enumerate(ex.map(run_cell, sorted(cells(), key=lambda n: (cells()[n]["pe_mult"] != 1.0, n)))):
            print(i + 1, n, flush=True)
    print("E15 done", flush=True)


METHODS = [f"{s}|{f}" for s in ("best_subset", "stlsq", "ensemble") for f in FORMS]


def summary():
    man = cells()
    base = json.load(open("results/p2_verdicts.json"))["H2b"]
    data = {n: json.load(open(f"{OUTDIR}/{n}.json"))["rows"] for n in man}
    errors = sum("error" in r for d in data.values() for r in d.values())
    by = {(c["iso"], c["law"], c["pe_mult"], c["Da"]): n for n, c in man.items()}
    das = {iso: sorted({k[3] for k in by if k[0] == iso and k[1] == "L1"}) for iso in ("langmuir", "step")}

    def frac(iso, law, pe, s, e, arm, m, reps):
        return {da: [bool(data[by[iso, law, pe, da]].get(f"{s}|{e}|{r}|{arm}|{m}", {}).get("success", False)) for r in reps]
                for da in das[iso] if (iso, law, pe, da) in by}
    sel, est = range(N_SEL), range(N_SEL, N_REP)
    out = {}
    for iso, pe, s, e in itertools.product(das, (0.2, 1.0, 5.0), SIGMAS, EPSS):
        key = f"sigma={s}|eps={e}|{iso}|pe={pe}"
        b = base[key]
        rec = {"da_free": b["da_disc"], "da_ident": b["da_ident"]}
        for arm in (("eq", "lin5") if pe == 1.0 else ("eq",)):
            best = select_best({m: frac(iso, "L1", pe, s, e, arm, m, sel) for m in METHODS})
            f = frac(iso, "L1", pe, s, e, arm, best, est)
            mean = {str(d): float(np.mean(v)) for d, v in f.items()}
            hit = [d for d, v in f.items() if np.mean(v) >= 0.5]
            rec[arm] = {"best_method": best, "da": boundary(f, n_boot=0)[0], "fraction": mean,
                        "last_level_50": max(hit) if hit else None}
            if arm == "eq" and iso == "step":
                g = frac(iso, "L2", pe, s, e, arm, best, est)
                rec["false_ldf_L2"] = {str(d): float(np.mean(v)) for d, v in g.items()}
        lg = lambda a, c: float(np.log10(a / c)) if a and c else None
        rec["gain_eq_vs_free"] = lg(rec["eq"]["da"], b["da_disc"])
        rec["gap_eq"] = lg(rec["eq"]["da"], b["da_ident"])
        rec["gap_free"] = b["gap_decades"]
        out[key] = rec
    gains = [r["gain_eq_vs_free"] for r in out.values() if r["gain_eq_vs_free"] is not None]
    gaps = [r["gap_eq"] for r in out.values() if r["gap_eq"] is not None]
    share = lambda v, f: float(np.mean([f(x) for x in v])) if v else None
    head = {"errors": errors, "n_free_boundary": sum(r["da_free"] is not None for r in out.values()),
            "n_eq_boundary": sum(r["eq"]["da"] is not None for r in out.values()),
            "n_gain": len(gains), "share_gain_ge_tol": share(gains, lambda x: x >= TOL),
            "gain_min_med_max": [float(np.quantile(gains, q)) for q in (0, .5, 1)] if gains else None,
            "n_gap": len(gaps), "share_gap_closed": share(gaps, lambda x: x > -TOL),
            "gap_min_med_max": [float(np.quantile(gaps, q)) for q in (0, .5, 1)] if gaps else None}
    for iso in das:
        rec = out[f"sigma=0.0|eps=0.0|{iso}|pe=1.0"]["eq"]
        head[f"positive_control_{iso}"] = min(
            out[f"sigma=0.0|eps=0.0|{iso}|pe={pe}"]["eq"]["fraction"][str(das[iso][0])] for pe in (0.2, 1.0, 5.0))
    write_atomic({"_what": __doc__.splitlines()[0], "headline": head, "slices": out}, SUMMARY)
    print(json.dumps(head, indent=1))


def selftest():
    """Known-answer systems only (no grid cell): LDF must return {d}; a rate rising with q must not."""
    t = np.linspace(0, 60, 200)
    rng = np.random.default_rng(0)
    for law in ("ldf", "kq"):
        C, Q = [], []
        for j in range(20):
            c = 1 / (1 + np.exp(-(t - 10 - 1.5 * j) / 3.0))
            tf = np.linspace(0, 60, 20001)
            cf = np.interp(tf, t, c)
            qf = np.zeros_like(tf)
            for i in range(len(tf) - 1):
                k = 0.15 if law == "ldf" else 0.15 * (1 - 0.8 * qf[i])
                qf[i + 1] = qf[i] + (tf[1] - tf[0]) * k * (2 * cf[i] / (1 + cf[i]) - qf[i])
            C.append(c)
            Q.append(np.interp(t, tf, qf))
        C, Q = np.array(C), np.array(Q)
        obs = {"t": t, "c_in": 1.0, "meta": {"q_max": 1.0, "T_in": 300.0},
               "channels": {"c": C, "q": Q, "T": 300 + 3 * C + rng.normal(size=C.shape) * 0.0 + np.sin(t / 7)},
               "qstar_meas": lambda c, T: 2 * c / (1 + c)}
        res = {m: co for m, co in fits(obs, "eq").items()}
        for m, co in res.items():
            print(law, m, {k: round(v, 4) for k, v in co.items()})
        ok = success_eq(res["best_subset|weak"])
        assert ok == (law == "ldf"), law
        if law == "ldf":
            assert abs(res["best_subset|weak"]["d"] / 0.15 - 1) < 0.02
    worst, n = 0.0, 0
    for seed in range(12):                 # fast against the grid's own code, noisy known-answer data
        r2 = np.random.default_rng(seed)
        noise = (0.0, 0.005, 0.02, 0.05)[seed % 4]
        o = {**obs, "channels": {"c": C + noise * r2.normal(size=C.shape), "q": Q + noise * r2.normal(size=C.shape),
                                 "T": 300 + 3 * C + noise * 3 * r2.normal(size=C.shape)}}
        a, b = fits(o, "eq", True), fits(o, "eq", False)
        for m in a:
            assert set(a[m]) == set(b[m]), (seed, m, a[m], b[m])
            worst = max([worst] + [abs(a[m][k] / b[m][k] - 1) for k in a[m]])
            n += 1
    assert worst < 1e-6, worst
    print(f"fast = original: {n} fits, same terms, largest relative difference {worst:.1e}")
    print("selftest OK")


if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else ""
    if a == "selftest":
        selftest()
    elif a == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    elif a == "summary":
        summary()
    else:
        sys.exit(__doc__)
