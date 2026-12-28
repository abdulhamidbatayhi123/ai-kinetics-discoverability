"""E16 (post hoc, declared in EXPLORATORY_P2.md before running): how much of the gap is the candidate library?

Same observations, solvers, weak and strong forms, support selection and success rule as the grid; only the
library changes: pair {q, qstar}; lin5 {1, c, q, T, qstar}; lin5 plus one of c*q, q^2, c^2 (L1, Pe ~ 94).
Adequacy check: held-out weak residual of the lin5 law over that of a dense fit of the grid's library.

    python p2_e16_library.py check | run [workers]
"""
import itertools
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import p2_e15_equilibrium as E
from p2 import run_o1 as R
from p2.features import derivative, lib_b
from p2.io_utils import write_atomic
from p2.metric import success_L1

OUTDIR = "results/e16_rows"
SOLVERS = {**R.SOLVERS, "ensemble": E.ensemble_fast}
LIN5 = ("1", "c", "q", "T", "qstar")
ARMS = {"pair": ("q", "qstar"), "lin5": LIN5, "lin5+c*q": LIN5 + ("c*q",), "lin5+q^2": LIN5 + ("q^2",),
        "lin5+c^2": LIN5 + ("c^2",)}


def arms(c):
    return tuple(ARMS) if c["law"] == "L1" and c["pe_mult"] == 1.0 else ("pair", "lin5")


def dense_residual(tr, te):
    """Held-out relative residual of plain least squares on all eight terms (standardised columns)."""
    (Ftr, ytr), (Fte, yte) = tr, te
    A = np.column_stack(list(Ftr.values()))
    sd = A.std(0)
    sd[sd == 0] = 1.0
    beta, *_ = np.linalg.lstsq(A / sd, ytr, rcond=None)
    pred = np.column_stack(list(Fte.values())) / sd @ beta
    return float(np.linalg.norm(pred - yte) / max(np.linalg.norm(yte), 1e-300))


def fits(obs, todo):
    """{arm|solver|form: (coefficients, adequacy ratio or None)}"""
    t = obs["t"]
    ser = [(c, q, T, qs) for c, q, T, qs, _ in E._series(obs)]
    full = [lib_b(c, q, T, qs) for c, q, T, qs in ser]
    Fs, ys = R._stack([(F, derivative(s[1], t)) for F, s in zip(full, ser)])
    weak = {w: [E.weak_fast(F, s[1], t, w) for F, s in zip(full, ser)] for w in R.WEAK_SUPPORTS}
    held = [j for j in range(len(ser)) if j % R.HOLDOUT_EVERY == R.HOLDOUT_EVERY // 2]
    split = {w: (R._stack([b for j, b in enumerate(bl) if j not in held]), R._stack([bl[j] for j in held]),
                 R._stack(bl)) for w, bl in weak.items()}
    dense = {w: dense_residual(tr, te) for w, (tr, te, _) in split.items()
             if len(tr[1]) >= R.MIN_ROWS_PER_TERM * len(tr[0])}
    pick = lambda F, names: {k: F[k] for k in names}
    out = {}
    for arm in todo:
        names = ARMS[arm]
        for s, solve in SOLVERS.items():
            out[f"{arm}|{s}|strong"] = (solve(pick(Fs, names), ys), None)
            scores = {}
            for w, (tr, te, _) in split.items():
                if len(tr[1]) < R.MIN_ROWS_PER_TERM * len(names):
                    continue
                co = solve(pick(tr[0], names), tr[1])
                pred = sum(co.get(k, 0.0) * te[0][k] for k in names)
                scores[w] = float(np.linalg.norm(pred - te[1]) / max(np.linalg.norm(te[1]), 1e-300))
            w = min(scores, key=scores.get) if scores else R.WEAK_SUPPORTS[0]
            ratio = scores[w] / dense[w] if w in scores and w in dense else None
            out[f"{arm}|{s}|weak"] = (solve(pick(split[w][2][0], names), split[w][2][1]), ratio)
    return out


def run_cell(name, keep=True, reps=range(E.N_REP)):
    from p2_observe import observe
    path = f"{OUTDIR}/{name}.json"
    if keep and os.path.exists(path):
        return name + " (kept)"
    if os.name == "nt":
        import ctypes                                     # below-normal priority: other work comes first
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass(ctypes.c_void_p(k.GetCurrentProcess()), 0x4000)
    rows, todo = {}, arms(E.cells()[name])
    for s, e, r in itertools.product(E.SIGMAS, E.EPSS, reps):
        obs = observe(name, r, s, e, "O1")
        try:
            for m, (co, ratio) in fits(obs, todo).items():
                rows[f"{s}|{e}|{r}|{m}"] = {"success": bool(success_L1(co)), "coef": {k: float(v) for k, v in co.items()},
                                            **({} if ratio is None else {"adequacy": ratio})}
        except Exception as ex:                           # recorded, never dropped
            rows[f"{s}|{e}|{r}|error"] = {"success": False, "error": f"{type(ex).__name__}: {ex}"}
    if not keep:
        return rows
    write_atomic({"cell": name, "rows": rows}, path)
    return name


def check():
    """Rule (e): the fast code against E15's rows, which the grid's own code produced."""
    import time
    worst, n, t0 = 0.0, 0, time.time()
    names = [n for n, c in E.cells().items() if c["law"] == "L1" and c["pe_mult"] == 1.0]
    for name in names[::3]:
        old = json.load(open(f"{E.OUTDIR}/{name}.json"))["rows"]
        for key, new in run_cell(name, keep=False, reps=(0, 31)).items():
            s, e, r, arm, m = key.split("|", 4)
            if arm != "lin5":
                continue
            ref = old[f"{s}|{e}|{r}|lin5|{m}"]
            assert new["success"] == ref["success"] and set(new["coef"]) == set(ref["coef"]), (name, key, new, ref)
            worst = max([worst] + [abs(new["coef"][k] / v - 1) for k, v in ref["coef"].items() if v])
            n += 1
    print(f"same terms and successes in {n} fits; largest relative difference {worst:.1e}; "
          f"{time.time() - t0:.0f} s for {len(names[::3])} cells x 32 observations x 5 arms")


def run(workers):
    os.makedirs(OUTDIR, exist_ok=True)
    c = E.cells()
    with ProcessPoolExecutor(workers) as ex:
        for i, n in enumerate(ex.map(run_cell, sorted(c, key=lambda n: (c[n]["pe_mult"] == 1.0, n)))):
            print(i + 1, n, flush=True)
    print("E16 done", flush=True)


if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else ""
    if a == "check":
        check()
    elif a == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    else:
        sys.exit(__doc__)
