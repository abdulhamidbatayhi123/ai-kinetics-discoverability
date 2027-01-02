"""Build and check the Digital Discovery (RSC) version of Paper 2 (main_dd.tex + esi_dd.tex). Exits 1 on any failure.

main_dd.tex is assembled from part1_front.tex, part2_methods.tex, part3_results.tex and part4_end.tex (edit those).

The science, numbers and SI text are those of the Nature version in paper2/ (frozen release v1.0.5-submitted);
this build re-checks them in the RSC layout. Gates:
  G1  esi_body.tex / esi_figs.tex regenerated from paper2/ (tools/make_esi_cs.py); the reference list regenerated
      from paper2/bib_p2.tex and live Crossref records (tools/refs_rsc_p2.py) with no problem reported
  G2  main_cs.tex and esi_cs.tex compile with no error, no undefined reference or citation, no overfull box > 2 pt
  G3  every number binding of paper2/build_p2.py (recomputed from the results files) appears verbatim in the
      comment-free main text or the ESI (labels translated to the ESI's: Table S1, Note S1, Fig. S1), every SI binding in
      the ESI text; no paragraph starts mid-sentence (text lost after a % comment)
  G4  abstract 50-250 words (RSC); title <= 20 words
  G6  em dashes <= 5
  G7  no banned phrase (paper2/terminology.md list) in the main text or the ESI
  G8  no unresolved placeholder outside comments
  G9  every ESI figure S1-S9 is cited in the main text, first cited in numerical order
  G10 every figure the main text and the ESI include exists, was drawn for the RSC target and matches its
      provenance file (style module, script and inputs unchanged since it was drawn)
  G11 required RSC sections present (Introduction, Results and discussion, Conclusions, Author contributions,
      Conflicts of interest, Data availability, Acknowledgements); the AI-use statement names the tool and model
      in the Acknowledgements and describes the use, with prompts, in the Methods (RSC AI policy, read live
      2026-12-01)

    TECTONIC=/path/to/tectonic python paper2_dd/build_dd.py
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "paper2"))
sys.path.insert(0, os.path.join(HERE, "tools"))
import build_p2 as B  # noqa: E402   (bindings, si_bindings, strip_comments, norm, word counts)
from make_esi_cs import CS_WORDING, relabel  # noqa: E402

BS = chr(92)
TECTONIC = os.environ.get("TECTONIC") or "tectonic"
FAIL = []


def fail(g, m):
    FAIL.append(f"{g}: {m}")


def run(args):
    return subprocess.run(args, capture_output=True, text=True, cwd=ROOT)


def library_numbers():
    """E15/E16 (post hoc library tests): writes the ESI table and returns the bindings of every number quoted."""
    import json
    import math
    import statistics as st
    load = lambda n: json.load(open(os.path.join(ROOT, "results", n), encoding="utf-8"))
    s16, f16, s15 = load("p2_e16_summary.json"), load("p2_e16_failures.json"), load("p2_e15_summary.json")
    KA = load("p2_e16_kaware.json")
    kp, kl, kt = KA["pair|ratio_and_k"], KA["lin5|ratio_and_k"], KA["ratio_successes_and_with_k"]["pair"]
    share = lambda d: f"{100 * kt[d][1] / kt[d][0]:.0f}"
    inexact = {k: v for k, v in s15["slices"].items() if not k.startswith("sigma=0.0|eps=0.0|")}
    g15 = [-v["gap_eq"] for v in inexact.values() if v["gap_eq"] is not None]
    S, H, T, A = s16["slices"], s16["headline"], f16["tally"], f16["against_identifiability"]
    pc = BS + "," + BS + "%"
    g = lambda x: "$>$1,000" if x == ">1000" else f"{x:.0f}" if x >= 10 else f"{x:.1f}" if x >= 1 else f"{x:.2f}"
    num = lambda x: 1e9 if x == ">1000" else x
    cond, lines = {}, []
    for sg in ("0.005", "0.02", "0.05"):
        for e in ("0.0", "0.005", "0.02", "0.05"):
            vs = [v for k, v in S.items() if k.startswith(f"sigma={sg}|eps={e}|")]
            assert len(vs) == 6, (sg, e, len(vs))
            row = [f"{100 * float(sg):g}", f"{100 * float(e):g}"]
            for lib in ("full", "lin5", "pair", "ident"):
                b = sorted((x for x in (v["da_ident"] if lib == "ident" else v[lib]["da"] for v in vs) if x), key=num)
                cond[sg, e, lib] = b
                lo, hi = (g(b[0]), g(b[-1])) if b else (None, None)
                row.append("none" if not b else f"{lo if lo == hi else lo + ' to ' + hi} ({len(b)})")
            lines.append(" & ".join(row) + " " + BS + BS)
    head = " & ".join(["$" + BS + "sigma$ (" + BS + "%)", "$" + BS + "varepsilon$ (" + BS + "%)", "eight terms", "five terms",
                       "two terms", "$k$ identifiable"]) + " " + BS + BS
    open(os.path.join(HERE, "esi_tab_library.tex"), "w", encoding="utf-8", newline="\n").write(
        "% written by build_dd.py from results/p2_e16_summary.json; do not edit" + "\n" + BS + "begin{tabular}{@{}rrllll@{}}\n"
        + BS + "toprule\n" + head + "\n" + BS + "midrule\n" + "\n".join(lines) + "\n" + BS + "bottomrule\n"
        + BS + "end{tabular}\n")
    a, sp = H["a_all_pe"], {n: H[f"c_specificity_{n}"] for n in ("full", "lin5", "pair")}
    rng = lambda keys, lib: [num(x) for k in keys for x in cond[k + (lib,)]]
    low, q2, n5 = [("0.005", "0.0"), ("0.005", "0.005")], [("0.02", "0.0"), ("0.02", "0.005")], [k[:2] for k in cond if k[0] == "0.05"]
    two = {i: [v["lin5"]["da"] for k, v in S.items() if k.startswith(f"sigma=0.005|eps=0.02|{i}")] for i in ("langmuir", "step")}
    P = lambda lib, k, d=0: f"{T[lib]['all']['percent'].get(k, 0):.{d}f}"
    b = H["b_split"]
    med = lambda c: f"{b[c]['ident-lin5']['median']:.2f}"
    main = [
        ("E16 wrong-ratio share (abstract)", f"terms: {P('full', 'only the pair', 1)}{pc} of fits to noisy data had the right terms with a wrong ratio"),
        ("E16 median rise (abstract)", f"by a median of {a['min_med_max'][1]:.2f} decade"),
        ("E16 tally", f"rule in {P('full', 'ok')}{pc} of its fits; {P('full', 'misses')}{pc} of the fits missed a true term and "
                      f"{P('full', 'adds')}{pc} added terms to the true pair"),
        ("E16 wrong ratio", f"Only {P('full', 'only the pair', 1)}{pc} returned the true pair"),
        ("E16 pair beyond", f"in {A['pair']['after']} of the {H['n_boundary_noisy']['pair']} conditions with a boundary, and at every level tested in the other five"),
        ("E16 rise", f"fitted discovery boundary rose by at least {a['min_med_max'][0]:.2f} decade in all {a['n_both']} conditions where both libraries had one, with a "
                     f"median rise of {a['min_med_max'][1]:.2f} decade, and {H['n_boundary_noisy']['lin5']} of the 72 conditions had a boundary "
                     f"instead of {H['n_boundary_noisy']['full']}"),
        ("E16 accurate data", f"up to $" + BS + f"Da " + BS + f"approx {min(rng(low, 'lin5')):.0f}$ to {max(rng(low, 'lin5')):.0f} by the fitted boundary, against at most {max(rng(low, 'full')):.0f} with eight terms"),
        ("E16 median gaps", f"shrank to {med('sigma=0.005|eps=0.0')} and {med('sigma=0.005|eps=0.005')} decade"),
        ("E16 2 % noise", f"which was still only {min(rng(q2, 'lin5')):.1f} to {max(rng(q2, 'lin5')):.1f}, and about 1.0 decade by the last crossing. At 5{pc} noise the fitted boundary stayed below 1"),
        ("E16 against identifiability", f"in {A['lin5']['before']} of the {H['n_boundary_noisy']['lin5']} conditions, and together with it in two"),
        ("E16 informative", f"informative in {sp['lin5']['informative']} of {sp['lin5']['successful']} with five terms and in "
                            f"{sp['full']['informative']} of {sp['full']['successful']} with eight, but in only {sp['pair']['informative']} of {sp['pair']['successful']} with two"),
        ("E15 counts", f"{sum(v['eq']['da'] is not None for v in inexact.values())} of the {len(inexact)} conditions with noise or isotherm error had a boundary instead of {sum(v['da_free'] is not None for v in inexact.values())}"),
        ("E15 gap", f"at least {math.floor(10 * min(g15)) / 10:.1f} decades before identifiability in all {len(g15)} ("),
        ("E16 k-aware (abstract)", f"failed a median of {-kp['gap_min_med_max'][1]:.2f} decade before it"),
        ("E16 k right by level", f"{share('10.0')}{pc} had a fitted $k$ within a factor of two of the truth at $" + BS + f"Da = 10$, {share('31.622776601683793')}{pc} at 31.6, {share('100.0')}{pc} at 100 and none at 316"),
        ("E16 k-aware words", f"in {kp['against_identifiability']['before']} of the {kp['n']} conditions and together with it in {kp['against_identifiability']['with']}, by a median of {-kp['gap_min_med_max'][1]:.2f} decade"),
        ("E16 k-aware conclusions", f"in {kp['against_identifiability']['before']} of {kp['n']} conditions and together with it in {kp['against_identifiability']['with']} (post hoc)"),
        ("E16 k-aware, five terms", f"({kl['against_identifiability']['before']} and one of {kl['n']}, fitted)"),
        ("E16 adequacy", f"rejected {100 * H['d_adequacy']['false_rejected']:.0f}{pc} of the wrong laws but also "
                         f"{100 - 100 * H['d_adequacy']['true_accepted']:.0f}{pc} of the right ones"),
        ("E16 isotherm error, five terms", f"approx {min(rng(low[1:], 'lin5')):.0f}$ to {max(rng(low[1:], 'lin5')):.0f}, while quadrupling the "
                                           f"noise lowered it to {min(rng(q2[:1], 'lin5')):.1f} to {max(rng(q2[:1], 'lin5')):.1f}"),
        ("E16 2 % isotherm error", f"about {min(two['langmuir']):.1f} to {max(two['langmuir']):.1f} for the Langmuir sorbent and "
                                   f"{min(two['step']):.0f} to {max(two['step']):.0f} for the step isotherm"),
        ("E16 same data, Section 3.9", f"up to $" + BS + "Da " + BS + f"approx {min(rng(low[1:], 'lin5')):.0f}$ to {max(rng(low[1:], 'lin5')):.0f}"),
        ("E16 conclusions", f"in all {a['n_both']} comparable conditions (median {a['min_med_max'][1]:.2f} decade;"),
    ]
    checks = [("5 % noise below 1", max(rng(n5, "lin5")) < 1), ("two conditions together", A["lin5"]["with"] == 2),
              ("five above the range", A["pair"]["with or after"] == 5 and "before" not in A["pair"]),
              ("no two-term boundary beyond identifiability with k right", "after" not in kp["against_identifiability"] and kl["against_identifiability"]["with"] == 1),
              ("no success with k right at 316 and above", kt["316.22776601683796"][1] == kt["1000.0"][1] == 0),
              ("five noise-free slices with discovery beyond identifiability", sum(v["full"]["da"] == ">1000" and bool(v["da_ident"]) for v in S.values()) == 5),
              ("of those five, two fail first with k right and three have no boundary", sorted(
                  load("p2_verdicts.json")["H2b_k_sensitivity"][k]["gap_decades"] is None for k, v in S.items()
                  if v["full"]["da"] == ">1000" and v["da_ident"]) == [False, False, True, True, True]),
              ("higher noise leaves >= 1.58 decades", min(b[c]["ident-lin5"]["median"] for c in b if "0.005|" not in c.split("eps")[0]
                                                         and b[c]["ident-lin5"]["n"]) > 1.55),
              ("adequacy not useful", not H["d_adequacy"]["useful"]), ("fits per library", T["full"]["all"]["n"] == 29160)]
    cost = [math.log10(S[k.replace("eps=0.02", "eps=0.0")]["lin5"]["da"] / v["lin5"]["da"]) for k, v in S.items() if k.startswith("sigma=0.005|eps=0.02|")]
    checks.append(("2 % isotherm error costs 0.6 to 3 decades", round(min(cost), 1) == 0.6 and round(max(cost)) == 3))
    tl = lambda lib: [P(lib, k, 1) for k in ("ok", "misses", "adds", "only the pair")]
    x = tl("full")
    y, z = tl("lin5"), tl("pair")
    n16 = H["a_new_pe"]["n_both"]
    esi = [
        ("E15 gain", f"was {s15['headline']['gain_min_med_max'][1]:.2f} decade"),
        ("E15 gap", f"{s15['headline']['n_gap']} slices (median {-s15['headline']['gap_min_med_max'][1]:.2f} decades left, fitted boundaries)"),
        ("E15 inexact", f"the smallest gap is {min(g15):.2f} decades ({len(g15)} slices)"),
        ("E16 k-aware, two terms", f"in {kp['against_identifiability']['before']} of the {kp['n']} slices with noise, with it in {kp['against_identifiability']['with']} and after it in none (gap 0 to {-kp['gap_min_med_max'][0]:.2f} decade, median {-kp['gap_min_med_max'][1]:.2f})"),
        ("E16 k tally", f"{kt['10.0'][1]:,} of {kt['10.0'][0]:,} had such a $k$ at $" + BS + f"Da = 10$, {kt['31.622776601683793'][1]:,} of {kt['31.622776601683793'][0]:,} at 31.6, {kt['100.0'][1]} of {kt['100.0'][0]:,} at 100, and none of {kt['316.22776601683796'][0]:,} at 316 and {kt['1000.0'][0]:,} at 1,000"),
        ("E16 k-aware medians", f"become {-kl['gap_median_by_cell']['sigma=0.005|eps=0.0']['median']:.2f} (exact isotherm) and {-kl['gap_median_by_cell']['sigma=0.005|eps=0.005']['median']:.2f} decade"),
        ("E15 both", f"Of the {s15['headline']['n_gain']} slices with a boundary for both"),
        ("E15 share", f"decade ({100 * s15['headline']['share_gain_ge_tol']:.0f}{pc}, where"),
        ("E16 new Pe", f"in {n16} of {n16} slices, and over all three in {a['n_both']} of {a['n_both']}"),
        ("E16 tally 8", f"{x[0]}{pc} met the success rule (the right terms, with a ratio within 10{pc}; $k$ not checked), {x[1]}{pc} missed a true term, {x[2]}{pc} added terms to the true pair, {x[3]}{pc} returned"),
        ("E16 tally 5", f"Five terms: {y[0]}, {y[1]}, {y[2]} and {y[3]}{pc}"),
        ("E16 tally 2", f"{z[0]}, {z[1]}, 0 and {z[3]}{pc}"),
        ("E16 refit", f"The {f16['independent_refit']['n']} boundaries inside the tested range"),
        ("E16 adequacy", f"accepted {100 * H['d_adequacy']['true_accepted']:.0f}{pc} of {H['d_adequacy']['n_true_laws']:,} true laws and rejected "
                         f"{100 * H['d_adequacy']['false_rejected']:.0f}{pc} of {H['d_adequacy']['n_false_ldf']} wrong ones"),
    ]
    for arm, lab in (("c*q", "cq"), ("q^2", "q^2"), ("c^2", "c^2")):
        d = [math.log10(v["lin5+" + arm]["da"] / v["lin5"]["da"]) for k, v in S.items() if not k.startswith("sigma=0.0|")
             and "lin5+" + arm in v and v["lin5"]["da"] and v["lin5+" + arm]["da"] and ">1000" not in (v["lin5"]["da"], v["lin5+" + arm]["da"])]
        esi.append((f"E16 plus {arm}", f"{-st.median(d):.2f}" + (" decade" if arm == "c*q" else "") + f" for ${lab}$ ({len(d)}"))
    last_level_numbers(main, esi, checks)
    return main, esi, checks


def last_level_numbers(main, esi, checks):
    """E17 (post hoc): writes the ESI table of the last crossings and adds the bindings of every number quoted."""
    import json
    J = json.load(open(os.path.join(ROOT, "results", "p2_e17_lastlevel.json"), encoding="utf-8"))
    H, S = J["headline"], J["slices"]
    pc = BS + "," + BS + "%"
    V, N, L = H["37 verdict slices"], H["72 noisy slices"], H["five terms, 72 noisy slices"]
    med = H["median gap by noise and isotherm error [decades, slices]"]
    cols = ("eight fitted", "eight last", "eight any", "five fitted", "five last", "five any")
    val = lambda x: "none" if not x else f"{abs(x[0]) if abs(x[0]) < .005 else x[0]:.2f} ({x[1]})".replace("-", "$-$")
    lines = []
    for k, v in med.items():
        s, e = (100 * float(p.split("=")[1]) for p in k.split("|"))
        lines.append(" & ".join([f"{s:g}", f"{e:g}"] + [val(v[c]) for c in cols]) + " " + BS + BS)
    mc = lambda t: BS + "multicolumn{3}{c}{" + t + "}"
    open(os.path.join(HERE, "esi_tab_lastcrossing.tex"), "w", encoding="utf-8", newline="\n").write(
        "% written by build_dd.py from results/p2_e17_lastlevel.json; do not edit\n" + BS + "begin{tabular}{@{}rrllllll@{}}\n" + BS + "toprule\n"
        + " & & " + mc("eight terms") + " & " + mc("five terms") + " " + BS + BS + "\n" + BS + "cmidrule(lr){3-5}" + BS + "cmidrule(l){6-8}\n"
        + "$" + BS + "sigma$ (" + BS + "%) & $" + BS + "varepsilon$ (" + BS + "%)" + " & fitted & last crossing & any method" * 2 + " " + BS + BS + "\n"
        + BS + "midrule\n" + "\n".join(lines) + "\n" + BS + "bottomrule\n" + BS + "end{tabular}\n")
    lo = lambda h: -h["min_med_max"][2]
    mid = lambda h: -h["min_med_max"][1]
    ew = lambda h: h["words"]
    sel, anyc, anyl = V["selected|last_crossing"], V["any|last_crossing"], V["any|last_level"]
    small = H["37: last-level gap of any method smaller than 1.6"]
    rise, r33 = L["rise over eight terms, last crossing"], L["rise, last crossing, where the fitted boundary exists for both"]
    cell = lambda s, e: L["last_crossing"][f"sigma={s}|eps={e}"]["da"]
    cost = L["cost of 2 % isotherm error at 0.5 % noise, last crossing"]
    lv, k2 = H["two terms with k, levels below identifiability"], H["two terms with k, fewer/equal/more successes than identifiable"]
    m = lambda c, r: med[c][r][0]
    q5 = [m(f"sigma=0.05|eps={e}", r) for e in ("0.0", "0.005", "0.02") for r in ("five fitted", "five last")]
    B5, B8, one = H["bands, five terms, 72 noisy"], H["bands, 37, selected"], H["37: any method, both limits as last levels, steps of the grid between them"]
    main += [
        ("E17 abstract, any method", f"(at least {lo(anyc):.2f} decade for any method, read post hoc)"),
        ("E17 abstract, rise", f"decade ({rise['min_med_max'][1]:.2f} by the last 50{pc} crossing, over {rise['n']} conditions)"),
        ("E17 bands", f"In {V['bands among slices with success'][0]} of the 37 slices the selected method succeeded in fewer than half"),
        ("E17 selected", f"was at least {lo(sel):.1f} decades, with a median of {mid(sel):.1f}"),
        ("E17 any", f"least {lo(anyc):.2f} decade (median {mid(anyc):.1f}); by the last tested level it was at least {lo(anyl):.2f} decade, and below 1.6 in {small} slices"),
        ("E17 noisy", f"in all {N['any|last_crossing']['n']} conditions with noise in which any method reached"),
        ("E17 Table 5", f"the gap is $-{lo(anyl):.2f}$ or more negative in the {anyl['n']} slices that have one and smaller than 1.6 decades in {small}"),
        ("E17 split", f"coincided in {lv['0']} of the 72 conditions, were one level apart in {lv['1']} and two apart in four"),
        ("E17 five-term bands", f"In {L['bands_fitted']} of the {L['n_fitted']} conditions the selected five-term method failed at $" + BS + "Da = 0.1$"),
        ("E17 rise", f"rose in {rise['n_up']} of the {rise['n']} conditions in which both libraries have one, by a median of {rise['min_med_max'][1]:.2f} decade and by at least 0.25 decade in {L['rise, last crossing, at least 0.25 decade']}"),
        ("E17 accurate data", f"({m('sigma=0.005|eps=0.0', 'five last'):.2f} and {m('sigma=0.005|eps=0.005', 'five last'):.2f} by the last crossing)"),
        ("E17 words", f"by the last crossing it did so in {ew(L['last_crossing']['all'])['before']} of {L['last_crossing']['all']['n']} and together with it in one"),
        ("E17 any five", f"of {L['any_last_crossing']['all']['n']} conditions, discovery then failed first in {ew(L['any_last_crossing']['all'])['before']}, with identifiability in eight and after it in one"),
        ("E17 E15", f"(at least {lo(H['E15, 90 inexact slices, last crossing']):.1f} decade by the last crossing, in {H['E15, 90 inexact slices, last crossing']['n']})"),
        ("E17 isotherm error", f"({cell('0.005', '0.005')[0]:.0f} to {cell('0.005', '0.005')[1]:.0f} and {cell('0.02', '0.0')[0]:.1f} to {cell('0.02', '0.0')[1]:.0f} by the last crossing)"),
        ("E17 cost", f"{cost[0]:.1f} to {cost[2]:.1f} decades, with a median of {cost[1]:.1f}"),
        ("E17 Section 3.9", f"at least {lo(anyc):.2f} decade short"),
        ("E17 Section 3.9, levels", f"in {H['eight terms, noisy slices where any method reaches 50 % at Da >= 10']} of the 72 conditions with noise some method"),
        ("E17 conclusions", f"the gap was still at least {lo(anyc):.2f} decade (post hoc)"),
        ("E17 fitted against last level", f"In {B5['by more than 0.25 decade']} of these the fitted boundary lies more than 0.25 decade below the last level with success; in the other nine"),
        ("E17 rise, both readings", f"(the median is {r33['min_med_max'][1]:.2f} decade in the {r33['n']} conditions with both readings)"),
        ("E17 conclusions, rise", f"{rise['min_med_max'][1]:.2f} by the last 50{pc} crossing, which rose in {rise['n_up']} of {rise['n']}"),
        ("E17 conclusions, cost", f"({cost[0]:.1f} to {cost[2]:.1f} by the last crossing)"),
    ]
    up8, n8 = H["eight terms, last crossing more than 0.25 decade above the fitted boundary, 72"]
    e15 = H["E15, 90 inexact slices, last crossing"]
    esi += [
        ("E17 E15", f"or {lo(e15):.2f} decades by the last crossing defined below ({e15['n']} slices)"),
        ("E17 bands", f"{L['bands_fitted']} of the {L['n_fitted']} slices with a fitted five-term boundary"),
        ("E17 eight terms", f"above the fitted boundary in {up8} of {n8} slices"),
        ("E17 rise", f"by {r33['min_med_max'][0]:.2f} to {r33['min_med_max'][2]:.2f} decades (median {r33['min_med_max'][1]:.2f}); across all {rise['n']} slices in which both have a last crossing the median rise was {rise['min_med_max'][1]:.2f} decade"),
        ("E17 fall", f"it fell by {-rise['min_med_max'][0]:.2f} decade"),
        ("E17 identifiability", f"at {lo(V['any|last_crossing, identifiability read the same way']):.2f} decade ({lo(anyc):.2f} against the fitted one)"),
        ("E17 last levels", "half a decade) in one of them"),
        ("E17 levels", f"coincided in {lv['0']} slices, were one level apart in {lv['1']} and two apart in four"),
        ("E17 successes", f"identifiable in {k2[0]} slices and equal to it in three"),
    ]
    ex = json.load(open(os.path.join(ROOT, "results", "p2_e16_summary.json"), encoding="utf-8"))["slices"]["sigma=0.02|eps=0.0|step|pe=1.0"]["lin5"]
    m7 = json.load(open(os.path.join(ROOT, "results", "p2_extra_m7.json"), encoding="utf-8"))["rows"]
    pysr = lambda c: sum(bool(m7[f"{c}|{r}|m7|strong"]["success"]) for r in range(15, 60))
    e05 = [S[f"sigma=0.005|eps=0.005|step|pe={p}"]["any"] for p in ("0.2", "1.0", "5.0")]
    vd = json.load(open(os.path.join(ROOT, "results", "p2_verdicts.json"), encoding="utf-8"))["H2b"]
    sr = [v for k, v in vd.items() if k in S and v["best_method"] == "m7|strong"]
    oracle = H["errors-in-variables, all 96 slices: where at least half succeed"]
    o3 = json.load(open(os.path.join(ROOT, "results", "p2_o3_ident.json"), encoding="utf-8"))["rows"]
    seen = {}
    for k, v in o3.items():
        c, s, e, _ = k.split("|")
        iso, law, _, da = c.split("_")
        if law == "L1":
            seen.setdefault(f"sigma={s}|eps={e}|{iso}|pe=1.0", {}).setdefault(float(da[2:]), []).append(v["identifiable"])
    beyond = [max(d for d, x in f.items() if 2 * sum(x) >= len(x)) / S[k]["any"]["last_level"] for k, f in seen.items()]
    o1 = json.load(open(os.path.join(ROOT, "results", "p2_o1.json"), encoding="utf-8"))["rows"]
    checks += [
        ("symbolic regression competed in eight slices and was selected in four without a fitted boundary", sum(v["ran_m7"] for v in S.values()) == 8 and [v["da_disc"] for v in sr] == [None] * 4),
        ("errors-in-variables: 50 % in six Langmuir slices at 0.5 % noise, only at Da 31.6, 23 to 45 of 45", len(oracle) == 6 and all(k.startswith(("sigma=0.005|eps=0.0|langmuir", "sigma=0.005|eps=0.005|langmuir")) and [round(float(d), 1) for d in x] == [31.6] for k, x in oracle.items())
         and (round(45 * min(y for x in oracle.values() for y in x.values())), max(y for x in oracle.values() for y in x.values())) == (23, 1.0)),
        ("outlet: higher level in seven of eight slices, equal in one", len(beyond) == 8 and sorted(x > 1.01 for x in beyond) == [False] + [True] * 7 and abs(min(beyond) - 1) < 1e-2),
        ("strong-form best subset: no success without noise", not any(v["success"] for k, v in o1.items() if k.endswith("|best_subset|strong") and k.split("|")[1] == "0.0")),
        ("bands: 24 five-term, 15 with the last level above; 12 of 13 in the main test", (B5["bands with a fitted boundary"], B5["last level above it"], B5["by more than 0.25 decade"], B8["bands with a fitted boundary"], B8["last level above it"]) == (24, 15, 15, 13, 12)),
        ("E17: one step or more between the last levels", min(map(int, one)) == 1 and one["1"] == 1 and sum(one.values()) == 36),
        ("E17: discovery first in all 36 and 44", ew(anyc) == ew(anyl) == {"before": 36} and ew(N["any|last_crossing"]) == {"before": 44}),
        ("E17: one slice without 50 % at any level", len(H["37: no method reaches 50 % at any level"]) == 1),
        ("E17: two levels apart in four, never the other way", lv["2"] == 4 and len(lv) == 3 and k2[1] == 3 and k2[2] == 0),
        ("E17: seven more five-term conditions reach 50 %", L["n_last"] - L["n_fitted"] == 7 and L["bands"] - L["bands_fitted"] == 7),
        ("E17: words of the best five-term method", ew(L["any_last_crossing"]["all"]) == {"before": 56, "with": 8, "after": 1}),
        ("E17: five-term gaps at 2 % noise about 1.6 (fitted) and 1.0", all(round(m(f"sigma=0.02|eps={e}", "five fitted"), 1) == 1.6 and round(m(f"sigma=0.02|eps={e}", "five last"), 1) == 1.0 for e in ("0.0", "0.005"))),
        ("E17: five-term gaps at 5 % noise about 1.7 or more", min(q5) > 1.7),
        ("E17: no method above Da 31.6 with eight terms and noise", abs(H["eight terms, highest last level and last crossing of any method, 72"][0] - 31.6) < .1),
        ("E17: weak ensemble at 0.5 % noise and isotherm error, step", [x["method"] for x in e05] == ["ensemble|weak"] * 3 and [round(x["last_level"], 1) for x in e05] == [3.2, 3.2, 31.6]),
        ("E17: weak ensemble 1.4 below (step, Pe 19, 0.5 % noise)", S["sigma=0.005|eps=0.0|step|pe=5.0"]["any"]["method"] == "ensemble|weak"),
        ("E17: example of a band", [round(x, 2) for x in list(ex["fraction"].values())[:7]] == [0, .22, .96, 1, 1, .71, .09] and round(ex["da"], 1) == 2.2),
        ("symbolic regression at Da 10 and 2 % noise", (pysr("step_L1_pe1_da10|0.02|0.0"), pysr("langmuir_L1_pe1_da10|0.02|0.0")) == (44, 1)),
    ]


def figure_list():
    """paper2_dd/FIGURES.md: the script and the data files behind every figure, from the provenance files."""
    import json
    main = B.strip_comments(open(os.path.join(HERE, "main_dd.tex"), encoding="utf-8").read())
    esi = B.strip_comments(open(os.path.join(HERE, "esi_figs.tex"), encoding="utf-8").read())
    rows = []
    for pre, t in (("Fig. ", main), ("Fig. S", esi)):
        for i, inc in enumerate(re.findall(r"includegraphics(?:\[[^]]*\])?\{([^}]*)\}", t), 1):
            p = json.load(open(os.path.join(ROOT, "paper2_cs", os.path.splitext(inc)[0] + ".prov.json"), encoding="utf-8"))
            src = ", ".join(f"`{x}`" for x in p["inputs"]) or "none (a drawn scheme)"
            rows.append(f"| {pre}{i} | `{p['script']}` | {src} |")
    open(os.path.join(HERE, "FIGURES.md"), "w", encoding="utf-8", newline="\n").write(
        "# Script and data files behind every figure\n\nWritten by `paper2_dd/build_dd.py` from the provenance file saved with each figure "
        "(`paper2_cs/figures/*.prov.json`, which also hold the SHA-256 of every input).\n\n| Figure | Script | Data files |\n|---|---|---|\n" + "\n".join(rows) + "\n")
    return len(rows)


def main():
    parts = [open(os.path.join(HERE, p), encoding="utf-8").read() for p in
             ("part1_front.tex", "part2_methods.tex", "part3_results.tex", "part4_end.tex")]
    open(os.path.join(HERE, "main_dd.tex"), "w", encoding="utf-8").write("".join(parts))
    for tool in ("make_esi_cs.py", "refs_rsc_p2.py"):
        r = run([sys.executable, os.path.join(HERE, "tools", tool)])
        print(r.stdout.strip())
        if r.returncode:
            fail("G1", f"{tool}: {r.stdout[-800:]} {r.stderr[-800:]}")
    lib_main, lib_esi, lib_checks = library_numbers()   # also writes esi_tab_library.tex, before the ESI is compiled
    for desc, ok in lib_checks:
        if not ok:
            fail("G3", f"library tests: statement not supported by the results: {desc}")
    if figure_list() != 18:
        fail("G10", "FIGURES.md does not list 9 + 9 figures")
    os.chdir(HERE)
    for doc in ("main_dd.tex", "esi_dd.tex"):
        try:
            r = subprocess.run([TECTONIC, "-X", "compile", "--keep-logs", doc], capture_output=True, text=True)
        except FileNotFoundError:
            fail("G2", f"tectonic not found ({TECTONIC!r})")
            break
        log = r.stdout + r.stderr
        if r.returncode or re.search(r"^error|undefined", log, re.M | re.I):
            fail("G2", f"{doc}: " + "; ".join(l for l in log.splitlines() if re.search("error|undefined", l, re.I))[:600])
        texlog = open(doc[:-4] + ".log", encoding="utf-8", errors="replace").read()
        und = re.findall(r"(?:Citation|Reference) `([^']*)' on page \d+ undefined", texlog)
        if und:
            fail("G2", f"{doc}: undefined citation(s) or reference(s) in the log: {sorted(set(und))}")
        over = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt too wide\)", texlog)]
        if any(x > 2.0 for x in over):
            fail("G2", f"{doc}: overfull box(es) of {', '.join(f'{x:.0f}' for x in over if x > 2)} pt")
    tex = open("main_dd.tex", encoding="utf-8").read()
    esi = "".join(open(f, encoding="utf-8").read() for f in ("esi_body.tex", "esi_note_s4.tex", "esi_note_s5.tex", "esi_figs.tex"))
    body, esi_body = B.strip_comments(tex), B.strip_comments(esi)
    flat, esi_flat = B.norm(body), B.norm(esi_body)
    cwd = os.getcwd()
    os.chdir(os.path.join(ROOT, "paper2"))
    try:
        binds, si_binds = B.bindings(), B.si_bindings()
    finally:
        os.chdir(cwd)
    # Bindings whose sentence was reworded for this version: the new wording is accepted only if it appears in the
    # text AND carries every number of the binding's recomputed literal (so the number is still checked).
    reworded = {
        "H2b gap range (Results)": "The gap between the fitted boundaries was 1.6 to 3.7 decades of",
        "H2b gap range (abstract)": "the pre-registered boundaries lay 1.6 to 3.7 decades of the",
        "H2b slices with a verdict (abstract)": "Of the 96 slices, 37 had both",
        "E11 gaps (abstract)": "Discovery still failed first by 0.7 to 2.0 decades with about 2,000",
        "E11 slices with both (Introduction)": "Discovery still failed first in the three slices with both boundaries",
        "S1 above every noisy boundary": "above every fitted discovery boundary found here with noise",
        "M1 successes": "recovered the law in one of its nine fits",
        "best subset weak vs noise at 2 % isotherm error (counts in SI Note 3)":
            "With 2" + BS + "," + BS + "% isotherm error and no noise, weak-form best-subset selection fitted the error "
            "with extra terms",
    }
    for desc, lit in binds:   # a methods passage moved to ESI Note S4 keeps its numbers there
        if B.norm(relabel(lit)) in flat or B.norm(relabel(lit)) in esi_flat:
            continue
        alt = reworded.get(desc)
        nums = re.findall(r"\d+(?:[.,]\d+)*", lit)
        if alt and B.norm(alt) in flat and all(n in alt for n in nums):
            continue
        fail("G3", f"{desc}: expected {relabel(lit)!r} in the main text or the ESI")
    for desc, lit in lib_main:
        if B.norm(lit) not in flat:
            fail("G3", f"{desc}: expected {lit!r} in the main text")
    for desc, lit in lib_esi:
        if B.norm(lit) not in esi_flat:
            fail("G3", f"ESI {desc}: expected {lit!r}")

    def esi_form(lit):   # the ESI's labels and its few reworded phrases (tools/make_esi_cs.py)
        lit = relabel(lit)
        for a, b in CS_WORDING:
            lit = lit.replace(a, b)
        return lit
    for desc, lit in si_binds:
        if B.norm(esi_form(lit)) not in esi_flat:
            fail("G3", f"ESI {desc}: expected {esi_form(lit)!r}")
    for name, txt in (("main", body), ("ESI", esi_body)):
        for p in re.split(r"\n\s*\n", txt):
            if re.match(r"[a-z0-9]", p.strip()):
                fail("G3", f"{name}: paragraph starts mid-sentence: {p.strip()[:80]!r}")
    abst = body[body.index(BS + "begin{abstract}") + 16:body.index(BS + "end{abstract}")]
    aw, aws = len(abst.split()), B.strict_words(abst)
    if not (50 <= min(aw, aws) and max(aw, aws) <= 250):
        fail("G4", f"abstract {aw} words ({aws} strict), RSC asks 50-250")
    title = re.search(r"%TITLE\n(.*?)\n", tex).group(1)
    if len(title.split()) > 20:
        fail("G4", f"title has {len(title.split())} words")
    nd = tex.count("—") + body.count("---")
    if nd > 5:
        fail("G6", f"{nd} em dashes")
    banned = [r"\bthe first to\b", r"\bnovel\b", r"\bgroundbreaking\b", r"\bparadigm\b", r"\bunprecedented\b",
              r"\bdramatic(ally)?\b", r"\bdrastic(ally)?\b", r"\bremarkabl[ey]\b", r"\bstriking(ly)?\b",
              r"\bseamless(ly)?\b", r"\bleverag(e|es|ing)\b", r"\butiliz(e|es|ing)\b", r"\bdelv(e|es|ing)\b",
              r"\bcrucial\b", r"\bpivotal\b", r"\bstate-of-the-art\b", r"\bit is worth noting\b",
              r"\binterestingly\b", r"\bnotably\b", r"\bproves?\b", r"\bsignificantly\b"]
    for name, text in (("main", body), ("ESI", esi_body)):
        for b in banned:
            for m in re.finditer(b, text, re.I):
                fail("G7", f"{name}: banned phrase {m.group(0)!r}")
        for p in ("PENDING", "VERIFY", "[CHECK", "TODO", "XXX", "ZENODO_CS"):
            if p in text:
                fail("G8", f"{name}: placeholder {p}")
    first = []
    after_abstract = body[body.index(BS + "begin{abstract}"):]   # the ESI footnote lists S1--S9 as a range
    for grp in re.findall(r"Figs?\.~(S\d+(?:(?:,~?|[~\s]and~|--)S\d+)*)", after_abstract):
        for n in (int(x) for x in re.findall(r"S(\d+)", grp)):
            if n not in first:
                first.append(n)
    if first != list(range(1, 10)):
        fail("G9", f"ESI figures first cited in the order {first}, expected S1..S9 each cited")
    sys.path.insert(0, ROOT)
    from p2_figstyle import check_prov
    os.chdir(ROOT)
    try:
        for src, txt in (("main", body), ("ESI", esi_body)):
            for inc in re.findall(re.escape(BS) + r"includegraphics(?:\[[^]]*\])?\{([^}]*)\}", txt):
                stem = os.path.join("paper2_cs", os.path.splitext(inc)[0]).replace(BS, "/")
                if not os.path.exists(stem + ".pdf"):
                    fail("G10", f"{src}: missing figure {inc}")
                    continue
                import json
                prov = json.load(open(stem + ".prov.json", encoding="utf-8"))
                if prov.get("target") != "rsc":
                    fail("G10", f"{inc}: drawn for target {prov.get('target')!r}, not rsc")
                bad = check_prov(stem + ".prov.json")
                if bad:
                    fail("G10", f"{inc}: " + "; ".join(bad))
    finally:
        os.chdir(HERE)
    for sec in ("Introduction", "Methods", "Results and discussion", "Conclusions", "Author contributions",
                "Conflicts of interest", "Data availability", "Acknowledgements"):
        if not re.search(re.escape(BS) + r"section\*?\{" + re.escape(sec) + r"\}", body):
            fail("G11", f"section {sec!r} missing")
    ack = body[body.index(BS + "section*{Acknowledgements}"):]
    if not re.search(r"Claude Opus", ack):
        fail("G11", "Acknowledgements do not name the AI tool and model")
    meth = body[body.index(BS + "section{Methods}"):body.index(BS + "section{Results and discussion}")]
    if not re.search(r"prompt", meth, re.I):
        fail("G11", "Methods do not describe the prompts of the AI tool")
    main_text = body[body.index(BS + "section{Introduction}"):body.index(BS + "section*{Author contributions}")]
    nfig = len(re.findall(re.escape(BS) + r"begin\{figure\}", main_text))
    ntab = len(re.findall(re.escape(BS) + r"begin\{table\}", main_text))
    neq = len(re.findall(re.escape(BS) + r"begin\{equation\}", main_text))
    prose = re.sub(re.escape(BS) + r"begin\{(figure|table)\}.*?" + re.escape(BS) + r"end\{(figure|table)\}", " ", main_text, flags=re.S)
    nesi = len(re.findall(r"(Figs?\.~S\d|Tables?~S\d|Notes?~S\d)", prose))
    print(f"abstract {aw} words ({aws} strict); em dashes {nd}; ESI figures cited {first}")
    print(f"main text: {B.rendered_words(prose)} words (prose, without captions and tables); figures {nfig}; tables {ntab}; "
          f"numbered equations {neq}; pointers to the ESI in the prose {nesi}")
    if FAIL:
        print("BUILD FAILED")
        for f in FAIL:
            print("  " + f)
        sys.exit(1)
    print("BUILD OK: all gates passed")


if __name__ == "__main__":
    main()
