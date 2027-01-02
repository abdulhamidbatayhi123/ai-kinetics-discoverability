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
        ("E16 wrong-ratio share (abstract)", f"ratio made up {P('full', 'only the pair', 1)}{pc} of the fits"),
        ("E16 median rise (abstract)", f"by a median of {a['min_med_max'][1]:.2f} decade"),
        ("E16 tally", f"law in {P('full', 'ok')}{pc} of its fits; {P('full', 'misses')}{pc} of the fits missed a true term and "
                      f"{P('full', 'adds')}{pc} added terms to the true pair"),
        ("E16 wrong ratio", f"Only {P('full', 'only the pair', 1)}{pc} returned the true pair"),
        ("E16 pair beyond", f"in {A['pair']['after']} of the {H['n_boundary_noisy']['pair']} conditions with a boundary, and at every level tested in the other five"),
        ("E16 rise", f"by at least {a['min_med_max'][0]:.2f} decade in all {a['n_both']} conditions where both libraries had one, with a "
                     f"median rise of {a['min_med_max'][1]:.2f} decade, and {H['n_boundary_noisy']['lin5']} of the 72 conditions had a boundary "
                     f"instead of {H['n_boundary_noisy']['full']}"),
        ("E16 accurate data", f"up to $" + BS + f"Da " + BS + f"approx {min(rng(low, 'lin5')):.0f}$ to {max(rng(low, 'lin5')):.0f}, against at most {max(rng(low, 'full')):.0f} with eight terms"),
        ("E16 median gaps", f"shrank to {med('sigma=0.005|eps=0.0')} and {med('sigma=0.005|eps=0.005')} decade"),
        ("E16 2 % noise", f"still only {min(rng(q2, 'lin5')):.1f} to {max(rng(q2, 'lin5')):.1f}, and at 5{pc} noise it stayed below 1"),
        ("E16 against identifiability", f"in {A['lin5']['before']} of the {H['n_boundary_noisy']['lin5']} conditions, and together with it in two"),
        ("E16 informative", f"informative in {sp['lin5']['informative']} of {sp['lin5']['successful']} with five terms and in "
                            f"{sp['full']['informative']} of {sp['full']['successful']} with eight, but in only {sp['pair']['informative']} of {sp['pair']['successful']} with two"),
        ("E15 counts", f"{sum(v['eq']['da'] is not None for v in inexact.values())} of the {len(inexact)} conditions with noise or isotherm error had a boundary instead of {sum(v['da_free'] is not None for v in inexact.values())}"),
        ("E15 gap", f"at least {math.floor(10 * min(g15)) / 10:.1f} decades before identifiability in all {len(g15)},"),
        ("E16 k-aware (abstract)", f"failed a median of {-kp['gap_min_med_max'][1]:.2f} decade before it"),
        ("E16 k right by level", f"{share('10.0')}{pc} had a fitted $k$ within a factor of two of the truth at $" + BS + f"Da = 10$, {share('31.622776601683793')}{pc} at 31.6, {share('100.0')}{pc} at 100 and none at 316"),
        ("E16 k-aware words", f"in {kp['against_identifiability']['before']} of the {kp['n']} conditions and together with it in {kp['against_identifiability']['with']}, by a median of {-kp['gap_min_med_max'][1]:.2f} decade"),
        ("E16 k-aware conclusions", f"in {kp['against_identifiability']['before']} of {kp['n']} conditions and together with it in {kp['against_identifiability']['with']} (post hoc)"),
        ("E16 k-aware, five terms", f"({kl['against_identifiability']['before']} and one of {kl['n']})"),
        ("E16 adequacy", f"rejected {100 * H['d_adequacy']['false_rejected']:.0f}{pc} of the wrong laws but also "
                         f"{100 - 100 * H['d_adequacy']['true_accepted']:.0f}{pc} of the right ones"),
        ("E16 isotherm error, five terms", f"approx {min(rng(low[1:], 'lin5')):.0f}$ to {max(rng(low[1:], 'lin5')):.0f}, while quadrupling the "
                                           f"noise lowered it to {min(rng(q2[:1], 'lin5')):.1f} to {max(rng(q2[:1], 'lin5')):.1f}"),
        ("E16 2 % isotherm error", f"about {min(two['langmuir']):.1f} to {max(two['langmuir']):.1f} for the Langmuir sorbent and "
                                   f"{min(two['step']):.0f} to {max(two['step']):.0f} for the step isotherm"),
        ("E16 same data, Section 3.9", f"up to $" + BS + "Da " + BS + f"approx {min(rng(low[1:], 'lin5')):.0f}$ to {max(rng(low[1:], 'lin5')):.0f}"),
        ("E16 conclusions", f"in all {a['n_both']} comparable conditions (median {a['min_med_max'][1]:.2f} decade)"),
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
        ("E15 gap", f"{s15['headline']['n_gap']} slices (median {-s15['headline']['gap_min_med_max'][1]:.2f} decades left)"),
        ("E15 inexact", f"the smallest gap is {min(g15):.2f} decades ({len(g15)} slices)"),
        ("E16 k-aware, two terms", f"in {kp['against_identifiability']['before']} of the {kp['n']} slices with noise, with it in {kp['against_identifiability']['with']} and after it in none (gap 0 to {-kp['gap_min_med_max'][0]:.2f} decade, median {-kp['gap_min_med_max'][1]:.2f})"),
        ("E16 k tally", f"{kt['10.0'][1]:,} of {kt['10.0'][0]:,} had such a $k$ at $" + BS + f"Da = 10$, {kt['31.622776601683793'][1]:,} of {kt['31.622776601683793'][0]:,} at 31.6, {kt['100.0'][1]} of {kt['100.0'][0]:,} at 100, and none of {kt['316.22776601683796'][0]:,} at 316 and {kt['1000.0'][0]:,} at 1,000"),
        ("E16 k-aware medians", f"become {-kl['gap_median_by_cell']['sigma=0.005|eps=0.0']['median']:.2f} (exact isotherm) and {-kl['gap_median_by_cell']['sigma=0.005|eps=0.005']['median']:.2f} decade"),
        ("E15 both", f"Of the {s15['headline']['n_gain']} slices with a boundary for both"),
        ("E15 share", f"decade ({100 * s15['headline']['share_gain_ge_tol']:.0f}{pc}, where"),
        ("E16 new Pe", f"in {n16} of {n16} slices, and over all three in {a['n_both']} of {a['n_both']}"),
        ("E16 tally 8", f"{x[0]}{pc} recovered the law, {x[1]}{pc} missed a true term, {x[2]}{pc} added terms to the true pair, {x[3]}{pc} returned"),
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
    return main, esi, checks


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
        "H2b slices with a verdict (abstract)": "Of the 96 slices, 37 had both",
        "E11 gaps (abstract)": "and still by 0.7 to 2.0 decades with about 2,000",
        "E11 slices with both (Introduction)": "Discovery still failed first in the three slices with both boundaries",
        "S1 above every noisy boundary": "above every discovery boundary found here with noise",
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
