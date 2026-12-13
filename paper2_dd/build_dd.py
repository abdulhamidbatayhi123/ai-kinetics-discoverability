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


def main():
    parts = [open(os.path.join(HERE, p), encoding="utf-8").read() for p in
             ("part1_front.tex", "part2_methods.tex", "part3_results.tex", "part4_end.tex")]
    open(os.path.join(HERE, "main_dd.tex"), "w", encoding="utf-8").write("".join(parts))
    for tool in ("make_esi_cs.py", "refs_rsc_p2.py"):
        r = run([sys.executable, os.path.join(HERE, "tools", tool)])
        print(r.stdout.strip())
        if r.returncode:
            fail("G1", f"{tool}: {r.stdout[-800:]} {r.stderr[-800:]}")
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
    esi = "".join(open(f, encoding="utf-8").read() for f in ("esi_body.tex", "esi_note_s4.tex", "esi_figs.tex"))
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
