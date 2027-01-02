"""Write paper2_cs/esi_body.tex and paper2_cs/esi_figs.tex for the Chemical Science version.

The ESI text stays single-sourced: esi_body.tex is paper2/supplementary.tex with RSC-style labels
(Supplementary Table N -> Table SN, Supplementary Note N -> Note SN, Extended Data Fig. N -> Fig. SN), and
esi_figs.tex holds the nine former Extended Data figures as Figs. S1-S9 with their captions copied from
paper2/article.tex, drawn at RSC widths (paper2_cs/figures/). Nothing else in the text is changed; the build
(paper2_cs/build_cs.py) checks the SI numbers against the results files as the Nature build does.

    python paper2_dd/tools/make_esi_cs.py
"""
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
CS = os.path.dirname(HERE)
ROOT = os.path.dirname(CS)
BS = chr(92)


# Digital Discovery numbering, in order of first citation in the article: Extended Data 9 (as-run results) -> Fig. S1,
# 1-5 -> S2-S6, 7-8 -> S7-S8, 6 (the second system) -> S9
ED_TO_S = {"9": "1", "1": "2", "2": "3", "3": "4", "4": "5", "5": "6", "6": "9", "7": "7", "8": "8"}


def relabel(t):
    t = re.sub(r"Supplementary(\s+|~)Table(\s+|~)(\d)", lambda m: "Table" + m.group(2) + "S" + m.group(3), t)
    t = re.sub(r"Supplementary(\s+|~)Notes(\s+|~)(\d)(\s+and(?:\s+|~))(\d)",
               lambda m: "Notes" + m.group(2) + "S" + m.group(3) + m.group(4) + "S" + m.group(5), t)
    t = re.sub(r"Supplementary(\s+|~)Note(\s+|~)(\d)", lambda m: "Note" + m.group(2) + "S" + m.group(3), t)
    t = re.sub(r"Extended(\s+|~)Data(\s+|~)Figs\.(\s+|~)(\d)(\s+and(?:\s+|~))(\d)",
               lambda m: "Figs." + m.group(3) + "S" + m.group(4) + m.group(5) + "S" + m.group(6), t)
    t = re.sub(r"Extended(\s+|~)Data(\s+|~)Fig\.(\s+|~)(\d)", lambda m: "Fig." + m.group(3) + "S" + ED_TO_S[m.group(4)], t)
    return t


# Wording changed for the Chemical Science ESI only (paper2/supplementary.tex, the frozen Nature SI, is untouched).
CS_WORDING = [
    ("(Fig.~4, read off)", "(their Fig.~4, read off)"),
    ("(Fig.~10, read off)", "(their Fig.~10, read off)"),
    ("correlation (Table~7)", "correlation (their Table~7)"),
    ("breakthrough (Table~6)", "breakthrough (their Table~6)"),
    ("breakthrough (Table~8)", "breakthrough (their Table~8)"),
    ("(Table~6) & 7.6", "(their Table~6) & 7.6"),
    ("Declared after a review of the target journal's editorials, which name missing recent methods as the most\n"
     "frequent referee request. PSE (Ruan et al., Nat. Comput. Sci. 6, 53--66, 2026;",
     "Declared after an independent AI-assisted review, which noted that recent methods were missing. PSE (ref.~" + BS
     + "citenum{ruan2026};"),
    (BS + "begin{table}[htbp]\n" + BS + "centering\n" + BS + "footnotesize\n" + BS + "textbf{Table S2.}",
     BS + "begin{table}[!htbp]\n" + BS + "centering\n" + BS + "footnotesize" + BS + "renewcommand{" + BS + "arraystretch}{0.92}\n" + BS + "textbf{Table S2.}"),
    ("Declared after an independent review asked whether the gap survives", "Declared after an independent AI-assisted review asked whether the gap survives"),
    ("The Discussion places real columns on the map", "Section~3.9 of the article places real columns on the map"),
    ("only after the verdicts (Discussion; its", "only after the verdicts (Section~3.9 of the article; its"),
    ("Bi-level identification (Li et al., Nat. Comput. Sci. 5, 456--466, 2025) was not run (Methods).",
     "Bi-level identification (ref.~" + BS + "citenum{li2025bilevel}) was not run (Note~S4)."),
]


def main():
    sup = open(os.path.join(ROOT, "paper2", "supplementary.tex"), encoding="utf-8").read()
    body = relabel(sup)
    for a, b in CS_WORDING:
        assert a in body, a
        body = body.replace(a, b)
    left = re.findall(r"Supplementary\s+(?:Table|Note|Fig)|Extended\s+Data", re.sub(r"(?m)(?<!\\)%.*$", "", body))
    assert not left, f"labels not converted: {left[:5]}"
    open(os.path.join(CS, "esi_body.tex"), "w", encoding="utf-8").write(
        "% written by paper2_dd/tools/make_esi_cs.py from paper2/supplementary.tex; do not edit by hand\n"
        + re.sub(r"(?m)^[ \t]*%.*\n", "", body))   # its source comments stay in paper2/supplementary.tex

    art = open(os.path.join(ROOT, "paper2", "article.tex"), encoding="utf-8").read()
    ed = art[art.index(BS + "renewcommand{" + BS + "figurename}{Extended Data Fig.}"):art.index(BS + "end{document}")]
    figs = re.findall(r"(" + re.escape(BS) + r"begin\{figure\}.*?" + re.escape(BS) + r"end\{figure\})", ed, flags=re.S)
    assert len(figs) == 9, f"expected 9 Extended Data figures, found {len(figs)}"
    out = ["% written by paper2_dd/tools/make_esi_cs.py from the Extended Data of paper2/article.tex; do not edit",
           BS + "renewcommand{" + BS + "thefigure}{S" + BS + "arabic{figure}}",
           BS + "setcounter{figure}{0}"]
    ed_no = lambda f: re.search(r"fig_ed(\d)", f).group(1)
    figs.sort(key=lambda f: int(ED_TO_S[ed_no(f)]))
    for f in figs:
        f = f.replace("[p]", "[htbp]").replace(BS + "makebox[" + BS + "textwidth][c]{", "{")
        f = re.sub(r"includegraphics\{(fig_ed[^}]*)\}", lambda m: "includegraphics{figures/" + m.group(1) + "}", f)
        out.append(relabel(f))
    open(os.path.join(CS, "esi_figs.tex"), "w", encoding="utf-8").write("\n\n".join(out) + "\n")
    print("wrote esi_body.tex and esi_figs.tex")


if __name__ == "__main__":
    main()
