"""Second version of the Digital Discovery text (2026-12-26): framing changes after an editor-style review.

No result, figure or verdict changes. Every replacement must match exactly once (whitespace-insensitive); otherwise
nothing is written.    python paper2_dd/tools/edits_dd2.py
"""
import os, re, sys
DD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(DD)
EDITS = {"part1_front.tex": [], "part2_methods.tex": [], "part3_results.tex": [], "part4_end.tex": []}
def E(f, old, new):
    EDITS[f].append((old, new))

ABSTRACT = r"""\begin{abstract}
Machine-learning methods for equation discovery are increasingly used to propose kinetic laws directly from data.
Recovering a law can be expected to need more information than fitting its coefficient; how much more, and what sets the
difference, is rarely measured. Here, the two tasks were compared in a pre-registered computational benchmark
with a known answer: simulated adsorption columns governed by the linear-driving-force law, observed with noise and
with error in the separately measured isotherm. Sparse regression, symbolic regression and a neural-network pipeline
were asked to recover the law, and a standard statistical test (profile likelihood) asked whether its rate constant could be
estimated within a factor of two from the same data. Both limits could be located in 37 of 96 conditions. In all 37,
discovery failed first, by 1.6 to 3.7 decades of the Damk\"ohler number, and still by 0.9 to 2.9 decades when the rate
constant had to be known within 10\,\%. The isotherm was the critical input: an error of 0.5\,\% in it harmed discovery
more than quadrupling the noise did, because it biases the coefficient ratio that discovery must recover, while a
one-parameter fit absorbs it. Near equilibrium the two terms of the law also become almost collinear. The fitted rate
constant was precise rather than exact: its 95\,\% intervals contained the true value in only about 10\,\% of the fits.
A well-determined rate constant is therefore not evidence that the data could have revealed the law.
\end{abstract}"""

# ------------------------------------------------------------ Introduction
E("part1_front.tex", r"""A good fit with a narrow interval on
$k$ is then read as support for the law itself. This reading has known weaknesses.""",
r"""A good fit with a narrow interval on
$k$ can then be taken as support for the law itself. This reading would have known weaknesses.""")

E("part1_front.tex", r"""For
adsorption, one study trained a neural uptake term on noisy outlet curves at one rate and one noise level, with the
isotherm given exactly; its readout held an extra constant for a Langmuir isotherm and the exact LDF form for a Sips
isotherm.\cite{santana2023} That study did not test whether its result holds at other rates, at other noise levels or
with an imperfect isotherm.""",
r"""For chemical reaction networks, it has been noted
that sparse regression by thresholding tends to prune slow processes when rate constants differ by orders of
magnitude.\cite{palmabanos2026} For adsorption, one study trained a neural uptake term on noisy
outlet curves of columns governed by three kinetic laws, at one rate and one noise level, with the isotherm given
exactly.\cite{santana2023} It reported that the polynomials read out by sparse and symbolic regression resembled the
true kinetics, most closely for the LDF law. With a Sips isotherm, symbolic regression returned the exact LDF form; the
sparse readout, and both readouts with a Langmuir isotherm, held an extra constant. For the Vermeulen law the uptake
rate was underestimated although the breakthrough curves were fitted well, so a good fit did not certify the kinetics
there either. That study did not test whether its result holds at other rates, at other noise levels or with an imperfect
isotherm.""")

E("part1_front.tex", r"""Discovery has been tied to
identifiability by keeping only identifiable models,\cite{massonis2023} and identifiability has been extended from
parameters to unknown functions.\cite{loman2026} These studies show that discovery can fail; they do not measure how
much more data discovery needs than estimation of the same law, or where in the operating range of a chemical
process the two part.""",
r"""Discovery has been tied to
identifiability by keeping only identifiable models,\cite{massonis2023} and identifiability has been extended from
parameters to unknown functions.\cite{loman2026}

Four recent studies come closest to the present question. One changed only the dynamical regime of the data and showed
that equations are poorly recovered from data at a fixed point even when the library holds only the true terms, and that
equations without any true term can predict held-out data perfectly.\cite{gallo2026} Another found that as few as two or
three correlated terms can make sparse regression ill-conditioned.\cite{feng2026} A Monte Carlo study showed that
a single trajectory may not determine a unique equation, and that coefficients can be identifiable in principle but not
in practice.\cite{kohan2026} In a benchmark of biological systems, accurate trajectories did not guarantee that the
reaction mechanism had been recovered.\cite{rao2026}

It is therefore to be expected that discovery fails before estimation of the same law does: choosing the terms and
fitting them asks more of the data than fitting one coefficient. These studies do not measure how much more, what sets
the difference when part of the law is a separately measured function, or where in the operating range of a chemical
process the two part.""")

E("part1_front.tex", r"""and profile likelihood\cite{raue2009} tested whether $k$ could be estimated
from the same observations. The contribution""",
r"""and profile likelihood\cite{raue2009} tested whether $k$ could be estimated
from the same observations. Throughout, \emph{identifiable} means that the 95\,\% interval of $k$ lies within a factor of
two of the true value; it is a statement about precision and does not require the interval to contain that value. The
contribution""")

# ------------------------------------------------------------ Methods
E("part2_methods.tex", r"""readout fails; open: its Sips readout succeeds)""", r"""readout fails; open: its symbolic Sips readout succeeds)""")
E("part2_methods.tex", r"""assumed molecular diffusivity $D_m = 2.5\times10^{-5}$\,m$^2$\,s$^{-1}$.
with the default $D_L$ multiplied by 0.2, 1 and 5, which gives $\Pe$ of about 470, 94 and 19.""",
r"""assumed molecular diffusivity $D_m = 2.5\times10^{-5}$\,m$^2$\,s$^{-1}$.
The default $D_L$ was multiplied by 0.2, 1 and 5, which gives $\Pe$ of about 470, 94 and 19.""")
E("part2_methods.tex", r"""most recently the Claude Opus 5.5 model""", r"""most recently the Claude Opus 5.6 model""")

# ------------------------------------------------------------ Results and discussion
E("part3_results.tex", r"""The 37 slices come
from six ground-truth families, so they are not independent.""",
r"""The 37 slices come
from six ground-truth families, so they are not independent, and most of them have an accurate isotherm: only three have
a 2\,\% isotherm error and none has 5\,\%.""")

E("part3_results.tex", r"""an easier task than open
discovery, yet its boundary still lay 0.6 to 1.5 decades below the identifiability boundary (0.4 to 0.7
with 2,000 observations), so the gap
is not an artefact of comparing regression with likelihood.""",
r"""an easier task than open
discovery, yet its boundary still lay 0.6 to 1.5 decades below the identifiability boundary (0.4 to 0.7
with 2,000 observations). The gap therefore does not come only from comparing regression with likelihood. Part of this
second boundary is numerical, however: from $\Da = 100$ on, and for the step isotherm already at $\Da = 31.6$, a wrong
law was still preferred when the forcing was free of noise, and at $\Da = 100$ finer sampling of noise-free data
restored the LDF law (Note~S1). It should be read as a limit of the choice at this sampling, not as a fundamental one.""")

E("part3_results.tex", r"""Under the rule used here its Langmuir readout
(the LDF terms plus a constant) fails, but its Sips readout, $0.198\,\qs - 0.200\,q$, succeeds, in one unreplicated
realisation of a different model.""",
r"""Under the rule used here its Langmuir readouts and its sparse
Sips readout (the LDF terms plus a constant) fail, but its symbolic Sips readout, $0.198\,\qs - 0.200\,q$, succeeds, in
one unreplicated realisation of a different model.""")

# ------------------------------------------------------------ Conclusions
E("part4_end.tex", r"""\item Discovery of the law failed before the rate constant stopped being identifiable in every condition where both
limits were found, by 1.6 to 3.7 decades of the Damk\"ohler number at 200 observations per run, and still by 0.7 to
2.0 decades with about 2,000 in the three slices re-run with both boundaries.""",
r"""\item Discovery of the law failed before the rate constant stopped being identifiable in every condition where both
limits were found (37 of 96), by 1.6 to 3.7 decades of the Damk\"ohler number at 200 observations per run, and still by 0.7 to
2.0 decades with about 2,000 in the three slices re-run with both boundaries. The direction was to be expected; the
size of the gap was not known. It depends on the precision asked of the rate constant and falls to 0.9 to 2.9 decades when
the interval must lie within 10\,\% of the true value.""")

E("part4_end.tex", r"""\item At this sampling the published physisorbent packed beds examined operate beyond every discovery boundary found;
reports of equation discovery""",
r"""\item At 200 observations per run the published physisorbent packed beds examined operate beyond every discovery
boundary found; with 2,000 observations and 0.5\,\% noise, discovery reached the lower end of their range. Reports of
equation discovery""")

E("part4_end.tex", r"""most recently the Claude Opus 5.5 model""", r"""most recently the Claude Opus 5.6 model""")

# ------------------------------------------------------------ references
BIB = r"""
\bibitem{palmabanos2026} Manuel Palma Banos, Joel D. Kress, Rigoberto Hernandez, Galen T. Craven, Stoichiometrically-informed symbolic regression for extracting chemical reaction mechanisms from data, Digital Discovery, vol. 5, 2325-2341 (2026). \href{https://doi.org/10.1039/d5dd00470e}{doi:10.1039/d5dd00470e}.

\bibitem{feng2026} Yuxiang Feng, Niall M. Mangan, Manu Jayadharan, Ill-conditioning in dictionary-based dynamic-equation learning: a systems biology case study, arXiv preprint arXiv:2603.11330 (2026). \href{https://arxiv.org/abs/2603.11330}{arXiv:2603.11330}.

\bibitem{kohan2026} Leila Mirsaleh Kohan, Maia Martcheva, Necibe Tuncer, Can dynamical systems be uniquely identified from time-series data? A study of identifiability and uncertainty quantification in data-driven dynamical system identification, arXiv preprint arXiv:2612.22495 (2026). \href{https://arxiv.org/abs/2612.22495}{arXiv:2612.22495}.

\bibitem{rao2026} Heng Rao, Dan Gao, Benjamin J. Hoffman, Yu Gu, Zhenghao Liu, Ge Yu, Yang Cao, Minghan Chen, SysBio-SR: benchmarking symbolic regression for trajectory fidelity and mechanism recovery in systems biology, arXiv preprint arXiv:2611.34106 (2026). \href{https://arxiv.org/abs/2611.34106}{arXiv:2611.34106}.

"""
MANUAL = r'''    "feng2026": "Y. Feng, N. M. Mangan and M. Jayadharan, Ill-conditioning in dictionary-based dynamic-equation learning: "
                "a systems biology case study, " + BS + "textit{arXiv}, 2026, preprint, arXiv:2603.11330, "
                "DOI: 10.48550/arXiv.2603.11330.",
    "kohan2026": "L. M. Kohan, M. Martcheva and N. Tuncer, Can dynamical systems be uniquely identified from time-series "
                 "data? A study of identifiability and uncertainty quantification in data-driven dynamical system "
                 "identification, " + BS + "textit{arXiv}, 2026, preprint, arXiv:2612.22495, DOI: 10.48550/arXiv.2612.22495.",
    "rao2026": "H. Rao, D. Gao, B. J. Hoffman, Y. Gu, Z. Liu, G. Yu, Y. Cao and M. Chen, SysBio-SR: benchmarking symbolic "
               "regression for trajectory fidelity and mechanism recovery in systems biology, " + BS + "textit{arXiv}, 2026, "
               "preprint, arXiv:2611.34106, DOI: 10.48550/arXiv.2611.34106.",
'''


def ws(p):
    return re.compile(r"\s+".join(re.escape(w) for w in p.split()))


def main():
    bad, out = [], {}
    for f, edits in EDITS.items():
        p = os.path.join(DD, f)
        t = open(p, encoding="utf-8").read()
        if f == "part1_front.tex":
            a = re.compile(r"\\begin\{abstract\}.*?\\end\{abstract\}", re.S)
            if len(a.findall(t)) != 1:
                bad.append("abstract")
            t = a.sub(lambda m: ABSTRACT, t)
        for old, new in edits:
            n = len(ws(old).findall(t))
            if n != 1:
                bad.append(f"{f}: {n} matches: {old[:70]!r}")
                continue
            t = ws(old).sub(lambda m: new, t)
        out[p] = t
    p = os.path.join(ROOT, "paper2", "bib_p2.tex")
    t = open(p, encoding="utf-8").read()
    end = "\\end{thebibliography}"
    if t.count(end) != 1 or "palmabanos2026" in t:
        bad.append("bib_p2.tex")
    out[p] = t.replace(end, BIB.lstrip("\n") + end)
    p = os.path.join(DD, "tools", "refs_rsc_p2.py")
    t = open(p, encoding="utf-8").read()
    k = '    "liu2024": "Z. Liu'
    if t.count(k) != 1:
        bad.append("refs_rsc_p2.py")
    out[p] = t.replace(k, MANUAL + k)
    if bad:
        print("NOT WRITTEN"); print("\n".join(bad)); return 1
    for p, t in out.items():
        open(p, "w", encoding="utf-8", newline="\n").write(t)
    print("written", sum(map(len, EDITS.values())) + 1, "text edits and 4 references")
    return 0


if __name__ == "__main__":
    sys.exit(main())
