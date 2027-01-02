"""RSC (Chemical Science) reference lists for the Chemical Science version of Paper 2.

    python paper2_cs/tools/refs_rsc_p2.py            # writes paper2_cs/refs_cs.tex, exits 1 on any problem
    python paper2_cs/tools/refs_rsc_p2.py --refresh  # re-fetch every Crossref record first

Source of truth for WHICH work each key means: paper2/bib_p2.tex (audited live for the Nature version; every
entry carries a DOI or a URL). Source of truth for HOW it is printed: the live Crossref record of that DOI
(api.crossref.org, no e-mail or mailto parameter), cached in paper2_cs/tools/crossref_cache.json so the build is
reproducible offline. Entries without a Crossref record (software, data, web pages) are written in MANUAL below,
from the bib_p2.tex text.

RSC style (rsc.org author guidelines for Chemical Science, read live 2026-12-01): Vancouver numbering in order of
first citation; "A. Name, B. Name and C. Name, Journal Title, year, volume, page/article number(s), DOI";
year bold and volume italic (RSC house style); journal abbreviations from CASSI (Crossref's short container title, which is the ISO 4 form, is used; where
Crossref has none the full title is printed, as the guidelines allow); article titles omitted for journal
articles; preprints "A. Name, ChemRxiv/arXiv, year, preprint, DOI"; data "A. Name, Repository, Title, year, DOI".
References cited only in the ESI are listed after those of the main text (as the guidelines allow), and the data
availability statement says so.

Checks (exit 1): every cited key exists in bib_p2.tex; every DOI entry has a cached Crossref record; the year,
volume and first page printed agree with the bib_p2.tex entry (which was audited live), or the difference is
listed in KNOWN_DIFF with its reason.
"""
import html
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CS = os.path.dirname(HERE)
ROOT = os.path.dirname(CS)
BS = chr(92)
CACHE = os.path.join(HERE, "crossref_cache.json")

# Entries with no Crossref record: printed from the bib_p2.tex text (checked live for the Nature version).
MANUAL = {
    "ruthven1984": "D. M. Ruthven, " + BS + "textit{Principles of Adsorption and Adsorption Processes}, Wiley, New York, 1984.",
    "cranmer2023": "M. Cranmer, Interpretable machine learning for science with PySR and SymbolicRegression.jl, "
                   + BS + "textit{arXiv}, 2023, preprint, arXiv:2305.01582, DOI: 10.48550/arXiv.2305.01582.",
    "gallo2026": "M. Gallo, F. Anselmi and P. Lazzari, The dynamics of discoverability: how trajectories and priors shape "
                 "equation recovery, " + BS + "textit{arXiv}, 2026, preprint, arXiv:2607.18490, DOI: 10.48550/arXiv.2607.18490.",
    "shumaylov2025": "Z. Shumaylov, P. Zaika, P. Scholl, G. Kutyniok, L. Horesh and C.-B. Sch" + BS + "\"{o}nlieb, When is a "
                     "system discoverable from data? Discovery requires chaos, " + BS + "textit{arXiv}, 2026, preprint, "
                     "arXiv:2511.08860v3, DOI: 10.48550/arXiv.2511.08860.",
    "loman2026": "T. E. Loman, A. P. Browning and R. E. Baker, Structural functional identifiability and model discovery in "
                 "differential equation models, " + BS + "textit{arXiv}, 2026, preprint, arXiv:2606.30289, "
                 "DOI: 10.48550/arXiv.2606.30289.",
    "feng2026": "Y. Feng, N. M. Mangan and M. Jayadharan, Ill-conditioning in dictionary-based dynamic-equation learning: "
                "a systems biology case study, " + BS + "textit{arXiv}, 2026, preprint, arXiv:2603.11330, "
                "DOI: 10.48550/arXiv.2603.11330.",
    "kohan2026": "L. M. Kohan, M. Martcheva and N. Tuncer, Can dynamical systems be uniquely identified from time-series "
                 "data? A study of identifiability and uncertainty quantification in data-driven dynamical system "
                 "identification, " + BS + "textit{arXiv}, 2026, preprint, arXiv:2612.22495, DOI: 10.48550/arXiv.2612.22495.",
    "rao2026": "H. Rao, D. Gao, B. J. Hoffman, Y. Gu, Z. Liu, G. Yu, Y. Cao and M. Chen, SysBio-SR: benchmarking symbolic "
               "regression for trajectory fidelity and mechanism recovery in systems biology, " + BS + "textit{arXiv}, 2026, "
               "preprint, arXiv:2611.34106, DOI: 10.48550/arXiv.2611.34106.",
    "liu2024": "Z. Liu, Y. Wang, S. Vaidya, F. Ruehle, J. Halverson, M. Solja" + BS + "v{c}i" + BS + "'{c}, T. Y. Hou and "
               "M. Tegmark, KAN: Kolmogorov--Arnold networks, in " + BS + "textit{Proceedings of the 13th International "
               "Conference on Learning Representations (ICLR 2025)}, 2025, arXiv:2404.19756.",
    "zenodo_p2": "A. Batayhi, Zenodo, Code, results and pre-registration for: Equation discovery fails before rate constants "
                 "become unidentifiable in simulated adsorption columns, 2026, DOI: 10.5281/zenodo.23325994.",
    "zenodo_p1": "A. Batayhi, Zenodo, Code, results and pre-registrations for: The coefficient map, not the basis, limits how "
                 "machine-learning surrogates of metal--organic framework water-adsorption beds transfer to unseen "
                 "materials, version v1.0.5, 2026, DOI: 10.5281/zenodo.23323685.",
}

# CASSI abbreviations (RSC asks for CASSI) for the journals whose Crossref short title is missing, unabbreviated or
# written without full stops; keyed by Crossref's full container title.
CASSI = {
    "Proceedings of the Royal Society A: Mathematical, Physical and Engineering Sciences": "Proc. R. Soc. A",
    "Nature Computational Science": "Nat. Comput. Sci.", "Chemical Engineering Science": "Chem. Eng. Sci.",
    "Science Advances": "Sci. Adv.", "PLOS Computational Biology": "PLoS Comput. Biol.",
    "PLoS Computational Biology": "PLoS Comput. Biol.", "Nonlinear Dynamics": "Nonlinear Dyn.",
    "Journal of Chromatography A": "J. Chromatogr. A", "Industrial & Engineering Chemistry Research": "Ind. Eng. Chem. Res.",
    "Chemical Engineering Journal": "Chem. Eng. J.", "Water Resources Research": "Water Resour. Res.",
    "The Journal of Chemical Physics": "J. Chem. Phys.", "Proceedings of the National Academy of Sciences":
    "Proc. Natl. Acad. Sci. U. S. A.", "Physical Review Research": "Phys. Rev. Res.",
    "Nature Communications": "Nat. Commun.", "Mathematical Biosciences": "Math. Biosci.", "Machine Learning": "Mach. Learn.",
    "Journal of Contaminant Hydrology": "J. Contam. Hydrol.", "Journal of Computational Physics": "J. Comput. Phys.",
    "IEEE Transactions on Evolutionary Computation": "IEEE Trans. Evol. Comput.",
    "Energy Conversion and Management: X": "Energy Convers. Manage.: X",
    "Computer Methods in Applied Mechanics and Engineering": "Comput. Methods Appl. Mech. Eng.",
    "Communications in Nonlinear Science and Numerical Simulation": "Commun. Nonlinear Sci. Numer. Simul.",
    "Communications Physics": "Commun. Phys.", "Chemical Engineering Communications": "Chem. Eng. Commun.",
    "Bulletin of Mathematical Biology": "Bull. Math. Biol.", "Brazilian Journal of Chemical Engineering": "Braz. J. Chem. Eng.",
    "Physical Review E": "Phys. Rev. E", "Multiscale Modeling & Simulation": "Multiscale Model. Simul.",
    "SIAM Journal on Applied Dynamical Systems": "SIAM J. Appl. Dyn. Syst.",
    "The Journal of Physical Chemistry C": "J. Phys. Chem. C", "Process Biochemistry": "Process Biochem.",
}

# Differences between the Crossref record and bib_p2.tex that are understood (key: reason).
KNOWN_DIFF = {
    "ruan2026": "Crossref's first date is the 2025 online date; the issue (vol. 6) is 2026, as printed",
    "yu2026": "Crossref's first date is the 2025 online date; the issue (vol. 6) is 2026, as printed",
}
# Author lists printed where the Crossref record is malformed (all capitals, or a given name read as family name).
AUTHORS = {"vajda1989": "S. Vajda, H. Rabitz, E. Walter and Y. Lecourtier",
           "servia2024": "M. "+BS+"'{A}. de Carvalho Servia, I. O. Sandoval, K. K. Hii, K. Hellgardt, D. Zhang and "
                         "E. A. del Rio Chanona"}
# Year printed where it differs from Crossref's first date (the volume's year, as in the audited bib entry).
YEAR = {"ruan2026": "2026", "yu2026": "2026"}


def cited_keys(path):
    keys = []
    pat = re.escape(BS) + r"cite[pt]?\{([^}]*)\}"
    for line in open(path, encoding="utf-8").read().splitlines():
        line = re.sub(r"(?<!" + re.escape(BS) + r")%.*", "", line)
        for group in re.findall(pat, line):
            for k in group.split(","):
                k = k.strip()
                if k and k not in keys:
                    keys.append(k)
    return keys


def bib_entries():
    text = open(os.path.join(ROOT, "paper2", "bib_p2.tex"), encoding="utf-8").read()
    parts = re.split(r"(?=" + re.escape(BS) + r"bibitem\{)", text)
    out = {}
    for p in parts[1:]:
        key = re.match(re.escape(BS) + r"bibitem\{([^}]*)\}", p).group(1)
        body = p[p.index("}") + 1:].replace(BS + "end{thebibliography}", "").strip()
        body = re.sub(r"(?m)^%.*$", "", body).strip()
        m = re.search(r"doi\.org/([^}\s]+)\}", body)
        out[key] = {"text": re.sub(r"\s+", " ", body), "doi": m.group(1) if m else None}
    return out


def fetch(doi):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="/")
    req = urllib.request.Request(url, headers={"User-Agent": "paper2-reference-check/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)["message"]


def initials(given):
    given = re.sub(r"\([^)]*\)", " ", given)   # "K. K. (M. )" -> "K. K."
    out = []
    for part in re.split(r"\s+", given.strip()):
        if not part:
            continue
        sub = [s for s in part.split("-") if s]
        out.append("-".join(s[0] + "." if not s.endswith(".") or len(s) > 2 else s for s in sub))
    return " ".join(out)


def tex(s):
    rep = {"&": BS + "&", "%": BS + "%", "_": BS + "_", "#": BS + "#", "–": "--", "—": "---",
           "é": BS + "'{e}", "è": BS + "`{e}", "á": BS + "'{a}", "ó": BS + "'{o}", "í": BS + "'{i}",
           "ö": BS + '"{o}', "ü": BS + '"{u}', "ä": BS + '"{a}', "ñ": BS + "~{n}", "ç": BS + "c{c}",
           "ğ": BS + "u{g}", "ş": BS + "c{s}", "ı": BS + "i{}", "Ö": BS + '"{O}', "Ü": BS + '"{U}',
           "ø": BS + "o{}", "Á": BS + "'{A}", "É": BS + "'{E}", "à": BS + "`{a}", "ë": BS + '"{e}', "ï": BS + '"{i}', "č": BS + "v{c}", "ć": BS + "'{c}", "š": BS + "v{s}", "ž": BS + "v{z}", "ř": BS + "v{r}", "ł": BS + "l{}", "å": BS + "aa{}", "ã": BS + "~{a}", "ô": BS + "^{o}"}
    s = s.replace(BS, "")
    for a, b in rep.items():
        s = s.replace(a, b)
    return s


# Crossref splits these names in the wrong place (given name, family name): checked against the articles' own author lists.
SPLIT = {("S.", "Ephraim Neumann"): "S. E. Neumann", ("T.", "Grant Glover"): "T. G. Glover", ("W. G. La", "Cava"): "W. G. La Cava"}


def author_list(rec):
    names = []
    for a in rec.get("author", []):
        if (a.get("given"), a.get("family")) in SPLIT:
            names.append(SPLIT[a["given"], a["family"]])
        elif "family" in a:
            g = initials(a.get("given", ""))
            names.append((g + " " if g else "") + a["family"])
        elif "name" in a:
            names.append(a["name"])
    if not names:
        return ""
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def year_of(rec):
    for f in ("published-print", "published-online", "issued", "posted", "created"):
        dp = rec.get(f, {}).get("date-parts")
        if dp and dp[0] and dp[0][0]:
            return str(dp[0][0])
    return ""


def fmt(key, ent, rec):
    if key in MANUAL:
        return MANUAL[key]
    doi = ent["doi"]
    authors = AUTHORS.get(key) or tex(author_list(rec))
    typ = rec.get("type", "")
    year = YEAR.get(key) or year_of(rec)
    title = tex(re.sub(r"<[^>]+>", "", (rec.get("title") or [""])[0]))
    if typ == "posted-content" or doi.startswith("10.48550/") or "chemrxiv" in doi.lower():
        server = "arXiv" if doi.startswith("10.48550/") else ("ChemRxiv" if "chemrxiv" in doi.lower()
                                                               else (rec.get("institution", [{}])[0].get("name") or "preprint server"))
        extra = (", arXiv:" + doi.split("arXiv.")[-1]) if doi.startswith("10.48550/") else ""
        return f"{authors}, {title}, {BS}textit{{{server}}}, {year}, preprint{extra}, DOI: {doi}."
    if typ in ("dataset", "software") or doi.startswith("10.5281/zenodo"):
        return f"{authors}, Zenodo, {title}, {year}, DOI: {doi}."
    if typ in ("proceedings-article", "book-chapter"):
        cont = tex((rec.get("container-title") or [""])[0])
        pages = rec.get("page", "").replace("-", "--")
        return f"{authors}, {title}, in {BS}textit{{{cont}}}, {year}" + (f", pp. {pages}" if pages else "") + f", DOI: {doi}."
    if typ == "book":
        pub = tex(rec.get("publisher", ""))
        return f"{authors}, {BS}textit{{{title}}}, {pub}, {year}, DOI: {doi}."
    full = html.unescape((rec.get("container-title") or [""])[0])
    short = (rec.get("short-container-title") or [None])[0]
    jour = tex(CASSI.get(full) or html.unescape(short or full))
    vol = rec.get("volume", "")
    pages = (rec.get("page") or rec.get("article-number") or "").replace("-", "--")
    s = f"{authors}, {BS}textit{{{jour}}}, {year}"
    if vol:
        s += f", {BS}textbf{{{vol}}}"
    if pages:
        s += f", {pages}"
    return s + f", DOI: {doi}."


def check(key, ent, rec):
    """Year, volume and first page of the Crossref record against the audited bib_p2.tex text."""
    if key in MANUAL or key in KNOWN_DIFF or rec is None:
        return []
    bad = []
    t = ent["text"]
    y = year_of(rec)
    if y and f"({y})" not in t and f" {y}" not in t:
        bad.append(f"year {y} not in bib text")
    v = rec.get("volume")
    if v and f"vol. {v}" not in t and f" {v}," not in t and f" {v} " not in t:
        bad.append(f"volume {v} not in bib text")
    p = (rec.get("page") or rec.get("article-number") or "").split("-")[0]
    if p and p not in t:
        bad.append(f"first page {p} not in bib text")
    return bad


def main():
    refresh = "--refresh" in sys.argv
    bib = bib_entries()
    main_keys = cited_keys(os.path.join(CS, "main_dd.tex"))
    esi_keys = []
    for f in ("esi_body.tex", "esi_note_s4.tex", "esi_figs.tex"):   # the files esi_cs.tex inputs
        path = os.path.join(CS, f)
        for k in (cited_keys(path) if os.path.exists(path) else []):
            if k not in main_keys and k not in esi_keys:
                esi_keys.append(k)
    keys = main_keys + esi_keys
    cache = json.load(open(CACHE, encoding="utf-8")) if os.path.exists(CACHE) else {}
    problems = []
    for k in keys:
        if k not in bib:
            problems.append(f"{k}: cited but not in paper2/bib_p2.tex")
            continue
        d = bib[k]["doi"]
        if d and k not in MANUAL and not d.startswith("10.5281/") and (refresh or d not in cache):
            try:
                cache[d] = fetch(d)
                time.sleep(0.3)
            except Exception as e:   # noqa: BLE001  (reported, not hidden)
                problems.append(f"{k}: Crossref fetch failed for {d}: {e}")
    json.dump(cache, open(CACHE, "w", encoding="utf-8"), indent=0, sort_keys=True)
    lines = ["% written by paper2_cs/tools/refs_rsc_p2.py (order of first citation in main_cs.tex, then ESI-only",
             "% references); RSC style; do not edit by hand",
             BS + "renewcommand" + BS + "refname{Notes and references}",
             BS + "begin{thebibliography}{99}"]
    for k in keys:
        if k not in bib:
            continue
        rec = cache.get(bib[k]["doi"]) if bib[k]["doi"] else None
        if rec is None and k not in MANUAL:
            problems.append(f"{k}: no Crossref record and no MANUAL entry ({bib[k]['text'][:90]})")
            continue
        for b in check(k, bib[k], rec):
            problems.append(f"{k}: {b}")
        lines.append(BS + "bibitem{" + k + "} " + fmt(k, bib[k], rec))
    lines.append(BS + "end{thebibliography}")
    open(os.path.join(CS, "refs_dd.tex"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
    print(f"{len(main_keys)} main-text references, {len(esi_keys)} ESI-only references")
    if esi_keys:
        print(f"ESI-only references are numbers {len(main_keys) + 1}-{len(keys)}")
    for p in problems:
        print("PROBLEM", p)
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
