# Chemical Science compliance table (Paper 2, Edge article)

Rules read live on 2026-12-01 from the RSC author guidelines for Chemical Science
(https://www.rsc.org/publishing/publish-with-us/publish-a-journal-article/chemical-science) and the RSC author
responsibilities page, AI section (https://www.rsc.org/publishing/journals/processes-and-policies/author-responsibilities).
Re-check both right before submission.

| Rule (source) | What the package does | Status |
|---|---|---|
| Original research only as Edge articles; no page limit, most 4-10 pages | Edge article; main text 20 pp in the single-column review layout (about 9-11 typeset pages), Results/Methods detail in the ESI | PASS (length to review, see reviews) |
| Template optional; Word, PDF or LaTeX (LaTeX: send native files and a PDF) | LaTeX with a PDF of the manuscript and figures | PASS |
| Title short, searchable, no non-standard abbreviations | 14 words, no abbreviations | PASS |
| Full names and affiliations; corresponding author marked; co-corresponding noted on first page and letter | Abdulhamid Batayhi (a), Hasan Cankurt (*b, e-mail) | PASS |
| Abstract one paragraph, about 50-250 words, main results and why they matter | 247 words, gate G4 | PASS |
| Introduction general to specific; Results and discussion; Conclusions that interpret, not summarise | Introduction, Results and discussion, Methods, Conclusions (last, RSC order); Conclusions written as interpretation | PASS |
| Experimental/Methods detailed enough to repeat | Methods section plus ESI Notes S3 and S4 and the public code | PASS |
| Author contributions with CRediT | Section present, CRediT roles | PASS |
| Conflicts of interest statement, "There are no conflicts to declare" | Present, exact wording | PASS |
| Data availability statement after conflicts, before acknowledgements; full URLs; code version | Present with full URLs, Zenodo concept DOI and release v1.1.0-chemsci | PASS |
| Acknowledgements: funding and any AI tools | No specific funding; AI tool and model named | PASS |
| AI use declared in the cover letter; Methods statement of how the tool was used, including prompts; tool name and model/version in Acknowledgements; recommended Acknowledgements sentence | Cover letter paragraph; Methods "Use of generative AI tools" with the kind of prompts and examples; Acknowledgements with the RSC sentence; no generative images | PASS |
| Vancouver numbered references, superscript after punctuation, in citation order; all authors; CASSI abbreviations; preprints with server, year, "preprint", DOI; data citations | refs_cs.tex from live Crossref records (tools/refs_rsc_p2.py); superscripts after punctuation | PASS |
| Figures TIFF >= 600 dpi (EPS/PDF accepted); 8.3 or 17.1 cm wide, <= 23.3 cm long; legible text | Vector PDF at 171 mm (P2_FIG_TARGET=rsc), 5-8 pt Arial; 600 dpi PNG; TIFF to be supplied at revision | PASS (TIFF at revision) |
| Table of contents graphic (8 x 4 cm, 600 dpi) and 1-2 sentences (<= 250 characters) at the revision stage | To prepare at revision | LATER |
| ESI peer-reviewed, submitted with the manuscript; references cited only in the ESI may go at the end of the main list | esi_cs.pdf; the one ESI-only reference is last in the main list (stated in Data availability); the ESI repeats the list with the same numbers | PASS |
| Cover letter: correct journal, importance statement, no reviewers named in it | outreach/submission_ChemSci/03_Cover_letter.txt | PASS |
| Preferred reviewers entered in the submission system | To enter in ScholarOne | AT SUBMISSION |
| Peer review model: single-anonymised (default), transparent optional, double-anonymised optional | Single-anonymised; transparent peer review recommended (pre-registered study) | AT SUBMISSION |
| APC GBP 2,850 for submissions from 1 July 2026, payable on acceptance; institutional agreements | TÜBİTAK EKUAL RSC agreement, corresponding author teaching staff (Doç. Dr. Hasan Cankurt) with YTU e-mail; confirm with the YTU library that Chemical Science is funded | CHECK BEFORE SUBMISSION |
| Preprints allowed | Not posted; full text public in the repository and Zenodo, stated in the letter | PASS |
