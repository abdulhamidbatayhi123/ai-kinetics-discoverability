# Digital Discovery version of Paper 2: rules applied and overrides

Sources: the professor's manuscript rules (AgentHub `decisions/20261213-professor-manuscript-rules.md`), Digital
Discovery's guidelines and the study of 20 recent Digital Discovery papers made for Paper 3A (AgentHub
`projects/ai-isotherm-thermo/resubmission_DD/DD_style_guide.md`, `DD_exemplars.md`, `DD_policy_checks.md`, 27 Nov 2026),
and the RSC author guidelines and AI policy read live on 1 Dec 2026 (`paper2_cs/COMPLIANCE_chemsci.md`).
Counts are printed by `python paper2_dd/build_dd.py`.

| Rule | What the manuscript does | Status |
|---|---|---|
| Plain, human language; short sentences; no AI vocabulary | Rewritten; banned-phrase gate G7 | PASS (reviewed) |
| Passive voice, no "we/our" | Passive throughout the new text | PASS |
| Many figures and tables doing the explaining | 9 figures, 5 tables (was 5 and 1); new: column solution, law chosen among three, 200 vs 2,000 observations, second system in the main text; nomenclature, parameters, design and methods tables | PASS (DD exemplars: 5-18 figures, median 7) |
| Show the model solution | Fig. 3 (concentration, loading and temperature along the column) | PASS |
| Every equation displayed and numbered; every variable defined; every value sourced | 18 numbered equations; Table 1 nomenclature; Table 2 values from the code and manifest, assumed values marked | PASS |
| Deep Introduction, classic papers, what each study did and left open, gap stated directly | Glueckauf and Coates 1947, Glueckauf 1955, Sircar and Hufton 2000, Ruthven 1984 added; five paragraphs on practice, ML methods, limits, then the gap | PASS |
| Abstract: motivation, method, result; few numbers | 248 words (limit 250); main numbers: the gap and the effect of the library | PASS |
| No separate Limitations section; Conclusions = summary + bullets | Limitations in two sentences after the bullets | PASS |
| Minimal supplement (1-3 pages), almost no pointers | OVERRIDDEN in part: the ESI keeps the full technical record (29 pp: corrections, added analyses, method settings, every condition) because Digital Discovery assigns a data reviewer and the study is pre-registered with a public corrections ledger; referees of such studies ask for exactly this record. The main text is written to be read without it and has 10 pointers (was 30+ in the Nature version). | OVERRIDE (journal norm and acceptance chance; see professor-rules-are-defaults) |
| Methods before Results | Introduction, Methods, Results and discussion, Conclusions (9/10 DD exemplars) | PASS |
| Title: sentence case, ~12 words, searchable ML term | 14 words, sentence case, "equation discovery" | PASS |
| "Here, ..." contribution sentence in the abstract | Present (10/10 exemplars) | PASS |
| RSC end matter order; CRediT; "There are no conflicts to declare"; DAS with full URLs and the code version; AI in cover letter, Methods (with prompts) and Acknowledgements (tool and model) | Present; gate G11 | PASS |
| Figures 8.3 or 17.1 cm wide | 171 mm (P2_FIG_TARGET=rsc) | PASS |
| TOC graphic and text | At revision | LATER |
