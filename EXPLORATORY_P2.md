# Paper 2: exploratory analyses, declared before they run

Written 2026-10-20, while the confirmatory grid was still running (O3 at row 198 of 216; M7,
M1 and the refined cells not yet run). Nothing here changes `PREREG_P2_discoverability.md`,
its estimands, its verdicts or its words. Every result below is reported in the paper under
the heading "Exploratory", separate from the pre-registered results, whatever it shows.
This file is committed before any of these runs starts; its commit time is the record.

## E1. M1 at the scale a UDE needs (GPU or many-core CPU)

**Why.** PREREG_P2 §3 ran M1 only as a demonstration (L-BFGS, at most 50 steps or 2 h), because
one gradient step cost 145 s on this CPU, and it says: "on a GPU the same code is expected to be
feasible". A reader will ask whether a properly trained UDE discovers the law where the
demonstration did not. E1 answers that question and nothing else.

**What.** The same `fit_m1` code, data and readouts as the demonstration (`p2_grid_extra.py`):
Langmuir, Pe ×1, σ = 2 %, ε = 0, O3, the 9 Da levels, N_z = 50, the same 2 × 32 network, loss,
L-BFGS-B, sparse and PySR readouts, and `success_L1` on either readout. Only two settings change:
- at most **1000** L-BFGS iterations (20 × the demonstration) instead of 50;
- a wall budget of **4 h** per fit instead of 2 h.
Replicate 0 first (9 fits). Replicates 1 and 2 only if the money cap below allows all 27 fits.

**Pilot and cap.** A pilot times one gradient step on the cell with Da nearest 10, on the
rented machine's GPU and on its CPU cores, and uses whichever is faster (the code runs in
64-bit floating point, which some GPUs execute slowly). Spending stops at the amount agreed for
this work (planned: about $5 for the pilot, at most $40 in all). If the pilot shows
the 9 fits cannot finish within the cap at 1000 iterations, the iteration limit is lowered to what
fits, and the paper reports the limit actually used.

**Reported.** Per Da level: final loss, iterations used, both readouts' supports, `success_L1`,
k̂ and its relative error, beside the demonstration's row for the same cell. No pooled verdict.

## E2. M8 (KAN) on its declared subgrid, on the local CPU

**Why.** PREREG_P2 §3 declared M8's grid run (216 fits) and gated it on cost: 1144 s per fit
against a 300 s limit, so M8 was NOT RUN, "a machine limit". After the grid, the local CPU is
free for about three days, which removes that limit.

**What.** Exactly the declared configuration: `p2.methods.kan_symbolic` (pykan 0.2.8), raw
variables, lamb = 1e-3, its default steps, on all Da × σ ∈ {0.5 %, 2 %} × ε ∈ {0, 2 %} × both
isotherms × Pe ×1 × O1, 3 replicates = 216 fits; `success_L1`. Runs only after the confirmatory
chain has finished, one job at a time.

**Reported.** Success counts per (isotherm, σ, ε) and per Da level, beside M8's documented
known-answer failure at zero noise. M8 does not enter any confirmatory pool.

## E3. Precision versus coverage of the identifiability criterion (no new compute)

**Why.** PREREG_P2 calls k practically identifiable when the 95 % profile interval lies inside
[k/2, 2k]. On O2, two rows met that criterion with an interval that did not contain the true k
(`paper2/WRITEUP_NOTES.md`). The criterion measures precision, not coverage.

**What.** For every identifiability row (O1, O2, O3): whether the interval meets [k/2, 2k], and
whether it contains the true k. Reported as counts per observation model and Da level, and the
fraction of "identifiable" rows whose interval misses k. Descriptive only; the confirmatory
Da*_ident stays as pre-registered.

## Post-verdict analyses E4-E7 (declared 2026-11-05, AFTER the corrected verdicts, BEFORE running)

Prompted by an internal referee-panel review of the full draft. They are post hoc: they are
reported as such wherever they are used, they enter no confirmatory test, and the pre-registered
verdicts stay as computed (`results/p2_verdicts.json`).

## E4. Matched success criteria (no new compute; re-scoring stored rows)

**Why.** Discovery must return the exact terms with the coefficient ratio q* : q = -1 within 10 %;
identifiability asks only for the 95 % interval inside [k/2, 2k]. The gap could partly reflect
this asymmetry. **What.** H2b recomputed with `p2_analyze.verdicts` unchanged except the outcome
of each row: (a) discovery relaxed to "exactly the terms {q, q*} with a negative q coefficient"
(the ratio test dropped; the q* coefficient is not stored, so its sign cannot be checked);
(b) identifiability strict, 95 % interval inside [0.9 k, 1.1 k]; (c) identifiability by the point
estimate, the interval's geometric midpoint inside [k/2, 2k] (ignores the interval's width, so
it does not rely on the interval's calibration); (d) = (a) with (c). Verdict words per slice and
overall, and gaps, against the pre-registered ones. Boundaries by the same logistic estimator.

## E5. Library conditioning against Da (no new compute if stored; otherwise from the fields)

**Why.** The Discussion attributes part of the failure to collinear candidate terms near
equilibrium. **What.** The condition number of the standardised library matrix on the O1
observations at sigma = eps = 0, per isotherm, Pe and Da (PREREG_P2 lists it as a mechanistic
predictor).

## E6. Model selection among a few candidate laws (the comparator the Discussion recommends)

**Why.** The Discussion recommends choosing among a few candidate rate laws when open discovery
fails; the study does not test this. **What.** On O1, for a declared subgrid (Pe ~94; sigma 0.5
and 2 %; eps 0 and 2 %; all Da; both isotherms; estimation replicates), fit each candidate law by
the output-error likelihood used for identifiability (the exact update along the observed c and T)
and choose by BIC: LDF k(q* - q); quadratic driving force k(q*^2 - q^2)/(2q); pseudo-second order
k(q* - q)^2 (the three kinetic models most used in adsorption practice; amended 2026-11-05 before
the run, replacing a rate linear in the fluid concentration, so that all three candidates are
standard and fitted by the same stable implicit update). Each law is integrated by implicit Euler
on the identifiability profile's upsampled q*(t) path, k profiled on 10^-7..10 at 10 points per
decade; all three have one parameter, so BIC picks the largest likelihood. Success = LDF chosen;
also reported: LDF chosen and its k within [k/2, 2k]. Reported by Da beside discovery and
identifiability.

## E7. Systematic isotherm error (step isotherm)

**Why.** The pre-registered isotherm error is a smooth random multiplicative function; real
water-isotherm errors are often a shift of the step position. **What.** For the step isotherm,
O1, sigma 0.5 and 2 %, a measured isotherm whose step is shifted by +-1 % and +-2 % relative
humidity (the error model only; fields unchanged), discovery (the six sparse solvers) and O1
identifiability, estimation replicates; descriptive.

## E8. Sampling rate (declared 2026-11-08, after E6's corrected rows, BEFORE running)

**Why.** After B91, E6 still chose the wrong law at Da >= 31.6 with an exact isotherm. A six-replicate
pilot (not reported as a result; noise drawn outside p2_observe) suggested the cause is the time
resolution: at Da = 31.6 the step isotherm's LDF law lost to the quadratic driving force at 200 time
points and won at 400, with noise on q alone or on c, q and T alike. The Discussion recommends
choosing sampling rates; this tests that recommendation. **What.** O1, both isotherms, Pe ~94, all
nine Da, sigma 0.5 and 2 %, eps 0, replicates 0..59, at two sampling rates: N_T = 200 (the grid's;
identical to p2_observe.observe) and N_T = 400 (every stored time of the ground-truth fields, the
same noise SD per sample). Per row: discovery by the six sparse solvers in both forms (success_L1),
O1 identifiability (profile_interval_o1, the pre-registered criterion) and, for replicates 15..59,
E6's model selection (p2_e6_modelselect.select). Boundaries as in E7 (best discovery method chosen
on replicates 0..14, logistic 50 % crossings on 15..59). Reported: success against Da for each
quantity at both rates, and the boundary shift from 200 to 400 samples; descriptive, no verdict.
*Clarification added before running (2026-11-08):* every method runs unchanged. Their windows are
defined in samples (the 21-sample Savitzky-Golay derivative, the weak-form supports), so at
N_T = 400 they span half the time they span at 200; this is what applying the methods as published
to faster-sampled data does, and it is reported as such.

## E9. Noise in the forcing of E6 (declared 2026-11-09, after review round 2, BEFORE running)

**Why.** Review round 2 (M3) noted that with an exact isotherm E6 never chose the LDF law at Da >= 100,
yet with 2 % isotherm error it chose it in 23 of 45 replicates (Langmuir, sigma 0.5 %, Da 100), and
asked whether the failure belongs to the data or to the likelihood. The likelihood drives each law
with q*(t) computed from the NOISY observed c and T (errors in variables). One row was run to time
this check before this declaration (Langmuir, Da 100, sigma 0.5 %, replicate 15): it chose the
quadratic driving force with both forcings, and every law's log-likelihood rose from about -3,365
with the observed forcing to about -2,000 with the clean one. That row is recomputed below, not
reported separately. **What.** E6 unchanged (p2_e6_modelselect.select: same laws, k grid, Brent
refinement, NSUB, noise SD rule) except that q*(t) is computed from the noise-free c and T at the
same probes and times (p2_observe.observe with sigma = 0, same replicate), while q is observed with
noise as in E6. Subgrid: O1, both isotherms, Pe ~94, Da 31.6, 100, 316 and 1000, sigma 0.5 and 2 %,
eps 0, replicates 15..59 (720 rows). Reported: the fraction choosing the LDF law per cell, beside
E6's eps = 0 fractions, and each law's median log-likelihood. **Reading fixed in advance.** Where the
LDF fraction rises from E6's to at least two thirds, the failure there is attributed to noise in the
forcing (a property of the likelihood, not of the data); where it stays at or below one third, it is
not; otherwise mixed. Descriptive, no verdict; it changes no confirmatory result.

**Outcome (2026-11-09, results/p2_e9_summary.json, 720 rows, 0 errors).** LDF fraction with noise-free
forcing (E6's in brackets): Langmuir Da 31.6, sigma 0.5 % 1.00 (0.69) and 2 % 0.69 (0): attributed to
noise in the forcing at 2 %, already chosen at 0.5 %. Langmuir Da 100, 316, 1000: at most 0.22 (all 0 in
E6): not attributed. Step isotherm, all four Da and both sigma: 0 (0): not attributed. A diagnostic made
afterwards and NOT declared (p2_diag_e9_noisefree.py, replicate 15, q, c and T all noise-free): the LDF
law was still not chosen at Da 100 (both isotherms; LDF k_hat/k 0.984 and 1.007) or 1000 (Langmuir), so
the misfit there is deterministic. Reported in Supplementary Note 3 (E9), labelled as such.

## E10. Time resolution of the forcing behind E6's deterministic misfit (declared 2026-11-09, after E9, BEFORE running)

**Why.** E9 and its undeclared noise-free diagnostic showed that at Da 100 and 1000 the integrated LDF law
(the truth) loses to another law even on fully noise-free O1 data, while its k is within 2 %. At the grid's
200 observation times k h is about 2 at Da 100 and 20 at Da 1000 (h = t_horizon / 199), so q lags q* by
less than one sampling interval and every law is driven by q*(t) reconstructed (PCHIP) between samples.
E8 doubled the sampling (400) without restoring the choice at Da 100. **What.** Four cells (O1 geometry,
Pe ~94, L1; Langmuir and step; Da 100 and 1000) are re-solved with the unchanged solver and settings
(p2_generate.solve_cell) but 3,991 stored times (every 10th equals one of the grid's 400; checked against
the stored fields). On noise-free c, q, T at the 20 O1 probes, E6's select() (unchanged; sigma =
1e-4 x range of q, as in the E9 diagnostic) is run at 200, 400, 1,996 and 3,991 evenly spaced times.
Reported: the chosen law, each law's log-likelihood relative to the best, and LDF k_hat/k, per cell and
resolution. **Reading fixed in advance.** If the LDF law is chosen at 3,991 times in a cell where it is
not at 200, the misfit there is attributed to the reconstruction of q* between samples (a property of
the sampling); if it is not chosen even at 3,991, the cause lies elsewhere and is reported as unresolved.
Descriptive, no verdict; it changes no confirmatory result. Fields are written to a scratch directory,
not to data/p2.

**Outcome (2026-11-09, results/p2_e10_resolution.json).** Re-solved fields equal the stored ones at the shared
times (max difference 0). Chosen law (LDF k_hat/k) at the grid's own 200 / 400 times, 1,996, 3,991: Langmuir
Da 100 QDF (0.98) / LDF (1.05) / LDF (1.01) / LDF (1.01); step Da 100 QDF (1.01) / QDF (1.08) / LDF / LDF;
Langmuir Da 1000 PSO (0.51) / LDF (0.96) / LDF / LDF; step Da 1000 QDF at every resolution (unresolved; k h
still ~1 at 3,991). Reading: the misfit is attributed to the reconstruction of q* between samples in three of
four cells. Deviation, disclosed: the declared 200 and 400 times were spaced evenly on the fine grid and
differ by up to half a grid interval from the grid's own; the grid's exact 200 and 400 times were added after
the first rows (keys grid200, grid400). The evenly spaced rows agree with them except Langmuir Da 1000 at
200 (LDF by 38 log-likelihood units vs PSO at the grid times). Reported in Supplementary Note 3 (E10).

## E11. The boundaries at about 2,000 samples per run (declared 2026-11-11, after an independent review, BEFORE running)

**Why.** An independent review (2026-11-10) noted that every boundary assumes the grid's 200 observation
times, that E8 at 400 moved discovery up by 0.4 to 0.7 decade and identifiability by 0 to 0.3, and that
real breakthrough rigs sample more finely; it asked whether the gap survives much finer sampling.
**What.** As E8, at about ten times the grid's rate. Cells: O1, both isotherms, Pe ~94, L1, all nine Da,
sigma 0.5 and 2 %, eps 0, replicates 0..59 (2,160 rows). Each cell is re-solved with the unchanged solver
(p2_generate.solve_cell, as in E10) with 3,991 stored times; observations use every second stored time
(1,996 times, which include the grid's 200), the same probes and the same noise SD per sample, with a noise
stream of its own. Per row:
(a) discovery by the six sparse solvers in both forms, run unchanged (windows in samples, so the
    weak-form supports 31/61/121 and the 21-sample derivative span a tenth of the time they span at 200);
(b) the same twelve, with windows matched in time to the grid's (supports 309/609/1,209, derivative 209);
(c) O1 identifiability (profile_interval_o1, the pre-registered criterion);
(d) for replicates 15..59, E6's choice among three laws.
The best discovery method is chosen on replicates 0..14 among the 24 candidates of (a) and (b), and the
logistic 50 % crossings are taken on replicates 15..59, as in E8. (a) and (b) are also reported
separately.
**Reading fixed in advance.** For each of the four (isotherm, sigma) slices with both boundaries:
- if log10(Da*_ident / Da*_disc) stays at or above 0.25 decade (the pre-registered verdict threshold),
  "discovery fails before identifiability" holds at about 2,000 samples;
- if the gap falls below 0.25 or reverses in any slice, that is reported in the abstract and Results as a
  limit of the main finding;
- a slice without one of the boundaries is reported as such.
Descriptive, no verdict; it changes no confirmatory result. Fields go to a scratch directory, not data/p2.
One row may be run first to time the job; it is recomputed with the rest.
**Outcome (2026-11-12, results/p2_e11_summary.json, results/p2_e11_fine.json; 9 Kaggle parts, kit 00cb4c1,
2,160 rows, 0 errors; re-solved fields equal the stored ones at grid times to 8.4e-6).** By the reading fixed
above, "discovery fails before identifiability" holds at about 2,000 samples: gaps 0.72 (Langmuir 0.5 %), 1.50
(Langmuir 2 %) and 2.01 (step 2 %) decades. Step 0.5 %: k identifiable beyond the grid, discovery boundary 314
(windows matched in time; 26.4 with windows unchanged in samples), so no gap on the grid; reported as such.
Against E8's 200-time run, discovery rose 0.72 to 1.88 decades, identifiability 0.20 to 0.52, the choice among
laws 0.63 to 1.00. No gap fell below 0.25, so the abstract is not required to carry it as a limit; the paper
reports the 2,000-sample gaps in the abstract anyway because the shift is large.
Counting note: the declaration above says "the 24 candidates of (a) and (b)"; there are 12 (three solvers x two
forms, each with unchanged and time-matched windows), which the code pooled as declared. The slip is in the
count, not in the procedure.

## E12. A second physical system: a reversible reaction in a stirred tank (declared 2026-11-12, BEFORE any code for it exists)

**Why.** A simulated pre-submission review (editor and two referees, 2026-11-12) judged one physical system too narrow
for the journal and asked whether the asymmetry between discovery and identifiability holds outside adsorption, in a
system whose law also needs an imperfectly known constitutive input. Exploratory; no hypothesis of the
pre-registration rests on it.
**System.** A continuously stirred tank, residence time tau, feed A_in = B_in = 1, C_in = 0, empty at t = 0, with the
reversible reaction A + B <-> C at rate r = k (A B - C / K(T)):
dA/dt = (A_in - A)/tau - r, dB/dt = (B_in - B)/tau - r, dC/dt = -C/tau + r. The temperature is imposed (jacketed),
rising linearly from 300 K to 340 K over the horizon of 8 tau; K(T) = 5 exp(-(dH/R)(1/T - 1/300)) with
dH = -50 kJ/mol (so K falls from 5 to about 0.47 and C/K is not collinear with C). The equilibrium constant plays the
role of the isotherm. Da = k tau at the main study's nine levels, 10^-1 to 10^3 at half-decade spacing. Solved by
scipy solve_ivp (BDF, rtol 1e-9, atol 1e-12).
**Observation.** A, B, C at 200 equally spaced times over the horizon, independent Gaussian noise with standard
deviation sigma times each channel's true range, sigma in {0.5, 2} %; T exact. The equilibrium constant given to the
methods is K_meas(T) = K(T) (1 + eps g(T)), eps in {0, 2} %, g a smooth random function of four Fourier modes on the
normalised temperature, unit root-mean-square, drawn per replicate (the main study's form). 60 replicates per cell,
every draw seeded by a hash of (Da, sigma, eps, replicate, purpose).
**Discovery.** Library {1, A, B, C, A B, A^2, T, C/K_meas}; target the reaction rate, dC/dt + C/tau (the flow term
is known). Solvers: exact best-subset selection (BIC with the main study's floor), sequentially thresholded least
squares and the bagged ensemble, each in the strong form (Savitzky-Golay derivative, window 21, order 3) and the weak
form (the main study's test functions, support 61 samples, flow term moved to the target), with the main study's
settings (p2.methods, p2.weak). Success: the selected terms are exactly {A B, C/K_meas}, the A B coefficient is
positive, and the ratio of the C/K_meas to the A B coefficient is -1 within 10 %.
**Identifiability.** The true law with K_meas, fitted to the observed A, B, C by a Gaussian likelihood with the
noise standard deviation known; the likelihood of k on a fixed logarithmic grid of 161 points from k/100 to 100 k;
the 95 % interval is the set with 2 (LL_max - LL) <= 3.84; k is practically identifiable when the interval lies in
[k/2, 2k] and the maximum is not at a grid edge.
**Analysis (as the main study).** Per slice (sigma, eps): the best of the six method-form pairs chosen on replicates
0-14 by p2.analysis.select_best; boundaries are the 50 % crossings of p2.analysis.boundary on replicates 15-59;
gap = log10(Da*_ident / Da*_disc).
**Reading fixed in advance.** Positive control: at Da = 0.1, sigma 0.5 %, eps 0, discovery and identifiability must
both succeed in at least 90 % of replicates 15-59, otherwise no reading is made and the failure is reported. Then, in
each of the four slices with both boundaries: gap >= 0.25 decade, "discovery fails before identifiability" holds in
the second system; |gap| < 0.25, it fails with identifiability; gap <= -0.25, discovery outlives identifiability.
Slices without one of the boundaries are reported as such. The result is reported in the paper whatever it is.
**Before running,** the script is committed with a smoke test on two rows; the smoke rows are recomputed with the rest.

**E12 outcome (2026-11-15, results/p2_e12_summary.json, p2_e12_rows.json; script e0438e9).** The positive control
FAILED: at Da = 0.1, 0.5 % noise, exact K, discovery succeeded in 40 % of replicates 15-59 (identifiability 100 %),
so by the reading fixed above no gap is read. Discovery never reached 50 % at any Da in any slice (maximum 0.40),
while k stayed identifiable up to Da*_ident = 139 to 865. Cause, found when the failure was diagnosed: with
A_in = B_in and 1:1 stoichiometry the declared design makes A and B identical at every time, so the library terms
A B and A^2 are the same column and no method can separate the true law from its twin (noise breaks the tie at
random). This is a defect of the declared design, not of the methods; the result is kept and reported as it stands.

## E12b. The same system with unequal feeds (declared 2026-11-15, after the E12 failure above, BEFORE running)
Everything as declared for E12 except the feed of B: B_in = 2 (A_in = 1), so A and B differ and A B is no longer
equal to A^2. Same grid, noise, K error, library, methods, success rule, identifiability criterion, analysis,
positive control and reading. Rows to results/p2_e12b_rows.json, summary to results/p2_e12b_summary.json. Both E12
and E12b are reported in the paper.

**E12b outcome (2026-11-15, results/p2_e12b_summary.json, p2_e12b_rows.json).** The positive control FAILED again:
at Da = 0.1, 0.5 % noise, exact K, discovery succeeded in 38 % of replicates (identifiability 100 %), so no gap is
read. Discovery never reached 50 % at any Da in any slice (maximum 0.38), while k stayed identifiable up to
Da*_ident = 114 to 775. **Diagnostic made after both failures (not declared in advance):** on the noise-free
trajectories with the exact K, weak-form best-subset selection recovered the law at every Da, for both feeds
(p2_e12_noisefree.py, results/p2_e12_noisefree.json). So the failure at 0.5 % noise is caused by the noise, as in the
main study, and the twin-column explanation given for E12 above was at most part of it (the noise-free fits recover
the law even with A = B). No further variant will be run: two declared designs, both reported.
**Corrections to the E12/E12b outcome notes (2026-11-15, independent check of the new material).**
(1) The statement above that "the twin-column explanation ... was at most part of it (the noise-free fits recover
the law even with A = B)" is withdrawn: with equal feeds the A B and A^2 columns are identical and exact best-subset
selection keeps the first of two tied subsets, which is A B by library order, while thresholding and the ensemble fail
on exact data; E12 therefore cannot separate the causes, and only E12b can. (2) On exact data only weak-form
best-subset selection succeeds at every Da; the strong forms fail even then, including the method selected for the
slice with 0.5 % noise and 2 % K error. The noise-driven reading holds for weak-form best-subset selection with
unequal feeds. (3) Procedure note: the noise draw is seeded by (Da, sigma, replicate) and the K error by
(Da, replicate), not by every key listed in the declaration, so the eps = 0 and eps = 2 % slices share their noise
draws (common random numbers); this changes no rule.

## E13. Information-matched sampling: 200 times with the noise reduced by sqrt(10) (declared 2026-11-15, after a final pre-submission review, BEFORE running)

**Why.** A final pre-submission review (2026-11-15) noted that E11 adds information as well as time resolution
(ten times more samples at the same noise per sample), so it cannot say which of the two raised discovery, and
that every discovery boundary at 200 times lies at k h <= 0.26 while every identifiability boundary lies at
k h = 0.86 to 20. E13 separates the two by matching E11's information at the grid's resolution.
**What.** As E8's 200-time run (p2_e8_sampling.py rows, unchanged code, the same groups "cell|sigma|n_t"), with
the noise SD per sample divided by sqrt(10): sigma = 0.005/sqrt(10) = 0.0015811388 and 0.02/sqrt(10) =
0.0063245553, n_t = 200. At fixed noise per sample the information about a parameter grows with n/sigma^2, so
200 times at sigma/sqrt(10) carry about the information of E11's 1,996 times at sigma, at the grid's coarse
resolution. Cells: O1, both isotherms, Pe ~94, L1, all nine Da, eps 0, replicates 0..59 (2,160 rows). Noise
streams are seeded by sigma, so they are new draws. Per row, as E8: discovery by the six sparse solvers in both
forms (windows in samples, i.e. matched in time to the grid), O1 identifiability (profile_interval_o1, the
pre-registered criterion), and for replicates 15..59 E6's choice among three laws. Best discovery method chosen
on replicates 0..14; logistic 50 % crossings on replicates 15..59 (p2.analysis), as in E8 and E11. Run on Kaggle
from the E8 kit (dataset p2-e8-sampling-kit, whose code equals the repository's except one docstring), summary by
p2_e13_infomatched.py into results/p2_e13_summary.json (rows results/p2_e13_rows.json).
**Reading fixed in advance.** For each of the four (isotherm, sigma) pairs, compare E13's boundaries with E11's
(pool "both", as reported in the paper) and with E8's 200-time run at sigma:
- discovery: if E13's Da*_disc lies within 0.25 decade of E11's, the gain at 2,000 times is explained by
  information in that pair; if it lies more than 0.25 decade below E11's, finer resolution added to discovery
  beyond its information; if more than 0.25 decade above, coarse sampling did better at matched information.
  The paper will say "information" if all four pairs are within 0.25 decade, "resolution" if all four lie more
  than 0.25 decade below, and otherwise report the pairs as mixed;
- identifiability: the same comparison of Da*_ident (a boundary beyond the grid is reported as such and compared
  only as censored);
- the gap: for every pair with both boundaries, whether discovery still fails at least 0.25 decade first.
Descriptive, no verdict; it changes no confirmatory result. Whatever the outcome, it is reported in the
Results and Supplementary Note 1.

## E14. Parallel symbolic enumeration (PSE) on the symbolic-regression subgrid (declared 2026-11-16, after a review of what the target journal asks for, BEFORE running)

**Why.** Missing recent methods are the most frequent referee request at the target journal (editorial
"What reviewers request the most", Nat. Comput. Sci. 6, 317, 2026). Two equation-discovery methods published there
have public code: PSE (Ruan et al., Nat. Comput. Sci. 6, 53-66, 2026; MIT licence) and BILLIE (Li et al.,
Nat. Comput. Sci. 5, 456-466, 2025). BILLIE is not run: the GitHub repository its article cites returns 404
(checked 2026-11-16), and its only released code is a demonstration capsule that selects terms from a
user-supplied library, so on this task it would reduce to sparse regression over a library that contains the true
terms by construction (M2-M4 already). PSE is free-form symbolic regression and is run.
**What.** Observations exactly as for M7 (PySR): O1, both isotherms, Pe ~94, L1, sigma in {0.5, 2} %, eps in {0, 2} %,
all nine Da, replicates 15..29 (fifteen of M7's estimation replicates; the reduced count is set by GPU cost),
p2_observe.observe unchanged. Features and target exactly as M7: Lib-B without its constant (c, q, T, cq, q^2,
c^2, q*) at the observed values, stacked over the 20 probes; target the Savitzky-Golay derivative of q
(p2.features.derivative, window 21, order 3). PSE from its official repository (github.com/intell-sci-comput/PSE,
commit recorded in the kit), PSRN_Regressor with operators ['Add', 'Mul', 'Sub', 'Identity'] (as M7's +, -, *),
3 symbol layers, 5 PSRN input slots, constants allowed (as M7), its default down-sampling and top_k = 10, a time limit
of 60 s per fit, seed = replicate, on a Kaggle GPU. The expression taken is the first of PSE's returned Pareto list
(its own ranking); it is scored by M7's strict bridge (SymPy expansion; any monomial that is not a single feature
counts as extra support) and success_L1, unchanged. Failures and errors count as failures (A2). No probe expression
is given to PSE (its probe option stops the search when the answer is found).
**Reported.** Success fraction per Da in each of the eight slices, beside M7 and the best sparse method on the same
replicates (15..29), and the last level with at least 50 % success against the slice's Da*_ident (H2b).
**Reading fixed in advance.** If in any slice PSE succeeds in at least half the replicates at a level within
0.25 decade of that slice's Da*_ident (or above it), the gap closes for PSE there, and the abstract and Results say
so. Otherwise the paper reports, per slice, how far PSE's last level with at least 50 % success lies below
Da*_ident, as it does for M7. Descriptive, no verdict; it changes no confirmatory result.
**Pilot.** Up to three rows may be run first to time the job and check the expression parsing; they are not
reported and are recomputed with the rest.
**E14 implementation, fixed before the pilot (2026-11-16, kaggle_e14/make_kernels.py).** PSE commit 7105cab (2026-05-17).
Feature columns are passed under placeholder names x0..x6 (PSE refuses names such as c). The target is multiplied by
t_stoich so that the coefficients are of order Da; a constant factor changes neither the terms nor the coefficient
ratio that success_L1 checks. Constants are pruned to 6 digits (prun_ndigit = 6; PSE's custom-data example uses 2,
which would round coefficients of order 1e-4 away). The expression scored is the first by PSE's reward ranking
(display_expr_table(sort_by="reward")). One departure from the declaration above: the time limit is 30 s per fit, not
60 s, because 1,080 fits at 60 s (about 18 GPU-hours) exceed the weekly Kaggle GPU allowance shared with other work;
the pilot checks that 30 s recovers the law where M7 does. Six GPU kernels of twelve groups each.
**E14 pilots and final settings, fixed before the main run (2026-11-16, 02:00-03:30).** Five three-row pilots (Langmuir
Da 1, sigma 0.5 %, eps 0; Langmuir Da 31.6, sigma 2 %, eps 2 %; step Da 3.16, sigma 0.5 %, eps 0; replicate 15), none
reported as a result. (1) Failed to install: PSE's pinned symengine 0.11.0 has no wheel for Kaggle's Python 3.13; current
deap and symengine are installed instead and their versions recorded in every output. (2) A working-folder bug of ours
(observations not found). (3) With M7's seven Lib-B columns, PSE returned a least-squares combination of every column plus
a constant at all three rows, including the easy one where M7 succeeds: it is built to compose expressions from raw
variables, so the inputs are changed to the raw variables c, q, T and q* (the same span; PSE forms the products itself).
(4) With raw variables and PSE's reward ranking, the first expression was again the full combination; M7 selects with
PySR's score-based knee, so the same knee is applied to PSE's Pareto front (among expressions with loss within 1.5 times
the smallest, the largest -d ln(loss)/d complexity), and the whole front is stored per row. Every expression then carried
an added constant, because constants were on. (5) Constants off (PSE's own default) recovered the law at the step row,
but PSE's token generator was still using its own default operators (Exp, Div, Log, Sin, Cos); it is restricted to the
declared Add, Sub and Mul. With these final settings the law was recovered at the two easy rows (-q + q*, -3q + 3q*) and
not at the hard row. Every change made PSE more able to succeed, the conservative direction for the paper's claim.
Final settings: raw variables c, q, T, q*; target dq/dt times t_stoich; operators Add, Sub, Mul (PSRN also Identity);
constants off; 3 symbol layers, 5 input slots, down-sampling 100, top_k 10, 30 s per fit; selection by M7's knee on PSE's
Pareto front; M7's strict bridge and success_L1. Without fitted constants PSE's coefficients are small integers, which
the ratio test accepts whenever the two terms carry equal coefficients; this too favours PSE.

**E13 outcome (2026-11-16, results/p2_e13_summary.json, p2_e13_rows.json; 5 Kaggle kernels, 2,160 rows, 0 errors).**
By the reading fixed in advance: discovery 'information' (all four pairs within 0.25 decade of E11: -0.23, +0.04,
+0.23, -0.09 decade); identifiability matches E11 where both have a boundary (0.0, 0.0; step 0.5 % censored, E11
beyond the grid); the gap is at least 0.25 decade in three pairs (0.95, 1.45, 2.11) and not in the fourth (step,
sigma 0.16 %: 0.02 decade). That slice's selected method (ensemble, weak form) failed at Da 0.1 (0.00), succeeded
at 0.96-1.00 from Da 0.32 to 100 and 0.04 at Da 316, where identifiability was 1.00; the falling logistic, pulled by
the failure at the lowest level, crosses at 532. Both the fitted and the measured readings are reported. The
choice among three laws stayed 0.40 to 1.00 decade below E11 (it needs resolution, as E10 found).

**E14 outcome (2026-11-16, results/p2_e14_summary.json, p2_e14_rows.json; 6 Kaggle GPU kernels, 1,080 rows,
0 errors; PSE 7105cab).** By the reading fixed in advance the gap closes in no slice: PSE's last level with at least
50 % success lies 1.25 to 2.08 decades below Da*_ident (M7 on the same replicates: last levels 3.16 to 31.6).
PSE failed at Da <= 0.32 in every slice and succeeded in a window between Da 1 and 10 (to 31.6 in two slices),
never wider than M7's.

**Corrections after the final check (2026-11-16; the entries above are left as written).** (a) E14 outcome: 'to 31.6
in two slices' is wrong. At least 50 % success reached Da 31.6 in one slice (step, sigma 0.5 %, eps 0); three slices had
some success there (0.33, 0.53, 0.13). PSE's last level was never closer to Da*_ident than M7's on the same replicates
(M7 1.05 to 1.59 decades below). (b) 'Every change made PSE more able to succeed' holds for the pilot changes only;
the 30 s time limit (declared 60 s), set before the pilots, can only disadvantage PSE. Both are disclosed in the SI and
Methods. (c) The pilots, declared to time the job and check the parsing, were also used to fix the settings, on
replicate 15, which is in the reported set (the pilot rows were recomputed in the main run). (d) The pilot window
'02:00-03:30' is approximate: the pilot kernel was written at 02:02 and the implementation committed (eb3c8ee) at
02:03, before the pilot was pushed. (e) E13: the step slice at sigma 0.16 % agrees with E11 on the fitted crossing
(532 against 314) but less clearly on the measured fractions (lost between Da 100 and 316); its identifiability
boundary is held at 562 by the estimator's low bias at Da 1000 (kh = 20), so the 0.02-decade gap is a lower bound.

**How the symbolic methods fail at the lowest rates (2026-11-16, post hoc, descriptive; p2_lowda_diag.py ->
results/p2_lowda_diag.json).** Prompted by a fresh referee read asking why symbolic regression fails at Da <= 0.32,
where sparse regression works best. No fit was rerun; the stored supports were tallied. M7 rows store every library
feature (zero coefficients included) plus any monomial outside the library, so only the added monomials can be read:
at Da 0.1 and 0.316, 953 of 960 M7 fits added a constant term (the M7 library leaves out the constant feature), against
at most 17 % of fits at any higher level (80 of 480 at Da 1). PSE failed differently: 159 of its 240 fits at those
levels returned no term in qstar, while M7 on the same replicates (15-29) added a constant in 238 of 240. Reported in the Results (M7) and Supplementary E14 (both); no verdict is affected.

## E15. An equilibrium-consistent library (declared 2026-12-28, after every verdict and after E1-E14, BEFORE running)
**Why.** The study shows where open discovery fails, not what would help. Any rate law that relaxes to a measured
equilibrium has zero rate at that equilibrium. The grid's libraries do not know this: they must find the terms q*_meas and q
separately, with coefficients in the ratio -1, and the paper attributes the gap to exactly that (near collinearity of the
two terms, and isotherm error in one of them). E15 puts the fact into the library and measures how much of the gap goes.
An earlier note (PREREG section 9, M4) left the constraint out because it would impose the ratio the metric tests; E15 is
therefore an easier, separate question, is never pooled with H2b and changes no confirmatory result.
**What.** p2_e15_equilibrium.py. O1 observations of the grid, unchanged (p2_observe.observe): both isotherms, three Pe, all
nine Da, all sixteen noise and isotherm-error pairs, replicates 0..59, law L1, and law L2 for the step isotherm.
Every candidate term carries the driving force d = q*_meas(c,T) - q: d, d c/c_in, d q/q_max, d (T - T_in)/T_in,
d d/q_max. (d q*_meas is left out: it is the sum of two others.) The three sparse solvers, the strong and weak forms, the
hold-out choice of the weak support and all settings are the grid's. The matrix form used for speed returns the same terms as
the grid's code (selftest, 72 noisy known-answer fits, coefficients within 1e-9). Cells: 81 for the library "eq".
**Success.** Support exactly {d}, coefficient positive. The value of k is not required, as in the grid.
**Two controls.** (1) Size: "lin5", a free library of five terms {1, c, q, T, q*_meas} scored by the grid's success rule, on
L1 at Pe ~94 (cost), to separate knowing the equilibrium from having fewer terms. (2) Specificity: on L2 data, where the
rate falls to 20 % across the step, returning {d} alone is WRONG; the share of replicates doing so is the false-LDF rate.
**Analysis.** As H2b: best of the six method variants chosen on replicates 0..14, 50 % crossing on 15..59 (p2.analysis).
**Reading fixed in advance.** (a) "The structure moves the boundary" if the boundary rises by at least 0.25 decade in at
least two thirds of the slices where both libraries have one; "does not" if in at most one third; otherwise "mixed". Slices
that gain or lose a boundary are counted beside it, and success fractions are given for all 96. (b) "The structure closes the
gap" if Da*_eq is above Da*_ident - 0.25 decade in at least two thirds of the slices with both; otherwise the remaining gap is
reported. (c) A level counts as informative only if success is at least 50 % on L1 AND the false-LDF rate is at most 10 % on
L2 in the same step-isotherm slice; success without that is reported as an easy guess, not as discovery. (d) If "lin5" gains
as much as "eq" (within 0.25 decade, in slices with both), the gain is credited to library size, not to the structure.
(e) A positive control below 90 % (lowest Da, no noise or isotherm error) withdraws the reading for that isotherm.
Whatever the outcome, it is reported. Only synthetic known-answer data were used to write and time the code.

### E15 outcome (2026-12-29, 81 cells, no errors; results/p2_e15_summary.json)
Read by the rules above. (a) MIXED: both libraries have a boundary in 35 slices and it rises by at least 0.25 decade in 22 of
them (63 %, the rule asked for two thirds); median +0.37 decade, range -1.33 to +1.30. Slices with a boundary: 37 with the
grid's library, 65 with "eq" (2 lost, 30 gained). (b) The gap is NOT closed: 0 of 62 slices; median remaining gap 2.10
decades. (c) All 98 step-isotherm levels with success of at least 50 % have a false-LDF rate of at most 10 %, so they are
informative. (d) Compared with "lin5" in the 16 slices (Pe ~94) where both have a boundary, "eq" is at least 0.25 decade better
in 4, within 0.25 in 4 and worse in 8 (median -0.22): the gain is NOT credited to the equilibrium structure. (e) Positive
controls 100 %.
**What was not expected.** "lin5", which is the grid's library without c*q, q^2 and c^2, moved the boundary far more than "eq"
at 0.5 % noise: Langmuir from Da 7 to 413 with the exact isotherm and from none to 101 with 0.5 % isotherm error, with
the fitted k within a few per cent up to Da ~32. At 2 and 5 % noise it did not (about 1 to 4). The gap the paper reports
therefore depends on the library, and the explanation by collinearity of q and q* alone cannot be complete, because "lin5"
holds the same pair. E16 follows this up.
**A limit of the selection rule.** Without noise and isotherm error a method that never fails has no 50 % crossing, and the
pre-registered rule then prefers a method that does fail; "eq" in the weak form succeeded at every level there. Those noise-free
boundaries are lower limits.

## E16. How much of the gap is the library? (declared 2026-12-29, after E15, BEFORE running)
**Already seen when this was written.** E15's "lin5" rows on law L1 at Pe ~94. New here: the other two Pe, all of law L2, the
arms "pair" and "add-one", and the adequacy check. Post hoc; no confirmatory verdict changes; never pooled with H2b.
**What.** p2_e16_library.py. The observations, solvers, forms, settings, replicates and success rule are the grid's. Libraries:
"pair" {q, q*}; "lin5" {1, c, q, T, q*}; the grid's eight-term library (stored rows, not rerun); and, on L1 at Pe ~94,
"lin5" plus one of c*q, q^2, c^2. "pair" and "lin5" run on all 81 cells (L1 for both isotherms, L2 for the step isotherm).
**Boundary.** The grid's rule. A method whose success is at least 50 % at every level of the selection replicates is counted as
the best (its boundary lies above the range, "> 1,000"); this corrects the limit noted in E15 and is applied to all arms here,
including the stored rows. Results by the uncorrected rule are kept beside it.
**Reading fixed in advance.** Slices are those with noise above zero.
(a) "The library sets a large part of the gap" if lin5's boundary is at least 0.25 decade above the grid library's in at
least two thirds of the slices with both, counted on the two new Pe only; "does not" if in at most one third; else "mixed".
(b) The gap is split as identifiability - pair (the ratio criterion fails although only the true terms are offered), pair -
lin5 and lin5 - grid library (selection of terms), as medians per noise and isotherm-error level.
(c) Specificity: under L2 the LDF law is wrong. A level counts as informative only if success on L1 is at least 50 % and the
same method returns the LDF law on at most 10 % of the L2 replicates. If fewer than two thirds of lin5's successful step levels
are informative, the paper says that a small library mostly assumes the answer.
(d) Adequacy check for the weak methods: a law from "lin5" is accepted if its residual on the held-out probes is at most 1.10
times that of the dense least-squares fit of the grid's eight-term library on the same probes. Reported: the share of true
laws accepted (L1) and of wrong LDF laws rejected (L2). It is called useful if both are at least 80 % at the levels where
lin5 succeeds. The ratio is stored for every fit, so other thresholds can be shown, labelled as such.
(e) A repeat of lin5 on L1 at Pe ~94 with the fast code must return the same successes as E15's original code; if not, E16 stops.
Whatever the outcome, it is reported.

### E16 outcome (2026-12-29, 81 cells, no errors; results/p2_e16_summary.json)
Read by the rules above. (a) THE LIBRARY SETS A LARGE PART OF THE GAP: on the two new Pe, lin5's boundary is at least 0.25
decade above the grid library's in 25 of 25 slices with both (median +0.65 decade); over all three Pe in 34 of 34 (median
+0.64, range 0.37 to 3.30). Slices with a boundary, of 72 with noise: 34 (grid), 56 (lin5), 66 (pair, 28 of them above the
range). (b) The part "pair - lin5" is the large one (medians 2.3 to 3.2 decades where both lie in the range), "lin5 - grid" 0.4 to
2.7, and "identifiability - pair" is NEGATIVE at every noise and isotherm-error level with a value (-0.4 to -1.2): with only
the two true terms offered, their ratio is recovered beyond the point where k stops being identifiable. (c) Informative levels:
grid 45 of 45, lin5 107 of 123 (87 %), pair 99 of 306 (32 %). lin5 passes the two-thirds rule; "pair" mostly assumes the
answer, as expected, and is used only to isolate the ratio criterion. (d) The adequacy check is NOT useful: it accepts 55 % of
the true laws and rejects 98 % of the wrong ones (rule: 80 % both). (e) Passed before the run (1,152 fits).
Adding one term back to lin5 (Pe ~94) moved its boundary by a median of -0.38 (c*q), -0.29 (q^2) and -0.09 decade (c^2).

**How the fits fail (post hoc, written after the outcome was read; p2_e16_failures.py -> results/p2_e16_failures.json).** On the
estimation replicates of the 72 slices with noise and with E16's chosen method, the grid's library returned both true terms and
nothing else with a wrong ratio or sign in 0.4 % of 29,160 fits; 58 % missed a true term and 26 % added terms to both. lin5: 1.9, 23
and 39 %. The boundaries refitted with another minimiser agree within 0.001 decade (123 boundaries). Against identifiability
(+-0.25 decade): grid 34 of 34 before; lin5 54 before, 2 with; pair 0 before, 61 after, 5 above the range (with or after).
**Consequence for the paper.** The draft explained the gap by the collinearity of q and q* and by an isotherm error biasing their
ratio. That is wrong as an explanation of the gap: the ratio is almost never what fails. What fails is the choice of terms. The
text and the figure are changed accordingly; the pre-registered verdict (37 of 37) is unchanged. The draft's statement that a 0.5 %
isotherm error harms discovery more than quadrupling the noise holds for the eight-term library only; with lin5 it is the reverse.
**Raw rows.** results/e15_rows.tar.xz and results/e16_rows.tar.xz hold one file per cell; unpack them in results/ to rerun the
summaries.

**Correction of the reading of (b), 2027-01-02 (post hoc, after an AI-assisted reading of the paper; `p2_e16_kaware.py` ->
`results/p2_e16_kaware.json`).** "The ratio is recovered beyond the point where k stops being identifiable" is true, but it is not recovery of
the law: near equilibrium q = q* almost exactly, so any fit of the pair has a ratio near -1. Of the two-term successes none has k within a
factor of two at Da 316 and 1,000, and 14 % at Da 100. With the pre-registered k-aware rule (A1.6) the two-term library fails before
identifiability in 54 of 72 slices and with it in 18 (median 0.45 decade), never after. The choice of terms still makes most of the gap, not all
of it. E15: its boundary rule was not the corrected one, so its noise-free, exact-isotherm slices are lower limits; without them 59 slices,
smallest gap 1.24 decades.

## E17. Last-level reading of the boundaries (declared 2 January 2027, before it was computed here; post hoc)
**Why.** The registered boundary is the 50 % crossing of one falling logistic curve. Where a method fails at the lowest Da, succeeds in
the middle and fails again, one falling curve cannot describe the band and its crossing lies far below the last level with success. The
paper said so for symbolic regression only. Two readers (AI-assisted, 2 January 2027) showed it also holds for sparse methods; their own
figures had been seen when this was written, so the reading is post hoc in every sense. No fit is rerun and no registered verdict changes.
**Reading.** (a) Last level: the highest tested Da with success in at least 50 % of the 45 estimation replicates. (b) Last crossing: between
(a) and the next level, success is interpolated linearly in log10 Da to 50 %; none if (a) is the top level. Both are used for the method the
main analysis selected in each condition and for any method (the largest over all methods that ran, estimation replicates; for the main test
this includes symbolic regression where it ran), and for the five-term library. The reference is the registered identifiability boundary; as
a check, identifiability is also read by (b). A condition is called a band when the selected method is below 50 % at Da = 0.1 and reaches
50 % above it. Gaps are log10(discovery) - log10(identifiability), classed with the registered 0.25 decade.
**Correction, 2 January 2027, after a second pair of readers.** The first version of this script left out the errors-in-variables
best-subset estimator (M5), although it ran on every cell, so "any method" was not true. It is now in the pool of "any method". It stays out of the
selected method, as amendment A2.1 fixed, because it is given the true error levels. The smallest gap changed from 0.80 to 0.75 decade; the direction
of no condition changed. The first version is in the history (commit 4e0f3d2).
**Two terms with k required.** The grid is half a decade apart; the number of levels between the last level of discovery and the last level of
identifiability is counted, because the fitted split into "before" and "with" is finer than the grid.
**Script.** `p2_e17_lastlevel.py` -> `results/p2_e17_lastlevel.json`. It first reproduces the published fitted boundaries and stops otherwise.
