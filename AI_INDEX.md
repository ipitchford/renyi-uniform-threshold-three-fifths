# AI index: The exact Rényi order threshold for uniform entropy minimisers under log-concavity (v0.1.0-candidate)

Machine-oriented map of claims, evidence and limits. Human readers should start with [README.md](README.md) ("What
this is about") and the paper [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex) with
[certificate_tables.tex](certificate_tables.tex) and [term_table.tex](term_table.tex); Section 1 states the question,
what was known, what is new, the 3/5 heuristic and a roadmap; Section 13 the open problems; Reproducibility and
AI-use statements at the end).
DOI 10.5281/zenodo.24725892 (concept 10.5281/zenodo.24725891).
Status: unrefereed candidate; internal AI-assisted review, proof audits and computation only.

## Notation

f a log-concave probability density on R; h_q(f) = (1/(1−q)) log ∫ f^q, the Rényi entropy of order q (natural logs);
F_q(f) = h_q(f) − ½ log Var(f), invariant under affine maps; c(q) = inf F_q over log-concave densities; C_q = e^{2c(q)},
the sharp constant in e^{2h_q} ≥ C_q Var; N_q(X) = exp(2h_q(X)); f_t ∝ e^{−tx} on [0, 1], the tilted uniform
(truncated exponential); J_q(f) = ∫ f^q.

## Claims and where they are proved

| ID | Claim | Location | Status / dependence |
|---|---|---|---|
| MAIN | For 0 < q ≤ 3/5: h_q(f) ≥ ½ log(12 Var f), equality only for uniform densities; at q = 3/5, (∫ f^{3/5})⁵ ≥ 12 Var f; extends to q = 0 | Theorem 1 | written proof (Sections 3-7) with the exact certificate CERT |
| SHARP | For every q > 3/5, small nonzero tilts f_t violate MAIN; tilt series coefficient of t² is (3 − 5q)/120 | Theorem 1, Section 8 | written proof; series checked exactly (`check_series.py`) |
| REARR | Decreasing rearrangement keeps h_q, does not decrease variance, keeps log-concavity | Section 3 | credited to Melbourne-Nayar-Roberto (Theorem 3.3, Propositions 3.2, 3.5) |
| RED | A minimiser of J_q at fixed first two moments on a compact interval has a logarithm with at most two affine pieces | Section 4 | written proof; degrees-of-freedom route of MNR Section 3.2 (after MNT), alternative MNR Section 3.3 / Lemma 3.7 |
| CERT | Six exponential polynomials C_0..C_5 (157 terms) are nonnegative on the quadrant; 504 integer data, 330 positive, 174 zero, none negative; strictness | Lemma 2, Section 5, Appendices A-B | exact integer certificate; `verify_certificate.py` (standard library), `audit_sympy.py` (SymPy, separate Laplace-transform route), `check_tables.py` (printed tables = data) |
| UNB | Truncation to unbounded supports; tail trimming lowers F_q | Section 6, Lemma 3 | written proof |
| EQ | Only uniform densities attain equality | Section 7 | written proof |
| BRANCH | Best tilt just above 3/5: t*² = (13125/26)δ + (54665625/35152)δ² + O(δ³), δ = q − 3/5 | Section 9 | written proof; exact series (`check_series.py`) |
| STRUCT | For every 0 < q < 1 minimisers exist, have compact support, are monotone, have at most two log-affine pieces and no flat initial piece | Theorem 4, Lemma 5 | written proof |
| CORNER | At the uniform density every perturbation e^{−εφ} on the same interval, φ convex, Lipschitz, not affine, increases F_q at first order (τ²(1−τ)²/2 per unit hinge, independent of q); only tilts have zero first derivative | Proposition 6, Remark 7 | written proof; derivative checked symbolically (`check_series.py`); perturbations changing the support not covered |
| CONST | c(q) = ½ log 12 for q ≤ 3/5; strictly decreasing on [3/5, 1] with c(1) = 1; 1 < c(q) < min{½ log 12, log q/(q−1)} on (3/5, 1); so C_q falls from 12 to e² | Corollary 8 | written proof; uses MNR Theorem 1.1 at q = 1 |
| CONJ | Truncated exponentials are the minimisers for 3/5 < q < 1 | Conjecture 9, Table 1 | NOT proved; numerical (60-digit multistart over the reduced family) at q = 0.61, 0.62, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9 only (`explore_supercritical.py`) |
| EPI | 12 Var X ≤ N_{3/5}(X) ≤ 27 Var X; N_{3/5}(Σ Xᵢ) ≤ (9/4) Σ N_{3/5}(Xᵢ) for uncorrelated log-concave summands, no symmetry needed | Section 12.1 | consequence; 27 bound from Lutwak-Yang-Zhang as recalled in MNT Section 5.1; symmetric case MNT Corollary 18; 9/4 not claimed optimal |
| QUANT | Equivalent quantile inequality for increasing Q with 1/Q′ concave | Section 12.2 | written proof |

## Evidence

- [code/verify_certificate.py](code/verify_certificate.py) → [results/verify_certificate.stdout](results/verify_certificate.stdout): CERT.
- [code/audit_sympy.py](code/audit_sympy.py) → [results/audit_sympy.stdout](results/audit_sympy.stdout): moment formulas, reduction, 157 terms, all 504 data by a second route.
- [code/check_tables.py](code/check_tables.py) → [results/check_tables.stdout](results/check_tables.stdout): printed tables equal the data.
- [code/check_series.py](code/check_series.py) → [results/check_series.stdout](results/check_series.stdout): SHARP, BRANCH, CORNER, EPI constants.
- [code/make_term_table.py](code/make_term_table.py) regenerates [term_table.tex](term_table.tex) from [code/exponential_terms.json](code/exponential_terms.json); data in [code/certificate.json](code/certificate.json).
- [code/explore_supercritical.py](code/explore_supercritical.py) → [results/explore_supercritical.stdout](results/explore_supercritical.stdout): Table 1 (numerical, not a proof).
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay; [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal review; [RESEARCH_GATES.json](RESEARCH_GATES.json): prior-art and limitation records; [refs.bib](refs.bib): bibliography.

## Limits

- Orders strictly between 3/5 and 1 are open; CONJ rests on numerical evidence at eight orders.
- One dimension only.
- The 9/4 constant for sums is not claimed optimal; its symmetric version was known (MNT).
- Literature search of limited scope. No human referee, independent reproduction or proof-assistant formalisation.

## Replay and records

Commands in [README.md](README.md). CI: [.github/workflows/replay.yml](.github/workflows/replay.yml). Hashes: [MANIFEST.sha256](MANIFEST.sha256). Licences: [LICENSE.md](LICENSE.md); citation: [CITATION.cff](CITATION.cff).
