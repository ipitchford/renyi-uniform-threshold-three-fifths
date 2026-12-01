# The exact Rényi order threshold for uniform entropy minimisers under log-concavity

*Uniform is optimal exactly up to order 3/5: a sharp reverse entropy–variance inequality for log-concave densities,
with an exact integer certificate*

Version 0.1.0-candidate, 1 December 2026. DOI [10.5281/zenodo.24725892](https://doi.org/10.5281/zenodo.24725892)
(all versions: [10.5281/zenodo.24725891](https://doi.org/10.5281/zenodo.24725891)). Author: Anonymous.
Release page: https://evidencepress.org/releases/renyi-uniform-threshold-three-fifths/

**Status: unrefereed research candidate.** The results are written proofs with an exact integer certificate. They
were checked by internal AI-assisted review, proof audits and replays only; see [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md).
This is not peer review, independent reproduction or formal verification.

## What this is about

Entropy and variance both measure how spread out a random quantity is. For a fixed variance the Gaussian
distribution has the most (Shannon) entropy. The reverse question, which distribution has the *least* entropy for a
given variance, has no answer without a shape condition: a distribution split into two far-apart narrow bumps has
tiny entropy and huge variance. The natural condition is *log-concavity*: single-peaked densities with exponentially
thin tails, such as the uniform, exponential and Gaussian densities. Rényi entropies form a one-parameter family of
spread measures indexed by an order q; order one is Shannon entropy, and orders below one weigh the bulk of the
distribution more evenly.

**What was known.** For symmetric log-concave densities the problem was solved for every order (Białobrzeski and
Nayar; Madiman, Nayar and Tkocz for orders up to one): the uniform density is best up to an order near 1.241 and the
symmetric exponential above it. For general log-concave densities, Melbourne, Nayar and Roberto proved that the
one-sided exponential is best at Shannon order and at every order above one. Orders below one were open.

**What is new.**
1. *The exact uniform regime.* For every log-concave density f on the real line and every order 0 < q ≤ 3/5,
   the Rényi entropy is at least ½ log(12 Var f), the value of a uniform density, and only uniform densities attain
   it. At the critical order this reads (∫ f^{3/5})⁵ ≥ 12 Var f (Theorem 1). Just above 3/5 a slight exponential tilt of
   the uniform density does better, so 3/5 cannot be raised.
2. *Why 3/5.* Tilting the uniform density on [0, 1] to a density proportional to e^{−tx} lowers its Rényi entropy by
   about q t²/24 and the term ½ log Var by about t²/40; the tilt pays exactly when q/24 > 1/40, that is q > 3/5. The
   paper proves that this second-order comparison is globally exact.
3. *Every order below one.* Best densities exist, live on a bounded interval, are monotone and their logarithm has at
   most one corner (Theorem 4).
4. *The uniform density is a corner.* Every curved log-concave perturbation of the uniform density on the same
   interval costs at first order; only the tilt is free at first order (Proposition 6).
5. *The sharp constant.* The best constant C_q in e^{2h_q} ≥ C_q Var equals 12 up to order 3/5 and falls strictly to
   e² as the order rises to one (Corollary 8).
6. *Consequences.* 12 Var X ≤ N_{3/5}(X) ≤ 27 Var X for every log-concave X, and an entropy-power inequality for
   sums with constant 9/4 without symmetry (Section 12).

**How.** Rearrangement reduces to decreasing densities; a perturbation (degrees-of-freedom) argument, credited to
Melbourne, Nayar and Roberto (their Section 3.2, after Madiman, Nayar and Tkocz), reduces to densities whose
logarithm has at most two affine pieces, a three-parameter family. That family is settled by an exact certificate of
504 nonnegative integers (330 positive, 174 zero), all printed in the paper and reproduced by three programs.

**What is not claimed.** Orders strictly between 3/5 and 1 remain open. The paper conjectures that truncated
exponentials are the minimisers there; the support is numerical optimisation at orders 0.61 to 0.9 only (Table 1,
labelled numerical), not a proof. The results are one-dimensional. The 9/4 constant for sums is a consequence, not
claimed optimal, and its symmetric version was known (Madiman, Nayar and Tkocz).

## Contents

| Path | What it is |
|---|---|
| `manuscript.pdf`, `manuscript.tex` | The paper (21 pages; inputs `certificate_tables.tex` and `term_table.tex`; bibliography inline; Reproducibility and AI-use statements at the end) |
| `certificate_tables.tex`, `term_table.tex` | Appendix tables: the certificate data and the 157 exponential terms |
| `code/verify_certificate.py` | Standard library: rebuilds the expansion, checks the annihilators, computes all 504 data and the strictness identities |
| `code/audit_sympy.py` | SymPy: derives the moment formulas by integration, checks the reduction and the 157 terms, recomputes the data by a Laplace-transform solve |
| `code/check_tables.py` | Checks the printed tables of Appendix A against the data |
| `code/check_series.py` | SymPy: tilt series, the large-t limit, the corner derivative and the constants of Section 12 |
| `code/make_term_table.py` | Regenerates `term_table.tex` from `code/exponential_terms.json` |
| `code/explore_supercritical.py` | Numerical (mpmath, NumPy, SciPy): Table 1 for orders 0.61 to 0.9; not part of any proof |
| `code/certificate.json`, `code/exponential_terms.json` | Certificate data and expansion terms |
| `results/` | Outputs of the five programs and the interpreter of the candidate run |
| `refs.bib` | The bibliography as BibTeX |
| `AI_INDEX.md` | Machine-oriented map of claims, evidence and limits |
| `RESEARCH_GATES.json` | Prior-art, limitation and extension records |
| `REVIEW_SUMMARY.md` | Public summary of the internal checking, without scores |
| `REPLAY_RECEIPT.md`, `ENVIRONMENT.txt` | Release replay and environment |
| `MANIFEST.sha256` | SHA-256 of every file |

## Run the checks

From `code/` (seconds in all, one CPU):

    uv run --python 3.12 python3 -I -B -O verify_certificate.py
    uv run --python 3.12 python3 -I -B -O check_tables.py
    uv run --python 3.12 --with sympy==1.14.0 python3 -I -B -O audit_sympy.py
    uv run --python 3.12 --with sympy==1.14.0 python3 -I -B -O check_series.py
    uv run --python 3.12 python3 -I -B make_term_table.py    # rewrites ../term_table.tex identically

Expected: every run exits 0, each output is byte-identical to the matching `results/*.stdout`, and `git diff` shows
nothing. All four checking programs use exact integer, rational or symbolic arithmetic and use explicit tests, not
`assert`, so they stay active under `-O`; any failed check prints FAIL and exits 1. Optional, about ten minutes:

    uv run --python 3.12 --with mpmath==1.3.0 --with numpy==2.3.5 --with scipy==1.16.3 python3 -I -B explore_supercritical.py

This is numerical; compare with `results/explore_supercritical.stdout` to a relative tolerance of 1e-8. Without uv:
`python3 -m pip install -r requirements.txt`, then the same `python3 ...` commands.

## Licence and citation

Text, paper, data, results and records: CC0-1.0. Code: MIT. See [LICENSE.md](LICENSE.md) and
[CITATION.cff](CITATION.cff).
Cite as: Anonymous (2026). *The exact Rényi order threshold for uniform entropy minimisers under log-concavity*,
version 0.1.0-candidate. Zenodo. https://doi.org/10.5281/zenodo.24725892
