# Replay receipt (v0.1.0-candidate)

Release replay, 1 December 2026, macOS arm64, fresh copy of the approved candidate, cwd = code/, commands as in
README.md (flags -I -B -O for the four checking programs). Interpreter recorded inside the run: CPython 3.14.7 (the
`uv run --python 3.12` request resolved to 3.14.7 through a local shim, as in the candidate run; see ENVIRONMENT.txt).

| Run | Exit | Output vs shipped |
|---|---|---|
| verify_certificate.py | 0 | results/verify_certificate.stdout byte-identical |
| check_tables.py | 0 | results/check_tables.stdout byte-identical |
| audit_sympy.py (SymPy 1.14.0) | 0 | results/audit_sympy.stdout byte-identical |
| check_series.py (SymPy 1.14.0) | 0 | results/check_series.stdout byte-identical |
| make_term_table.py | 0 | term_table.tex rewritten byte-identical |

Negative control: certificate.json with one positive datum of C_0 negated, verify_certificate.py under python -O:
exit 1, "FAIL: stored certificate differs".

Not rerun at release: explore_supercritical.py (numerical, about ten minutes, not part of any proof); its shipped
output is the candidate run, rerun after the round-2 wording fix.

After the replay only the DOI line on the title page of manuscript.tex was added, the PDF was rebuilt (pdflatex
twice; 21 pages, one more than the approved PDF because the last two bibliography entries move to a new page; text
differs only by the DOI line and extraction-order shifts) and release records were written. Code, data, results and
the two table files are byte-identical to the replayed candidate. GitHub CI (Linux) reruns the four exact programs,
the term-table regeneration and the negative control on every push.
