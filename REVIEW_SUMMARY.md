# Review summary (internal, AI-assisted)

This is a public summary of the internal checking of version 0.1.0-candidate, without scores. It is not peer review,
independent reproduction or formal verification. No human referee has assessed the paper.

## What was done (25 November - 1 December 2026)

1. **A combined Claude review in four roles** (editor, domain and literature, perspective, devil's advocate). All four
   found the mathematics sound in every step they examined and reported no correctness issue. The panel reproduced the
   tilt series symbolically, ran the verifier, and sampled the reduced inequality at 20,000 random high-precision
   points without a violation. Main requests: credit Melbourne, Nayar and Roberto accurately for the reduction method;
   rewrite the introduction (question, motivation, what was known, roadmap); make the certificate legible in print;
   state a conjecture for orders between 3/5 and 1; widen the bibliography.
2. **A methodology review and proof audit**, which recomputed all 504 certificate data and all constants by a separate
   route. No defect in any theorem. Main findings: both verifiers relied on `assert` and so did nothing under
   `python -O`; the verifier could regenerate its own reference file; one citation for the rearrangement step was
   wrong; several compressed steps needed a sentence each.
3. **One revision round with extensions**: a new introduction with a table of what was known and the q/24 versus
   1/40 heuristic; accurate credit to MNR (Sections 3.2-3.3 for the reduction, Theorem 3.3 and related results for
   rearrangement, Section 4.1 for the parametrisation); the positivity lemma stated formally with a one-variable
   example, and all 504 data and all 157 expansion terms printed in Appendices A and B; scripts rewritten with
   explicit checks that stay active under `-O`, a second program that recomputes the data by a Laplace-transform
   solve, and a table checker; Section 11 with the numerical study and Conjecture 9; new Proposition 6 (the uniform
   density is a first-order corner) and Corollary 8 (bounds and monotonicity of the sharp constant); Bobkov-Madiman
   added. A local proof of the conjecture just above 3/5 was attempted and did not close; it is open problem 1.
4. **A re-review with a second proof audit** of the new and rewritten proofs: no mathematical error. Its items were
   applied by the editor: credit for MNR Section 3.2 made explicit; the corner claim restricted to perturbations on
   the same interval; numerical wording limited to the orders actually tested (0.61 to 0.9), and the last column of
   Table 1 renamed and explained; an over-strong sentence about variation arguments softened; a sign slip in a
   convergence sentence corrected; attribution of the 27 bound and the 9/4 sum inequality to Madiman, Nayar and Tkocz
   (Section 5.1, Corollary 18).
5. **Claim-to-output binding**: every number in the text was matched to a program output or a cited source.
6. **Clean replays** of the four exact programs under `python -O` by the lead, the round-2 auditor and the publisher,
   all byte-identical.

## Objections and how they were handled

| Objection | Disposition |
|---|---|
| The two-piece reduction is MNR's method | Credited: MNR Section 3.2 (after MNT) for the route, Section 3.3 / Lemma 3.7 as an alternative; the paper writes the argument out because it is reused in Section 10 |
| The threshold is predictable from the second-order tilt coefficient | Stated in the introduction; the contribution is that the second-order prediction is globally exact, with complete equality cases |
| The certificate is not legible without software | All 504 data and 157 terms printed; worked one-variable example; described as computer-assisted but exact |
| No statement about orders between 3/5 and 1 | Conjecture 9 with numerical evidence at orders 0.61 to 0.9, labelled numerical and not certified |
| Verifiers silent under `python -O` | Rewritten with explicit checks; a corrupted datum exits 1 under `-O` |
| The 9/4 entropy-power constant was too prominent | Presented as a consequence; only the removal of symmetry is new; not claimed optimal |

No second-model (Astra/Codex) adversarial review ran for this release.
