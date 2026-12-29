# Revision history

The superseded [original record](https://github.com/QingyunQian/OpenProblemHunter/blob/b3e744784c5619d21db20c8b01f29bc97d527229/problems/gravitation/PC-005379-5d-stu-separable-toric-solitons/log.md) and the original session material predate the latest review.

The algebraic tests are symbolic. The numerical integrations report positive samples, cutoff effects and gauge residuals. They do not certify an infinite-radius boundary limit.


## Revision of 29 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12723#issuecomment-8185205280) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/b3e744784c5619d21db20c8b01f29bc97d527229/problems/gravitation/PC-005379-5d-stu-separable-toric-solitons). The revised result separates exact global properties of one example from numerical shooting evidence. It withdraws the earlier completeness, unrestricted no-go and identical-boundary claims. The proof specifies the spin structure with its determinant line, the gauge patches and the flat holonomy at infinity.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Additional checks after review

The earlier trajectory belongs to the original submission. This is a selective revision log. The first radial factorization exposed the common coefficient B in both the scalar product and fibre sign polynomial. The exact charge discriminant and sign proof in [polynomial.py](polynomial.py) replace finite-radius sign sampling for the round metric. The finite-cutoff test in [shoot.py](shoot.py) brackets two roots, varies the truncation and checks gauge mismatch. [fields.py](fields.py) verifies the minimal point directly in coordinates, then compares the exterior with the known local solution. None of these tests classifies the general toric problem.
