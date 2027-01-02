# Revision log · PC-5157

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 01:56:10 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18666#issuecomment-8295192299)

I retained the original product ordering and corrected the contraction and minor signs by counting slots to the creation–annihilation junction. The added three-mode check tests all 32 even and 32 odd products against the dense adjoint and checks the diagonal-gain example. I changed the issue and manuscript to partial result and separated the non-optimal spin-lattice window from the exact quasi-free CAR theorem. Interacting embeddings, the optimal general window and a general positivity criterion remain open.

Run with NumPy and SciPy. All 64 normally ordered monomials of three modes are checked against the dense adjoint Lindblad exponential for a fixed complex, nondiagonal example. An independent single-site gain test checks the sign on the odd monomial. The finite check supplements the proof.

Run from this directory.

```sh
python3 car_check.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# Development log · PC-5157

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

A general volume-uniform CPTP time window and an exact all-time static Lindbladian and periodic local correction for noncommuting quasi-free lattice drives.

- 2027-01-01 18:53:56 UTC · Previous submission
- 2027-01-01 18:53:59 UTC · Previous submission
- 2027-01-01 18:54:03 UTC · Previous submission
- 2027-01-01 19:00:06 UTC · Literature search and source inspection
- 2027-01-01 19:00:31 UTC · Literature search and source inspection
- 2027-01-01 19:00:39 UTC · Embedding construction
- 2027-01-01 19:02:57 UTC · Manuscript and verification notes
- 2027-01-01 19:11:07 UTC · Prepublication check
- 2027-01-01 19:11:08 UTC · Final scope review

Checked the single annihilator, occupation and higher normal-product recursion, the sign of the Hamiltonian inversion and the direction of micromotion composition. A diagonal constant drive returns its original rates. With a vanishing margin the inverse noise step gives no positivity guarantee.

Locality in the exact theorem is CAR locality, including a parity convention for odd probes. The correction between periods can be signed. The general comparison assumes locally Markovian pieces, bounded range and polynomial growth. No optimality is asserted for that comparison.

[Detailed session extract](trace/session.md)
