# Revision log · PC-4609

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:04:33 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18697#issuecomment-8295390936)

I checked (B7) using the negative Laplacian multiplier and the self-adjoint operator |∂|, and accounted for reversal of the two points in the ageostrophic term. The differential balance, both integral formulas, local slope and summary now have the positive mixed sign in the Euler-operator convention. I added the 24 c_m − 12 c_a cancellation and a direct Fourier-triad check of both the inversion and slope. The absolute low-mode estimates are unchanged.

The NumPy script constructs an SQG Fourier triad plus conjugates, computes all spatial averages by selecting zero Fourier sums, averages over directions and integrates the inversion kernels independently. It tests the pure moment and its derivative at four separations and the small-separation coefficient ratio. The old sign fails the same test.

Run from this directory.

```sh
python3 sqg.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# Development log · PC-4609

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-004609/)

Separate the explicit low-mode balance correction from the ageostrophic contribution to a drifting third-order exponent. Give a scale-uniform test for deciding when a plateau can be intrinsic.

- 2027-01-01 19:17:00 UTC · Literature search and source inspection
- 2027-01-01 19:30:50 UTC · Primary source terms
- 2027-01-01 19:36:37 UTC · Literature search and source inspection
- 2027-01-01 19:42:41 UTC · Primary source terms
- 2027-01-01 19:44:19 UTC · Manuscript and verification notes
- 2027-01-01 19:45:08 UTC · Prepublication check
- 2027-01-01 19:45:09 UTC · Final scope review

Applying the operators to a power gives the three roots and the mixed quadratic factor independently. The inverse kernel integrates a monomial of positive exponent q to 1/[q(q+2)(q+4)] before the factor −12. Radial integration and T4 supply the factors 1/16 and 1/2 in the direct correction.

The asymptotic ageostrophic correlation is still needed. The result controls explicit forcing and damping terms, without assuming the turbulent response to changing drag is small.

[Detailed session extract](trace/session.md)
