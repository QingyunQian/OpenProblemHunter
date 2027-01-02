# PC-4609 · A causal inversion for the SQG velocity slope and a cubic bound on direct low-mode contamination

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic power-law scaling versus large-scale damping artifact in the third-order longitudinal velocity structure function of SQG turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-004609/)

**Partial result**

I correct the sign of the mixed term relative to printed Eq. (3.5) by the Fourier multiplier in (B7). In the notation of the paper the regular inversion gives g = +3 T₄ m − 12 T₀ T₂ T₄ a. The explicit low-mode contribution to S after removing the leading linear law is still bounded by P K₀² ℓ³/32. Indirect effects on ageostrophy remain possible.

Separate the explicit low-mode balance correction from the ageostrophic contribution to a drifting third-order exponent. Give a scale-uniform test for deciding when a plateau can be intrinsic.

The asymptotic ageostrophic correlation is still needed. The result controls explicit forcing and damping terms, without assuming the turbulent response to changing drag is small.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

The NumPy script constructs an SQG Fourier triad plus conjugates, computes all spatial averages by selecting zero Fourier sums, averages over directions and integrates the inversion kernels independently. It tests the pure moment and its derivative at four separations and the small-separation coefficient ratio. The old sign fails the same test.

Run from this directory.

```sh
python3 sqg.py
```

## Sources

[Official statement for PC-4609](https://openrsi.foundation/openrsi-physics/commons/p/PC-004609/)

- [Surface quasi-geostrophic turbulence, Eq. (3.5) and Fig. 9](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/surface-quasigeostrophic-turbulence-the-refined-study-of-an-active-scalar/58E43291F8EC7181A3C6144AD190097D)
