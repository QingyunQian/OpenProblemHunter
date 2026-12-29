# PC-3704 · Conditional logarithmic-mean transparency from a fixed elastic-strip energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3704) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12311#issuecomment-8178851251) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/9d4fd3b56809820c14e8916f37490715f43c14d5/problems/PC-003704-2prr-strong-coupling-continuation)

**Partial result.** Under the explicit forward bound, finite-energy dispersion and unitarity assumptions, and uniform weighted decay and local Hölder decay of the double density at one elastic-strip energy, the forward absorptive part has zero logarithmic mean. Every fixed partial wave has vanishing logarithmic mean square and there is a common transparent subsequence. If $f_0$ also converges, its limit must be zero.

Conditional progress on question 2. The ultraviolet regularity and existence of the limit for strong-coupling solutions are unproved. Nonconvergent behavior and the cutoff-independent continuation problem are open.

## Revision

The earlier lemma, scaling-limit exchanges and cutoff-independent endpoint claim are withdrawn. A fixed-energy dispersion difference and a rapidity convolution yield a weaker conclusion without any scaling-limit exchanges. The elastic and inelastic accuracy statements are separated.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). This checks sample rapidity bounds and the six archived Heine comparison rows. The analytic argument stands separately.

## Sources

[Neural S-matrix bootstrap II](https://arxiv.org/abs/2601.22145), Eqs. (1.2), (2.1)–(2.6), (2.8), (2.10) and Sec. 2.1. [Earlier Suite 6 data](https://github.com/QingyunQian/OpenProblemHunter/blob/9d4fd3b56809820c14e8916f37490715f43c14d5/problems/PC-003704-2prr-strong-coupling-continuation/verification_output.txt) for the numerical correction.
