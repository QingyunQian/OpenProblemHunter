# Research session excerpts for PC-14060

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The argument tests the state on a larger ball and evaluates the ordinary OPE on a smaller one. The primary-only bound controls absolute summability, while the full descendant expansion and continuity in the larger norm establish the equality.

## Contributing session

2027-01-01 UTC.
01:17 Read PC-14060, checked the archive and searched all issue states.
01:32 Compared the one-loop Coulomb-branch checks with the full fixed-coupling task, reviewed the modular norm formulation and saved the larger-ball manuscript.
01:32–01:33 Checked radial normalization, the scalar Bessel estimate, absolute tail and full-word truncation separately.
01:33 Saved the English solution, scope, references and claim.

## Earlier working manuscript

# A norm criterion on a larger ball

On the time-zero section of a vacuum double cone the modular reflection acts by inversion in its bounding sphere. Hence the vacuum half-period two-point norm of a local word is its radial Hilbert norm. A bounded sandwiched order-two norm of the broken state on this ball extends it continuously to the radial completion. Test the enlarged ball before doing the OPE. This gives an absolute tail bound, equality with the physical two-point function and a uniformity criterion for limits of state preparations.


## Recorded events in the coordinating session

**2027-01-01 01:33:40 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/703.json and the proposed manuscript.

**2027-01-01 01:33:42 UTC** · Prior submissions

    GitHub issue search in all states for PC-14060 and PC-014060. Results by number: none.

**2027-01-01 01:33:42 UTC** · Literature search

    moduli CFT large charge convergence Bessel condensate Rényi radial norm primary correlators OPE Goldstone

**2027-01-01 01:48:06 UTC** · Literature check

     ·

**2027-01-01 01:49:11 UTC** · Manuscript review

    The type-I norm uses the quarter powers on both sides and its dual uses the opposite powers. Multiplying the scalar insertion by R to its dimension normalizes it against the radial conjugate. The full radial tail contracts by (S/R)^D before applying the broken-state functional. Truncation precedes the large-charge limit. The indispensable domain and boundedness assumptions remain explicit.

## Revision · 2027-01-01 06:17:26 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17684#issuecomment-8272521104)

Attributed all-distance convergence and the free scalar test, proved the equivalence on the word span, and distinguished the full-algebra requirement.

Local modular formulation and quantitative bounds for preparation limits under the required domain and dual-norm assumptions.
