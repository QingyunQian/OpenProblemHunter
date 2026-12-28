# A singlet–triplet current bracket and a uniform bound on screened flux-tube heating

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-7191](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7191) · partial result

For a spin-inactive mirror-symmetric layer I derive a current bound valid beyond the leading overlap approximation and optimize the irreversible transverse power over both thickness and conductivity. In an illustrative old-star case the current at phase π/4 exceeds 2.53 times a specified slow-flow demand at 16 coherence lengths, but is below 0.00326 times that demand beyond 20. Even the optimized London-screened heating bound is below 5.77e16 W, versus 1.58e21 W for the chosen creep comparison.

This separates appreciable pair transport from the ability to heat the star. The proof gives the phase selection rule, nonlinear profile comparison, a thickness-independent bound, and an explicit conversion from a moving transverse mode to deposited energy. The earlier radiation estimate and a separate Ohmic benchmark are evaluated at the same fiducial scales.

Conditional on a positive-mass barrier, one triplet orientation, the efficiency of the moving mode, and a local response model. The actual gap profile, possible coexistence, magnetic mixing and flux-tube dynamics remain open. This is not a bound for every neutron star.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Python 3 standard library only. The script checks the overlap by quadrature, the all-width envelope and the two transport regimes. The proof supplies the inequalities.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
