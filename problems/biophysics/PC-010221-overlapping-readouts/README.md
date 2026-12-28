# An exact population gain criterion and two leak regimes for overlapping coincidence readouts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-10221](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10221) · full solution

For exchangeable readouts the gain test is affine in M−1 after cross multiplication. I calculate its coefficients from shared and private Poisson counts, and derive a complementary short-leak asymptotic. In a finite-leak example the one-cell gain factor 1.224 becomes 0.859 for 32 cells without overlap but 1.097 with 9 of 12 afferents in common.

The requested joint-output calculation for specified weighted connectivity, finite noise correlation, observation time and membrane leak. I include an arbitrary-leak integral prescription, a finite-leak exact counting regime and a rare-coincidence limit.

The shared component is block-correlated rate noise with fixed marginal spike laws. The ratio compares optimal linear count discriminability. Larger relative gain need not mean higher absolute information.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Python 3 with NumPy. All numerical values use finite sums. The analytic short-leak result uses no time discretization.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
