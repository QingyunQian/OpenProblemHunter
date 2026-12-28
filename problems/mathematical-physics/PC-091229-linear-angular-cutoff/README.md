# Linear angular cutoff suffices for chiral SO(3) separation at order M

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-91229](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91229) · full solution

Yes. I prove that C = 36 works uniformly in M and the radius, including repeated shells, antipodal pairs and chiral inputs. Together with the proposal's M−1 lower bound this settles the asymptotic angular order. No change to the single-center readout or the correlation order is needed.

The proof controls separate degrees in an M-slot invariant. A product on the complement selects one or two whole classes of inner-product rows. Overlapping nonparallel frames fix the selected configuration. A closest-pair count leaves only linearly many possible competing rotations, whose missing-point tests can be assigned to different frame edges.

The constant is conservative and the readout may be large. The previous quadratic total-degree bounds are compatible with this result. The verification script evaluates the construction on rational configurations including an eight-image extension test. The general theorem is analytic.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use Python 3.9 or newer with its standard library. The eight-image example enumerates the whole shell product and may take a minute.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
