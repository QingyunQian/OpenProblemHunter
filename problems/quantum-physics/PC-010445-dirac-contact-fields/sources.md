# Prior work and checks for PC-010445

* [M. A. Rubin, Locality in the Everett Interpretation of Quantum Field Theory](https://arxiv.org/abs/quant-ph/0204024) uses Heisenberg fields and describes a perturbative EPRB calculation. [Observers and Locality in Everett Quantum Field Theory](https://arxiv.org/abs/0909.2673) includes localized observers and measurement dynamics.
* [C. A. Bédard, Explaining Bell Locally](https://arxiv.org/abs/2406.12184) explains the local evolution and comparison of records in a Bell experiment. We use the same operator interpretation of record weights.
* [M. Lienert, A relativistically interacting exactly solvable multi-time model](https://arxiv.org/abs/1411.2833) and [the many-particle extension](https://arxiv.org/abs/1502.00917) develop relativistic contact interactions on the coincidence boundary in one spatial dimension. The present construction uses distinguishable fixed chiralities with internal labels and a transmitting unitary. Its contribution is a closed finite-step recursion of single-position operator rows and an incoming differential rule with an explicit comparison protocol. It makes no claim of a first contact interaction or a general solution of the local many-worlds problem.

## Validation

The single-process remote CPU run of `python3 verify.py` passed. The script discretizes the **initial ray labels** only, with a staggered arrangement so no crossing lies exactly on a step boundary. For each of times 1, 3, 4, 7, it compares 12 updated field matrices in a 49-dimensional test space against direct scattering with a nondiagonal rational Householder reflection. The update uses four unequal steps and checks every matrix entry exactly. A separate Bell test checks the four axis correlations and squared CHSH value 8. The continuum and covariance arguments in the note are analytical.

## AI assistance

OpenAI Codex assisted with literature comparison, developing the update, drafting the proof and implementing and running the rational matrix test. The tests concern a restricted transport model and do not validate extrapolation to higher dimensions.
