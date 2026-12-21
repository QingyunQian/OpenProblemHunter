# Can fixed-label trivalent three-round Pauli measurements support positive rate and polynomial spacetime distance?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Take connected simple cubic graphs with a proper three-edge-coloring. Each vertex is a qubit. In rounds 0,1,2 cyclically measure all edges of the corresponding perfect matching. Each edge carries one time-independent nonidentity Pauli at each endpoint and only its prescribed weight-two product can ever be measured. The three incident single-site labels at each vertex must be X,Y,Z in some order. Record every outcome. There are no other preparations, resets, idle ports, measurements, or unitary gates. Count all qubits. In the steady stage after stabilization of the instantaneous stabilizer ranks, require an encoded subsystem of $k(n)=n-\operatorname{rank}S_t$ logical qubits constant through the three phases and preserved by the recorded measurement dynamics, allowing a known logical frame.

Use the Blackwell–Haah spacetime Pauli distance (arXiv:2510.05549) on the repeated steady schedule, with finite-support errors on single-qubit time slices and weight the number of faulty qubit-time positions. Undetectability means preserving all deterministic detector parities of the recorded outcomes. Quotient by the span of measured checks at their rounds and identical Pauli pairs straddling a commuting measurement layer. Minimize weight over undetectable errors outside that span. Do constants $c,\delta>0$ and a family $n\to\infty$ exist with $k(n)\ge cn$ and $d_{\rm FT}(n)\ge n^\delta$?

## Best known result

Allowing both XX and ZZ on one edge as recorded Bell preparation would allow cat gadgets and incidence-port teleportation of static CSS checks, as the review observes. The fixed matching and label rules exclude that route. Embedded or instantaneous distances in the surface constructions of Higgott–Breuckmann §IV.1 and Fahimniya et al. §2 are distinct from the quotient distance defined here. The Moore bound concerns ordinary cycles, which may be contractible. On the 18-qubit calibration graph exhaustive centralizer testing modulo the instantaneous group gives distance four in each steady phase. The mismatched-label control retains four encoded qubits and changes the persistent intersection. It need not satisfy the proposed incidence rule.

## Why it matters

An affirmative answer would implement a growing protected memory with three fixed matching layers and one observable per edge. The model excludes replenishing an ancillary resource using additional observables.

## How an answer can be checked

For existence specify the family and prove the rate, logical transport and spacetime lower bound. A negative resolution must rule out every positive exponent at positive rate under these rules. Superlogarithmic growth alone is a weaker milestone. The verifier checks instantaneous examples and benign local relations only.

## Sources

- M. B. Hastings and J. Haah, *Dynamically generated logical qubits*, Quantum **5**, 564 (2021), https://doi.org/10.22331/q-2021-10-19-564, https://arxiv.org/abs/2107.02194.
- J. Haah and M. B. Hastings, *Boundaries for the honeycomb code*, Quantum **6**, 693 (2022), https://doi.org/10.22331/q-2022-04-21-693, https://arxiv.org/abs/2110.09545.
- P. Panteleev and G. Kalachev, *Asymptotically good quantum and locally testable classical LDPC codes*, Proc. 54th Annual ACM SIGACT Symposium on Theory of Computing (STOC 2022), pp. 375–388 (2022), https://doi.org/10.1145/3519935.3520017, https://arxiv.org/abs/2111.03654.
- M. Davydova, N. Tantivasadakarn, and S. Balasubramanian, *Floquet codes without parent subsystem codes*, PRX Quantum **4**, 020341 (2023), https://doi.org/10.1103/PRXQuantum.4.020341, https://arxiv.org/abs/2210.02468.
- A. Townsend-Teague, J. C. Magdalena de la Fuente, and M. Kesselring, *Floquetifying the colour code*, EPTCS **384**, 265–303 (2023), https://doi.org/10.4204/EPTCS.384.14, https://arxiv.org/abs/2307.11136.
- M. S. Kesselring, J. C. Magdalena de la Fuente, F. Thomsen, J. Eisert, S. D. Bartlett, and B. J. Brown, *Anyon condensation and the color code*, PRX Quantum **5**, 010342 (2024), https://doi.org/10.1103/PRXQuantum.5.010342, https://arxiv.org/abs/2212.00042.
- O. Higgott and N. P. Breuckmann, *Constructions and performance of hyperbolic and semi-hyperbolic Floquet codes*, PRX Quantum **5**(4), 040327 (2024), https://doi.org/10.1103/PRXQuantum.5.040327, https://arxiv.org/abs/2308.03750.
- J. C. Magdalena de la Fuente, *Dynamical weight reduction of Pauli measurements* (October 2024), https://arxiv.org/abs/2410.12527.
- A. Fahimniya, H. Dehghani, K. Bharti, S. Mathew, A. J. Kollár, A. V. Gorshkov, and M. J. Gullans, *Fault-tolerant hyperbolic Floquet quantum error correcting codes*, Quantum **9**, 1849 (2025), https://doi.org/10.22331/q-2025-09-05-1849, https://arxiv.org/abs/2309.10033.
- E. X. Fu and D. Gottesman, *Error correction in dynamical codes*, Quantum **9**, 1886 (2025), https://doi.org/10.22331/q-2025-10-20-1886, https://arxiv.org/abs/2403.04163.
- K. Blackwell and J. Haah, *The code distance of Floquet codes* (October 2025), https://arxiv.org/abs/2510.05549.
- S. Jacoby, A. Retzker, and F. Pastawski, *Stairway codes: Floquetifying bivariate bicycle codes and beyond* (February 2026), https://arxiv.org/abs/2603.00228.
- B. Rodatz, B. Poór, and A. Kissinger, *Floquetifying stabiliser codes with distance-preserving rewrites*, Quantum **10**, 2202 (2026), https://doi.org/10.22331/q-2026-09-03-2202, https://arxiv.org/abs/2410.17240.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
