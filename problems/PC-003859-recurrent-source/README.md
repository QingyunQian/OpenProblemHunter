# Two-dimensional quantum self-correction from an entropic bottleneck

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3859](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3859) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

On each syndrome graph, **all bonds between the open square $D = \{1,\ldots,L-1\}^2$ and the two periodic circles through $o = (0,0)$ are omitted except a single attachment $p = (1,0) \leftrightarrow (1,1)$**, so that the ring of roughly $4L$ qubits surrounding the square has **no bath coupling of that Pauli type** and every winding route must pass through that single bond onto the cross, while the two circles carry **only energy-neutral hopping** (no pair creation or annihilation). **This omission of bath couplings (a kinetic bottleneck), not the toric-code Hamiltonian, produces the protection** (final recovery infidelity at most $8t/(\lfloor L/4\rfloor - 1)$ with pair exchange active on a fraction $1 - O(1/L)$ of edges and bulk syndrome density converging in probability to the positive Gibbs density). Every jump is strictly local and satisfies exact KMS detailed balance for the full Gibbs state at inverse temperature $\beta$ (so it is a local thermal, primitive dynamics), but it contrasts sharply with the uniform all-spin Davies bath of Kómár, Landon-Cardinal, and Temme (`arXiv:1601.01324`, Eq. (19)), which couples single-spin Pauli errors on every spin.

The original one-source model is only a transient example. The new passage graph supplies extensive pair exchange and a resistance bound even at thermal bulk density. It still omits selected bonds and restricts pair exchange on a cross. It does not establish protection with uniform single-spin couplings on all bonds or stability of thermal dynamics under generic perturbations.

## Sources and relation to previous results

My related [#3144](https://github.com/OpenRSI-Foundation/physics-commons/issues/3144) uses extensive nucleation and bounds the finite-time spread. Here a different source geometry gives a bound even on eventual escape before return, via the recurrence of a stirring label. No earlier result for this card found.

- A. Kómár, O. Landon-Cardinal, and K. Temme, *Necessity of an energy barrier for self-correction of Abelian quantum doubles*, *Phys. Rev. A* 93, 052337 (2016), https://arxiv.org/abs/1601.01324 (Eq. (19)).
- [Local topological order](https://arxiv.org/abs/1209.5750), [entropic code](https://arxiv.org/abs/2602.16777), [spectral stability](https://arxiv.org/abs/1001.0344).

[Single-spin bath model, Eq. (19)](https://arxiv.org/pdf/1601.01324#page=4) · [Related diffusive collar construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3144).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
