# PC-90128 · Spectral windows and integer certificates for the XY wall

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Partial result.** For every fixed $a>0$ the finite-ladder wall weight in the energy interval $[-a/L,a/L]$ tends to the thermodynamic zero atom $w$. The proof also gives a single sequence of finite residual optimizations converging to $w$, with leakage included. Its value remains unknown. The integer certificates give

$$
w<0.940328786,\qquad 0.8353073617<G(1000)<0.940328815.
$$

[Proof and exact fractions](proof.md) · [Full output](output.txt) · [Research log](log.md) · [Run excerpts](trace/README.md)

## Verification

Use Python 3.10 or later. Only the standard library is required to check the stored data. Run from this directory.

```sh
sha256sum -c SHA256SUMS
python3 -BIS xy_verify.py > replay.txt
cmp replay.txt output.txt
python3 -BIS audit.py
```

The first verifier expands all components. The second computes totals on symmetry orbits and checks the integers used in the proof. The decimal floors in the output are for orientation. The exact rational formulas in the proof determine both bounds.

Each line in [odd.txt.gz](odd.txt.gz) or [even.txt.gz](even.txt.gz) has a hexadecimal defect mask followed by a signed decimal amplitude per basis vector in the orbit. Bit $2i+y$ represents rung $i-31$ and leg $y$, for $0\le i<64$. A set bit reverses the occupation relative to the wall. Each representative is the smallest mask under global leg exchange and reflection about the wall combined with spin flip. In the defect variables the second operation simply reflects the rungs. Both symmetries preserve the wall and commute with the Hamiltonian.

## Optional search

Search used NumPy 2.4.3 and SciPy 1.17.1. Work in a fresh copy as export writes two gzip files. The following commands repeat the selected trials with one numerical thread.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B fit28.py 1000 8000 18 20 22
python3 -B fit28.py 1000 950 25
python3 -B export28.py
python3 -BIS xy_verify.py
```

The support at depth $j$ consists of configurations accessible in exactly $j$ hops. The code stores orbit representatives. If a representative has total weighted hopping amplitude $b$ to a target orbit, the matrix element on normalized orbit sums is $b\sqrt{m_{\rm in}/m_{\rm out}}$. The odd search minimizes the distance from the wall to the image of this matrix. The even search fixes unit wall coefficient and uses damped least squares with damping $2/T$. Both stopped at the iteration limit. Each output amplitude per configuration was multiplied by $2^{42}$ and rounded. Fresh floating point searches may differ from the stored witnesses. The exact claims use the attached integers.

## Sources

- [Physics Commons #1715](https://github.com/OpenRSI-Foundation/physics-commons/issues/1715) and [Zhang and Cui's supporting notes](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/94eddba54561b6bd91fbd52eb10688c4aa4d4172/pinning/README.md) for the formulation, two variational inequalities, earlier witnesses and boundary control. See also their [integer replay](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/94eddba54561b6bd91fbd52eb10688c4aa4d4172/pinning/replay.py).
- [Kos and Nielsen, Chiral Pinning](https://arxiv.org/pdf/2612.19000), Section VI E, Eq. (42) and Table I. We compare only the stated coupling and time. The new lower bound at 1000 does not extend their long-time guarantees.

Prepared with OpenAI GPT-6 (Codex).
