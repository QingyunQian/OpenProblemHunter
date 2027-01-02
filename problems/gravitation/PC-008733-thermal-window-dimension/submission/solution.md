# Two-sided finite-window tests of a unitary static patch using a thermal correlator

PC-8733 · [Finite-dimensional quantum dynamics for a cosmological horizon](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For N lag samples I bound the required number of energy gaps from below, including a uniform error allowance. Conversely a direct sum of two-level blocks at the same temperature approximates any band-limited scalar thermal autocorrelation to error ε over time T with dimension O(ε⁻² log(2+ΩT/ε)). This separates exact decay from operational finite-window agreement.

A conditional test of the dogma for a closed stationary patch with time-independent Hamiltonian. One observable does not specify its full algebra. The construction is a thermal simulator and does not derive a de Sitter Hilbert space from gravity.

What can an observer infer about an entropy-sized Hilbert space from the persistence or decay of a stationary thermal two-point function?

## A finite observation can already bound dimension

Assume an autonomous system of dimension $d$ and a stationary density matrix. For a Hermitian, mean-subtracted, nonconstant patch observable $A$, normalize $C(t)={\rm Tr}(\rho A(t)A)/{\rm Tr}(\rho A^2)$. Set $\hbar=1$. In a common energy and density eigenbasis this is the characteristic function with sign $e^{-i\omega t}$ of a positive probability law. Its weights before combining gaps are proportional to $\rho_i |A_{ij}|^2$ at $\omega=E_j-E_i$. There are at most $d(d-1)+1$ distinct gaps, possibly fewer after sampling.

Sample at step $\tau$. Combine equal phases into weights $p_j$. For any integer $N\ge2$,

$$
F_N=\frac1N\left[1+2\sum_{n=1}^{N-1}(1-n/N)|C(n\tau)|^2\right]
=\sum_{jk}p_jp_k\left|\frac1N\sum_{a=0}^{N-1}e^{ia(\omega_j-\omega_k)\tau}\right|^2
\ge\sum_j p_j^2\ge\frac1{d(d-1)+1}.
$$

Equivalently $F_N$ is the normalized squared Frobenius norm of a trace-$N$ Gram matrix of time-translated operators. No absence of degeneracy, random matrix assumption, infinite-time limit or guessed recurrence time is needed. If a target $c_n$ is valid to absolute complex error $\epsilon_n$ on this grid, replace $|C|$ on the left by $\min(1,|c_n|+\epsilon_n)$ to get $B_N$. A proposed dimension must obey $d(d-1)+1\ge1/B_N$. For square-summable targets and exact data this grows at least linearly in $N$. Exact asymptotic decay alone also excludes fixed $d$ by Cesàro convergence. With persistent precision floor $\epsilon$, the test eventually loses resolving power near $d\sim1/\epsilon$.

For a concrete patch application write $d_0=\lceil e^{S_{\rm GH}}\rceil$. If a probe is predicted to satisfy $|c_n|\le r^n$, $0<r<1$, with error $\epsilon$, a sufficient exclusion test is

$$
\epsilon^2+\frac{1+2r^2/(1-r^2)+4\epsilon r/(1-r)}{N}
<\frac1{d_0(d_0-1)+1}.
$$

This follows by summing the two geometric series and bounding the constant term with its actual triangular weight. At large entropy it asks for accuracy of order $e^{-S_{\rm GH}}$ or better and a window of order $e^{2S_{\rm GH}}$ steps for fixed $r$. These are sufficient resources for this test. A perturbative late-time calculation with unspecified remainder cannot certify this inequality.

## Conversely, enforce detailed balance exactly

Take a normalized target spectral measure supported in $[-\Omega,\Omega]$ with Gibbs detailed balance $dP(-\omega)=e^{-\beta\omega}dP(\omega)$ for $\omega>0$. Fold to positive frequencies including zero. Then $c(t)$ averages

$$
f_\omega(t)=\frac{e^{-i\omega t}+e^{-\beta\omega}e^{i\omega t}}{1+e^{-\beta\omega}}.
$$

Draw $m$ frequencies from the folded law. Give block $j$ energies $b_j$ and $b_j+\omega_j$, with $b_j=\beta^{-1}\log(1+e^{-\beta\omega_j})$, $\beta>0$. The partition function of **each** block is one. Use the direct sum of Pauli X in these bases. Its full Gibbs mean vanishes, its squared operator is identity, and its normalized correlator is exactly the sample mean of $f$. Zero frequencies give degenerate blocks. This realizes the required Boltzmann weights without coupling to an external stochastic bath.

Both mean and target have derivative bounded by $\Omega$. On $[0,T]$ use $K=1+\lceil4\Omega T/\epsilon\rceil$ points including endpoints (constant case trivial). If each grid error is at most $\epsilon/2$, the uniform error is at most $\epsilon$. For either component in $[-1,1]$ Hoeffding's bound at $\epsilon/(2\sqrt2)$ and a union bound give failure probability at most $4K\exp(-m\epsilon^2/16)$. Thus $m>16\log(4K)/\epsilon^2$ suffices for existence with $d=2m$. Negative times follow by conjugation. A two-sided discarded spectral tail of probability $\eta<1$ adds at most $2\eta$ by renormalization, preserving balance. This example also has Gibbs entropy between $\log m$ and $\log(2m)$.

There remains a large gap between the tests. The second argument is for one thermal observable with a finite measurement horizon. It supplies no simultaneous realization of gravity, locality, observer constraints, other correlators or a prescribed microscopic entropy. The first requires the same autonomous generator at all sampled times. In a genuinely evolving cosmology even that hypothesis needs a separate justification.

## Verification

Run python3 window.py with NumPy. A Gaussian spectral law of mean 1/2 and variance one has positive-to-negative detailed balance at β=1. The code samples its folded law, checks the Gibbs block weights and tests the triangular bound. At 10,000 samples with spacing two the target requires about 9,647 distinct sampled gaps at zero error and 4,898 at 1% absolute error. Tiny Gaussian terms from lag 50 onward are below floating-point precision. Finite draws illustrate sampling and are separate from the analytic uniform guarantee.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 window.py`.

## Sources

[Official statement for PC-8733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/)

- [Central dogma as formulated for black holes](https://arxiv.org/abs/2006.06872)
- [Goheer, Kleban and Susskind on de Sitter symmetry and finiteness](https://arxiv.org/abs/hep-th/0212209)
- [An Algebra of Observables for de Sitter Space](https://arxiv.org/abs/2206.10780)
