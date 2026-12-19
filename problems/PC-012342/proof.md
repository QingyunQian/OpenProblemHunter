# A logarithmic thermal mutual-information bound from the hopping rank alone

[PC-12342 · Sharp low-temperature power for mutual information across one spin-chain cut](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12342) · Partial result

## Finite matrices without translation invariance

Let $H=c^\dagger h c$, $h=h^*$, $W=\|h\|$, $r=\mathrm{rank}(h_{LR})$. The one-body density is $C=(1+e^{\beta h})^{-1}$ and $C_0$ is its block diagonal part. In nats the mutual information is $\mathrm{tr}[s(C_0)-s(C)]$ with binary entropy $s$. Indeed diagonalizing a Gaussian restriction gives independent occupation probabilities equal to the eigenvalues of its compressed covariance, by Wick factorization. For an open XX chain the Jordan–Wigner order is left then right. Even observables on the right have cancelling external parity strings and odd ones vanish by number symmetry. Thus both spin reductions have those same entropies. Earlier thermal free-fermion results motivate the logarithmic scale. The estimate here uses only norm and cut rank.

Extend $s$ by zero outside $[0,1]$. A signed rank-one Hermitian update of norm $t\le1$ changes its trace by at most $4\sqrt t$. By interlacing, the intervals between paired ordered eigenvalues have disjoint interiors and total length $t$ by the trace formula. Integrate $|s'|$ over their union inside the unit interval. Each of $-\log x,-\log(1-x)$ contributes at most $t(1-\log t)\le2\sqrt t$. Intermediate matrices need not be contractions. Decomposing $C-C_0$ spectrally now bounds mutual information by $8\sum_j\sqrt{\sigma_j(C_{LR})}$.

## One space per frequency scale

Let $\omega_k=(2k+1)\pi/\beta$, $k\ge0$. The log derivative of the product for $\cosh(\beta x/2)$ gives
$$C=I/2-\beta^{-1}\sum_{k\ge0}[(h-i\omega_k)^{-1}+(h+i\omega_k)^{-1}].$$
The product follows by dividing the sine products for double and single argument and substituting an imaginary argument. Pair the signs for convergence. Set $a_0=\pi/\beta$ and take the smallest $J\ge0$ with $A=2^J a_0\ge 2W$. The zero Hamiltonian is immediate.

In each dyadic band $[a,2a)$ below $A$, expand each resolvent about the same-sign pole at $1.5a$ through powers $R,\ldots,R^m$ of the central resolvent. The operator error per pole is at most $3^{-m}/a$ by the finite geometric identity and the exact resolvent norm bound. The band contains at most $\beta a/\pi$ positive poles. By block inversion $R_{LR}$ has rank at most $r$. The left column space of all cross blocks through power $m$ lies in the sum of $R_{LL}^j\operatorname{ran}R_{LR}$ for $0\le j<m$, by block multiplication. Thus the band approximation has rank at most $2mr$ and error at most $2\cdot3^{-m}/\pi$.

For $\omega\ge A$ expand instead in powers $I,h,\ldots,h^{m-1}$. The constant terms cancel, the cross rank is at most $mr$ by the same argument, and the error per sign is at most $(W/\omega)^m/\omega$. Summing over dyadic bands gives at most $4\cdot2^{-m}/\pi$ for $m\ge1$ after division by $\beta$. These estimates for **one band at a time** avoid accumulating an error proportional to $J$.

## Summation without an extra logarithm

For each band block and for the whole high-frequency tail the norm is at most two by the pole count and, for the tail, the $m=1$ estimate. Its singular values after index $2mr$ are at most $2\cdot2^{-m}$, also valid at $m=0$. Thus the sum of their square roots is bounded by $2r\sqrt2/(1-2^{-1/2})$.

For completeness, this functional is subadditive. For any matrix $X$,
$\sum_i\min(\sigma_i(X),t)=\inf_Y(t\,\mathrm{rank}\,Y+\|X-Y\|_1)$,
where the norm is nuclear. Truncation attains the infimum, and rank-$k$ interlacing bounds the residual below by the tail after $k$. Adding two trial matrices proves subadditivity. Integrate with weight $t^{-3/2}/4$ to get the square-root sum. Consequently
$$I_\beta\le\frac{16\sqrt2}{1-2^{-1/2}}\,r(J+1).$$
Nearest-neighbor hopping gives $r\le1$ even with arbitrary disorder. A two-site chain with nonzero hopping and zero field has a unique entangled ground state, so a uniform negative power is impossible even in this subclass.

## Scope

The result covers quadratic number-conserving chains and does not control the general interacting worst case. The numerical example is a check of the proof ingredients.

## Sources

- [Bernigau, Kastoryano and Eisert, Mutual information area laws for thermal free fermions](https://arxiv.org/abs/1301.5646)
- [Kuwahara, Alhambra and Anshu, Improved thermal area law](https://arxiv.org/abs/2007.11174)
