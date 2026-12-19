# A logarithmic thermal area law with an arbitrary interacting half-chain

## Statement

Use nats. Take any finite system $A B$ with $\dim A=2^l$ and **any** Hermitian $H$. Choose $2l$ Majoranas $c_i$ generating the full matrix algebra of $A$, so $\{c_i,c_j\}=2\delta_{ij}$. They act trivially on $B$. On all operators use
$$
(X,Y)_\rho=\tfrac12\operatorname{Tr}\rho(X^\dagger Y+YX^\dagger),\qquad
\rho=e^{-\beta H}/Z,\quad {\cal L}X=[H,X].
$$
Let $P$ be orthogonal projection in this metric onto the linear span of these Majoranas. Let $g_j$ be the nonzero singular values of $(1-P){\cal L}P$. Then, at every finite $\beta>0$,
$$
 I(A:B)_\rho\ \le\ 8\sum_j\sum_{k\ge0}\min\left\{\frac1{a_k},\frac{\beta g_j}{a_k^2}\right\}
 \ \le\ 24\sum_j\log(1+\beta g_j),\qquad a_k=(2k+1)\pi .
$$
This only counts the part of the Heisenberg equations that escapes the linear span. The many-body bandwidth, Hilbert space dimension of $B$, parity symmetry and a gap are immaterial.

**Spin-chain consequence.** Let all terms inside the left interval give a quadratic Majorana Hamiltonian in Jordan–Wigner order starting at the far left. Allow an arbitrary interacting right interval and arbitrary spin terms crossing the cut on the last $b$ left sites with sum of norms at most $J$. No Gaussian assumption is made on the Gibbs state. Then
$$
 I\le 48 b\log(1+2\sqrt{2b}\,\beta J).
$$
Indeed, quadratic terms close exactly, right terms commute and crossing terms commute with every Majorana ending before the last $b$ sites. The $c_i$ are orthonormal in this metric. At most $2b$ residual columns survive, each of norm at most $2J$ by the operator norm bound. This includes arbitrary pairing, disorder, many-body boundary coupling and an extensive interacting bath. One can exchange sides. If the last $d$ left sites themselves contain arbitrary interactions, move the cut left by $d$ and add $2d\log 2$ by the chain rule and the entropy bound on the removed sites.

## 1. A projection hidden in the thermal correlation matrix

The commutator is self-adjoint in the stated inner product since $[H,\rho]=0$. In an energy eigenbasis the matrix unit $|n\rangle\langle m|$ has squared norm $(p_m+p_n)/2$ and eigenvalue $E_n-E_m$, where $p_n$ is the Gibbs weight. Write
$$
 f(x)=1/(1+e^{-\beta x}),\quad k(x)=1/(2\cosh(\beta x/2)),\quad
 \Pi=\begin{pmatrix} f({\cal L})& i k({\cal L})\\-i k({\cal L})&1-f({\cal L})\end{pmatrix}.
$$
This is an orthogonal projection by $k^2=f(1-f)$. On two copies of operator space let $\widehat P=P\oplus P$ and $C=\widehat P\Pi\widehat P$ restricted to its range of compression.

Here is a spin-tensor-product justification of the entropy estimate, including the fermionic signs. Vectorize $\sqrt\rho$ as a normalized pure state on $AB A'B'$ in a product basis. Put $Z_A$ equal to the Majorana parity on $A$ and rotate the physical $A$ by $U=\exp(i\pi Z_A/4)$. On $AA'$ take the $4l$ Majoranas
$$
 M=(c_i\otimes I,\ Z_A\otimes c_i^T).
$$
Then $C_{ij}=\langle M_i M_j\rangle/2$ in this rotated state. For the first diagonal block the spectral weight is $(p_m+p_n)f(E_n-E_m)/2=p_m/2$, yielding $\operatorname{Tr}\rho c_i c_j/2$. Transposition reverses the order for the second block. For the cross term $U^\dagger c_i Z_A U=i c_i$, yielding $i\operatorname{Tr}\sqrt\rho c_i\sqrt\rho c_j/2$ by vectorization, as required by the geometric mean weight. No parity property of $H$ is used.

Monotonicity under discarding the copies bounds $I(A:B)$ by twice the entropy of $AA'$ before or after the local rotation. To bound this entropy, bring the real antisymmetric part of $C$ to two-by-two blocks by a real orthogonal transformation of the Majoranas. The resulting mode occupations have probabilities $\lambda_s,1-\lambda_s$, the paired eigenvalues of $C$. Dephasing in their joint occupation basis cannot decrease entropy, and the classical joint entropy is at most the sum of the marginal entropies. Hence for $s(x)=-x\log x-(1-x)\log(1-x)$,
$$
 I(A:B)\le\operatorname{tr}s(C)\le2\operatorname{tr}\sqrt{C-C^2}
   =2\|\widehat P\Pi(1-\widehat P)\|_1 .
$$
The scalar bound follows from $-\log x\le(1-x)/\sqrt x$ and $\sqrt{x}+\sqrt{1-x}\le2$. The last equality uses $\Pi^2=\Pi$. The norm here is the nuclear norm.

## 2. Summing the cross resolvents

Put $\omega_k=a_k/\beta$ and $R_\pm=({\cal L}\mp i\omega_k)^{-1}$. For each sign,
$$
 \sigma_j(P R_\pm(1-P))\le\min\{1/\omega_k,g_j/\omega_k^2\}.
$$
The first bound is the resolvent norm. For the second, the block row equation expresses the block as the product of the negative compressed-operator resolvent $(P{\cal L}P\mp i\omega_k P)^{-1}$ on $P$, the off-diagonal block $P{\cal L}(1-P)$ and $(1-P)R_\pm(1-P)$. Both outer factors have norm at most $1/\omega_k$.

For clarity, the scalar expansions used here are
$$
 f(x)-1/2=\beta^{-1}\sum_{k\ge0}\frac{2x}{x^2+\omega_k^2},
 \qquad k(x)=\beta^{-1}\sum_{j\ge0}(-1)^j\frac{2\omega_j}{x^2+\omega_j^2}.
$$
Expand $e^{tx}$ on $0<t<\beta$ in the antiperiodic Fourier modes. Its coefficients are $-(1+e^{\beta x})/[\beta(x-i\omega)]$ at signed odd frequencies. Evaluate the symmetric sum at zero (midpoint of the antiperiodic jump) and at $\beta/2$, respectively. Pairing opposite signs gives exactly the two formulas. The cross blocks converge absolutely in nuclear norm by the second resolvent bound.

For each pole the two-by-two matrix coefficient of $R_+$ in $\beta\Pi$ is $\left(\begin{smallmatrix}1&(-1)^k\\-(-1)^k&-1\end{smallmatrix}\right)$, with transpose for $R_-$. Both have nuclear norm two. The triangle inequality now gives the first claimed bound. For $t=\beta g_j$ the decreasing summand is at most its value at $\pi$ plus the integral from $\pi$ to infinity divided by $2\pi$ after summation. For $t\le\pi$ this gives $3t/(2\pi^2)$, otherwise $1/\pi+(1+\log(t/\pi))/(2\pi)$. Each is at most $3\log(1+t)$.

## 3. Matching logarithmic order within the class

Take the open nearest-neighbor XX chain with one-particle hopping $-1$ on $2L$ sites, $n=2L+1$, $\beta=n^2$. The orbitals are $\sqrt{2/n}\sin(\pi jk/n)$ with energies $-2\cos(\pi k/n)$. The zero-temperature covariance for $i\ne j$ is
$$
 C^0_{ij}=\frac1{2n}\left[
 \frac{\sin(\pi(i-j)/2)}{\sin(\pi(i-j)/(2n))}
 -\frac{\sin(\pi(i+j)/2)}{\sin(\pi(i+j)/(2n))}\right]
$$
by summing the first $L$ orbitals. For odd separation $d\le L/4$ across the middle, the first term has magnitude at least $1/(\pi d)$ and the image term at most $1/n$. The smallest absolute energy is at least $2/n$, hence the thermal covariance differs by at most $e^{-2n}$ in operator norm. For $L\ge16$ this leaves $|C^\beta_{ij}|\ge1/(2\pi d)$.

For this Gaussian example $I=\operatorname{tr}[s(C^\beta_{\rm diag})-s(C^\beta)]$ with the cross blocks removed in the first term, by diagonalizing the restricted fermion occupations. The spin reductions agree because the exterior Jordan–Wigner strings cancel on even monomials and odd expectations vanish. Concavity of $s(x)+2x^2$ and averaging over the sign of the cross blocks yield $I\ge4\|C^\beta_{LR}\|_F^2$. There are $d$ pairs per such separation, giving $I\ge\pi^{-2}\sum_{d\ {\rm odd}\le L/4}1/d=\Omega(\log\beta)$. For every large $\beta$ take the largest odd $n\le\sqrt\beta$ instead. Thus the subclass has exact worst-case order $\Theta(\log\beta)$.

## Scope and prior work

The earlier note treated globally number-conserving quadratic Hamiltonians. Here the spectral problem lives on **all operators**, which permits an arbitrary nonlinear half. Arunachalam et al. study efficient thermofield descriptions with a constant-size impurity. No bound on the size or internal complexity of the interacting half is needed here. For two extensively interacting sides the residual rank can grow with chain length. This result leaves the unrestricted exponent open and is compatible with Zhang's quarter-power construction.

- [Kuwahara, Alhambra and Anshu, improved thermal area law](https://arxiv.org/abs/2007.11174)
- [Zhang, thermal mutual information of order beta to the one-quarter power, version 1](https://yuxuanzhang1995.github.io/assets/pdf/agentic/thermal-mutual-information-quarter-power-v1.pdf)
- [Arunachalam et al., quantum impurity models](https://arxiv.org/abs/2610.02130)
- [Kuwahara, discussion of the general problem](https://arxiv.org/abs/2610.15199)
