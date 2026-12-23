# Clean disk determinants in the exterior and a surface-size singular-value test

For [PC-90569](https://github.com/OpenRSI-Foundation/physics-commons/issues/4141) put $`\phi(E)=\inf_\mu R_E(\mu)`$. Call a tilt regular at $E$ if its torus avoids $E$ and both coordinate winding numbers of $f-E$ are zero. Let $U$ be the unbounded component of the open set admitting **some** regular tilt. The tilt need not stay fixed along a path.

**Theorem.** On each compact $K\subset U$, the clean disk has at most $`O_K(L)`$ eigenvalues counted with multiplicity. For almost every $E\in U$,

$$
 \left|\frac1{N_L}\log|\det(T_L-E)|-\phi(E)\right|
 =O_E(\log(2L)/L).
$$

In particular this solves the almost-everywhere question for the subclass where the complement of $U$ has area zero. Section 3 gives a separate quantitative reduction at **all** energies, including in the absence of a regular tilt.

[Wang, Song and Wang](https://arxiv.org/abs/2212.11743) proposed the law and gave the central-hole argument. The general upper bound and the square/diamond distinction are discussed at [Open Quantum Problems M17](https://openquantumproblems.com/p/M17). [Goel](https://hexagonmath.org/pdf/2612.01825v1) proves a weak-disorder law with tilted volume estimates. Here the issue is the lower bound for the clean determinant, including possible isolated finite-volume zeros. We use propagation of a surface-order logarithmic estimate from infinity, with no random modification.

## 1. Local one-sided estimate

The Ronkin integral is convex in the tilt: restrict to a complex line in a real direction, average the subharmonic log modulus and use invariance under imaginary translations. Log integrability also follows from the slicing estimate below. At a regular tilt its gradient is the winding vector by differentiating and using the argument principle. This tilt therefore minimizes, and the same tilt remains regular locally in $E$. Thus $\phi$ is harmonic on $U$.

Use the diagonal similarity by $e^{\mu\cdot x}$ and let $A$ be the resulting finite section of $`g=f(e^\mu z)-E`$. Put $`N=N_L`$ and let $G$ be the compression of the full-lattice convolution with symbol $`|g|^2`$. We have $`A^*A\le G`$. In a normalized plane wave on the disk the quadratic form of $G$ equals $`|g|^2`$ at that frequency up to $`O(1/L)`$, uniformly, using the Fourier sign convention giving $g$ as multiplier. Indeed each fixed displacement loses $`O(L)`$ out of $N\asymp L^2$ pairs, by covering the boundary layer with unit cells. The normalized plane waves integrate to $I/N$. Jensen in the spectral measure of each wave therefore gives

$$
 \log|\det A|\le\tfrac12\log\det G
 \le \frac N2\int\log(|g|^2+C/L)\,dm ,
$$

where $dm$ is normalized torus measure. On a regular neighborhood $`|g|`$ is bounded below, so

$$
 D_L(E)=N\phi(E)-\log|\det(T_L-E)|\ge -C L . \tag{1}
$$

This is locally uniform by finite covers. At infinity subtract $`\log|E|`$ per site from both potentials and use the symbol $1-f/E$ with tilt zero. In this chart (1) still holds and $`D_L(\infty)=0`$.

## 2. Propagation and zeros

The superharmonic function $`D_L`$ on $U\cup\{\infty\}$ satisfies $`-\Delta D_L=2\pi\sum_\lambda\delta_\lambda`$ there, with multiplicities. On each fixed compact subset its $L^1$ norm is $`O(L)`$. Here are details. Cover a path from infinity by finitely many chart disks with their fourfold enlargements compact in the domain, adjacent disks overlapping on open sets. Add a common multiple of $L$ so the function is nonnegative throughout these enlargements. The super-mean inequality at infinity bounds the integral on the initial disk. An overlap then contains a point with value $`O(L)`$, by its fixed positive area. A disk centered there of twice the next radius covers the next disk and stays inside its fourfold enlargement. Repeat, using bounded area changes on compact chart overlaps, and use finitely many paths for a compact cover. Testing the distributional Laplacian against a smooth majorant of a compact set now bounds its eigenvalue count by $`O(L)`$.

In a bounded disk compactly contained in $U$, add to $`D_L`$ the sum of $`\log|E-\lambda|`$ over eigenvalues in that disk. The result extends harmonically there with $L^1$ norm $`O(L)`$ by the count and uniform local log integrability. It is $`O(L)`$ on the concentric half disk by the harmonic mean inequality. Remove disks of radius $L^{-3}$ around all finite-volume eigenvalues, even those outside the chart. Their total area summed over $L$ is finite since $`N=O(L^2)`$. For almost every $E$, eventually each of the $`O(L)`$ log terms has size $`O(\log(2L))`$. A countable disk cover proves the stated rate.

For an example take $`h=z_1+z_1^{-1}+z_2+z_2^{-1}`$ and $f=h+i h^2$. The image of the unit torus is the parabolic arc $t+it^2$, $-4\le t\le4$. Its complement is connected, so zero tilt is regular throughout that complement by continuation from infinity. The support satisfies the interior condition. These clean sections are nonnormal: if $P,Q$ compress $h,h^2$, respectively, then $`(PQ)_{(L,0),(L-1,0)}=4`$ and $`(QP)_{(L,0),(L-1,0)}=9`$ by counting the allowed single steps and unrestricted double steps. Thus the result is not a spectral mapping identity for finite matrices.

## 3. What remains at arbitrary energy

Fix any $E$ and a minimizing tilt. One exists since the Ronkin integral dominates $`\log|a_v|+v\cdot\mu`$ at every nonzero vertex $v$ of the Newton polygon: slice in an integral direction uniquely maximizing at $v$ and use the one-variable leading coefficient bound. The interior hypothesis gives coercivity. Choose an integral direction separating all exponents, including zero, and let $q$ be their projected width. Then

$$
 m\{|g|<t\}\le C t^{1/q}\quad(0<t\le1).
$$

Indeed on a corresponding circle, after clearing a monomial the leading coefficient has fixed nonzero modulus. A product of $q$ root distances can be small only near one of the roots. Each such arc has length $`O(t^{1/q})`$. Average over starting phases. This also bounds the integral of $`\log(1+C/(L|g|^2))`$ by $`O(L^{-1/(2q)})`$ using layer cake and integrability of $`(e^s-1)^{-1/(2q)}`$ on the positive half-line.

Let $`b_L`$ count sites outside the disk reached by one supported hop from it. Let $`s_1\le\cdots\le s_N`$ be the singular values of the tilted section. For all sufficiently large $L$,

$$
 \frac1N\sum_{j>b_L}\log s_j=\phi(E)+O_E\left(L^{-1/(2q)}\right). \tag{2}
$$

To see this, $`G-A^*A`$ is the Gram matrix of the discarded output rows, of rank at most $`b_L=O(L)`$. The eigenvalues $`\gamma_j`$ of $G$ in increasing order obey $`\gamma_{j-b_L}\le s_j^2\le\gamma_j`$ for $`j>b_L`$. Also $`c N^{-2q}\le\gamma_j\le C`$: a normalized disk vector has Fourier modulus at most $\sqrt N$, so at most half its mass lies where $`|g|<c' N^{-q}`$ for small $c'$. Hence replacing the sum in (2) by $\frac1{2N}\log\det G$ costs $`O(\log L/L)`$. The upper estimate is Section 1 with the layer cake bound. The reverse inequality $\log\det G\ge 2N\phi$ follows by scalar Jensen for each orthonormal eigenvector of $G$ in Fourier representation, since the squared Fourier moduli sum to $N$ at each frequency.

In particular even clipping all singular values below $`e^{-a_L}`$ gives the target if $`a_L/\log L\to\infty`$ and $`a_L/L\to0`$. For the actual determinant the exact remaining condition is $`\sum_{j\le b_L}\log^-(s_j)=o(N)`$, interpreting a zero as infinite cost. The argument in Section 2 establishes that condition almost everywhere in $U$. It gives no general propagation across a nonharmonic region, so positive-area interior cases remain open.

Run `python3 check.py` to check the nonnormal example and boundary-row counts by integer arithmetic.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
