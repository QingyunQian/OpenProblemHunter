# A finite-moment characterization of shell participation at minimum Maxwell gap contrast

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-003622 • Main results

Fix the reciprocal basis matrix $B$ with $|\det B|=1$, the band number $n$, and a shell. For definiteness take $0.85R\le |Bm|\le1.12R$, $R=(3n/\pi)^{1/3}$. Let $S$ contain one index per antipodal pair, $M=|S|$. Work with measurable binary periodic indicators as in the question, with no minimum feature size. Use relative **permittivity** contrast $c>1$. Define $s=N_{\rm eff}$ from the thresholded indicator, with value zero at zero shell weight.

We give an exact characterization of all accumulation values along sequences with $c$ tending to its infimum. Its inputs are the lattice, $n$ and the finite list $S$. It uses limits of **finite semialgebraic optimizations**. It need not be fast, and it gives no universal stopping tolerance or single preferred numerical count.

1. The entire set of attainable pairs $(c,s)$ with a strict complete gap is an increasing union of compact semialgebraic sets $E_j$ specified below. Every such pair can also be attained by thresholding some finite trigonometric polynomial. The polynomial may use arbitrarily high frequencies.
2. If $c_j=\min_{E_j} c$ after the first nonempty set, then $c_j\downarrow c_*$. For any real $t$, the distance from $t$ to the set $\mathcal C$ of all optimal limiting counts is
$$
 d(t,\mathcal C)=\lim_{p\to\infty}\lim_{j\to\infty}
 \left[\min_{(c,s)\in E_j} \big(|s-t|+pc\big)-pc_j\right].
 \tag{1}
$$
Thus $\mathcal C$ is exactly the zero set of (1). In particular this tests the full limiting set, including disconnected possibilities and the isolated count zero. If every $E_j$ is empty there is no gapped sequence.
3. There is a useful alternative to evaluating (1) in a weak-shell regime. Write $U=\max_k\lambda_n(k)$, $L=\min_k\lambda_{n+1}(k)$ for squared-frequency bands and $A=\sum_{m\in S}|a_m|$. If a gapped design satisfies
$$
 L> U\left(1+(c-1)\frac{4A}{1+4A}\right)^2,
 \tag{2}
$$
then, **at that same contrast**, every count in $\{0\}\cup[1,M]$ occurs when $M>0$. If (2) holds along any sequence tending to $c_*$, this is exactly $\mathcal C$. In particular, $0\in\mathcal C$ forces this conclusion. For $M=0$ the only possible count is zero.

The finite tests simultaneously control the whole Bloch zone. A binary material is recovered after certification, so off-shell coupling and the change of Fourier coefficients upon thresholding are accounted for.

## 1. A dual plane-wave lower bound

Use normalized cell measure and units in which the curl multiplier at index $m$ is $C_m=iB(m+\kappa)\times$ for $\kappa\in[-1/2,1/2]^3$. A common factor in all squared frequencies is immaterial. Use magnetic fields $u$ on the transverse planes $u_m\perp B(m+\kappa)$. At $\kappa=0$ keep two transverse constant modes by a directional limit. Precisely, write $\kappa=r e$ with $|e|=1$, $r\ge0$ satisfying the cube constraint, and use the plane perpendicular to $Be$ at $m=0$ also for $r=0$. This compact parameter space resolves the direction at zero. The corresponding two zero modes decouple at $r=0$.

For a binary indicator $\theta$ put $b=1+(c-1)\theta$, $a=1-(1-1/c)\theta=b^{-1}$. The Maxwell form is $Q(u)=\langle Cu,aCu\rangle$ on transverse periodic $H^1$ fields. Write $P_m$ temporarily as $P$ for the projection to $\|l\|_\infty\le m$ on **all three components**. Restrict the forms below to transverse trial vectors on this finite list. Define

$$
 Q_m^+(u)=\langle Cu,(PaP)Cu\rangle,\qquad
 Q_m^-(u)=\langle Cu,(PbP)^{-1}Cu\rangle .
 \tag{3}
$$

The inverse is on the full finite range of $P$ before restricting trial vectors. Both matrices depend only on Fourier moments up to $2m$ in each index. Ritz gives $\lambda_i\le\lambda_i(Q_m^+)$. For the other direction use

$$
 Q(u)=\sup_v\{2\operatorname{Re}\langle Cu,v\rangle-\langle v,bv\rangle\}.
$$

Restricting $v$ to $\mathrm{ran}\,P$ gives $Q(u)\ge Q_m^-(Pu)$. Separately $Q(u)\ge c^{-1}\|Cu\|^2$. Fix a positive $\sigma$ no larger than the least singular value of $B$. The omitted transverse modes have $|B(l+\kappa)|\ge\sigma(m+1/2)$. For $0<\delta<1$ we obtain

$$
 Q(u)\ \ge\ (1-\delta)Q_m^-(Pu)
 +\delta\,c^{-1}\sigma^2(m+1/2)^2\|(I-P)u\|^2 .
$$

Min–max therefore yields the lower bound
$$
 \lambda_i\ge \min\{(1-\delta)\lambda_i(Q_m^-),
                         \delta\,c^{-1}\sigma^2(m+1/2)^2\}.
 \tag{4}
$$

Use $\delta=1/(m+1)$ for $m\ge1$. The second entry diverges uniformly in the Bloch parameter at fixed $c$.

## 2. Why finite tests certify every strict gap

For fixed material, (3) and (4) converge to the respective bands uniformly over the compact parameter space. Here are details because pointwise convergence alone would not justify testing complete gaps.

Take any convergent sequence of Bloch parameters and $m\to\infty$. At each fixed Fourier index the transverse projections converge, including at zero by our directional convention. Project a finite Fourier approximation of a limiting $i$-dimensional trial space onto the moving planes. Both its Gram matrix and its Maxwell matrix converge. Such approximations are dense in the transverse form norm. This gives the limsup inequality for the Ritz eigenvalues relative to the limiting exact bands.

For the liminf of $\lambda_i(Q_m^-)$ use the first $i$ orthonormal eigenvectors extended by zero. Their energies stay bounded by the upper trial estimate since $Q_m^-\le Q_m^+$, and $Q_m^-\ge c^{-1}\|Cu\|^2$. Hence their $H^1$ norms are uniformly bounded by transversality and invertibility of $B$. Pass to a subsequence converging weakly in $H^1$ and strongly in $L^2$ for every vector. The limits form an orthonormal transverse family. For any fixed combination with coefficients of unit Euclidean norm and any fixed trigonometric vector field $v$, the dual lower estimate
$$
 Q_m^-(u_m)\ge 2\operatorname{Re}\langle Cu_m,v\rangle-\langle v,bv\rangle
$$
holds eventually. Take the limit inferior, then the supremum over $v$, which gives $Q$ of the limit combination by density. Min–max on the limiting space yields the liminf claim. The same trial and compactness arguments for the exact forms give continuity of the limiting bands. Compactness now gives uniform convergence by contradiction.

It follows that $U<L$ holds precisely when there exists a sufficiently large finite cutoff with the upper estimate for band $n$ strictly below both entries of the lower estimate for band $n+1$ throughout the zone, with a common separator. Positivity of $b$ and continuity in its finite matrix entries make such a strict certificate stable under small changes of the finitely many Fourier moments involved.

## 3. Finite moments can be realized by an actual threshold

In a finite certificate replace $\theta$ in **both affine expressions** for $a,b$ by a real trigonometric polynomial $f$ with $0<f<1$. These are auxiliary matrices. No reciprocal relation between the two expressions is required at this step.

Let $\psi$ be the real basis of the constant and independent sine and cosine functions for all the finitely many moments to be matched, including the shell and the indices for (3). Choose a real cosine $g$ at a new frequency. Minimize over real vectors $z$
$$
 J(z)=\int (g+z\cdot\psi)_+-z\cdot\int f\psi .
$$
If $\epsilon\le f\le1-\epsilon$ then $J(z)\ge\epsilon\int |z\cdot\psi|-\int |g|$, coercive by finite-dimensional norm equivalence. A minimizer exists. For every $z$, the polynomial $g+z\cdot\psi$ is nonzero as a polynomial and has a null zero set, by iterating the univariate finite-root property and Fubini. Thus differentiating $J$ gives at its minimum
$$
 \int \mathbf1_{\{g+z\cdot\psi>0\}}\psi=\int f\psi.
 \tag{5}
$$

The binary threshold on the left matches exactly the tested moments. Its physical permittivity and inverse now satisfy the reciprocal identity and have precisely the matrices used in the certificate. It has exactly the claimed $s$. This is a finite trigonometric version of the vector-measure purification principle with a level-set representative.

If the stated lattice must be primitive also for the material, add pairs of frequencies $N e_i,(N+1)e_i$ in every integer coordinate direction, choosing $N$ beyond the polynomial degree and tested frequencies. First perturb $f$ by tiny nonzero cosines there, keeping it strictly inside $(0,1)$, then require (5) to match these moments too. Any period must have each coordinate integral in direct lattice coordinates. These extra coefficients leave every original test unchanged.

Conversely, given an actual gapped indicator, choose a strict finite certificate by Section 2. Its rectangular Fejér means $F_d$ satisfy $0\le F_d\le1$ and converge in every fixed Fourier coefficient. For small $\epsilon>0$ start with $f=(1-\epsilon)F_d+\epsilon/2$. Correct each shell coefficient to **exactly** $(1-\epsilon)a_m$ by adding that Fourier discrepancy and its conjugate. At sufficiently large $d$ the total uniform correction is below $\epsilon/4$. The resulting polynomial is strictly between zero and one. Its tested moments are as close to the original as desired and the shell ratio is unchanged, even when the shell vanishes. Thus every attainable pair has a polynomial certificate as well as an actual level-set realization.

## 4. Explicit hierarchy and limiting count

For integer $j\ge2$, take the union over $1\le m,d\le j$ with enough transverse trial dimensions for $n+1$. Use the following finite tests.

* Require $1+1/j\le c\le j$. Use real trigonometric $f$ of rectangular degree at most $d$ with $1/j\le f\le1-1/j$ on the torus.
* Use (3) with the two affine expressions evaluated on $f$. Require some $0\le h\le j$ such that uniformly over the compact Bloch parameter space,
$$
 \lambda_n(Q_m^+)\le h-1/j,\qquad
 (1-\delta)\lambda_{n+1}(Q_m^-)\ge h+1/j,\qquad
 \delta c^{-1}\sigma^2(m+1/2)^2\ge h+1/j .
$$
* For $w_l=|\widehat f_l|^2$ on $S$, allow either $\sum w_l=s=0$ or $\sum w_l\ge1/j$ with $s\sum w_l^2=(\sum w_l)^2$.

Project onto $(c,s)$ to obtain $E_j$. These tests are semialgebraic. Use sine and cosine coordinate pairs on unit circles to test $f$, real and imaginary parts for finite matrices, and the finite-dimensional min–max formula with orthonormal frames for ordered eigenvalues. An inverse can be represented by a matrix product equalling the identity. All quantifiers run over finitely many real variables. With algebraic $B,\sigma$ and a given shell list, real quantifier elimination is an effective finite procedure for each $j$. For arbitrary real lattice data the assertions are relative to those parameters.

The tests are closed with bounded variables after eliminating the matrix auxiliaries, since $f$ has bounded Fourier coefficients and the ordered eigenvalues are continuous. Each $E_j$ is compact and they are increasing. Sections 2 and 3 prove the exact union assertion. In particular the finite minima $c_j$ tend to the true infimum.

To see (1), take the closure of the union restricted to $c\le c_0$ for any fixed feasible cutoff contrast $c_0>c_*$. Its section at $c_*$ has precisely the limiting counts by sequential compactness. The inner limit in (1) is the infimum over the union of $|s-t|+p(c-c_*)$. It is bounded above by distance to the limiting section. As $p\to\infty$, near-minimizers therefore have $c\to c_*$ and every converging count subsequence has its limit in that section. This gives the reverse bound and proves the formula. The use of $c_j$ removes any need to know $c_*$ as an input.

## 5. A quantitative sufficient condition for all counts

Let $f_S$ be the shell Fourier sum of $\theta$ including both signs, so $\|f_S\|_\infty\le 2A$. Take $\rho>4A/(1+4A)$ just above this threshold, and put
$$
 f=(1-\rho)(\theta-f_S)+\rho/2 .
$$
It is bounded strictly between zero and one and its shell vanishes. Moreover
$\|f-\theta\|_\infty\le \rho/2+2(1-\rho)A=:e$.
As $\rho$ approaches its threshold, $e\to 4A/(1+4A)$.

In (3) the two auxiliary positive multiplication functions at $f$ are bounded above by $1+(c-1)e$ times their originals, since the original minima are at least $1/c$ and 1 respectively. The Ritz bound thus increases by at most that factor. The inverse-compression lower bound decreases by at most the same factor by order reversal of inversion. The discarded-mode bound is unchanged. Under (2), choose $\rho$ close enough to its threshold and then $m$ sufficiently large. Uniform convergence for the **original** material gives a strict gap certificate for the auxiliary moments of $f$. Its Fejér means retain the zero shell and the certificate for large degree.

Now add any sufficiently small prescribed shell vector to this polynomial. Both the positivity margin and the strict gap survive. Equation (5) realizes it on a binary structure. Vectors of magnitudes proportional to $(1,t,\ldots,t)$, $0\le t\le1$, continuously interpolate between counts 1 and $M$. The zero vector gives the separate count zero. This proves (2) and its limiting consequence. In particular any failure of full variability for $M>0$ forces the reverse of (2) on **every** design sufficiently close to the minimizing contrast.

The shell itself can be empty. For $B=I$ and the designated window it is empty at $n=2$, whereas at $n=3$ it contains six antipodal pairs. This illustrates why the finite list and lattice matter. These counts alone make no assertion of gap existence.

## 6. Exclusion test for an arbitrary proposed count

The same argument gives a design-dependent interval test that can be applied before taking either limit in (1). For the current shell vector $a=(a_m)_{m\in S}$, take a desired count $t\in\{0\}\cup[1,M]$ and define
$$
 D_t(a)=\inf_{v:\,N_{\rm eff}(v)=t}\sum_{m\in S}|a_m-v_m|.
$$
For $t=0$ only the zero vector is used. For $t>0$ the infimum may approach the tip of the cone. It suffices to optimize over magnitudes since matching phases minimizes each summand. Thus this is a finite real algebraic optimization. Write $g=\sqrt{L/U}-1$, with $U>0$ since a generic Bloch point has no zero eigenvalue. Then
$$
 (c-1)\frac{4D_t(a)}{1+4D_t(a)}<g
 \quad\Longrightarrow\quad (c,t)\text{ is attainable}.
$$
Indeed choose a nonzero target when $t>0$ close enough to the infimum to preserve the strict comparison. Replace $\theta-f_S$ in Section 5 by $\theta-f_S+v_S$, where $v_S$ denotes the real Fourier sum using $v$ and its conjugates. The uniform bound there uses $\sum |a_m-v_m|$ in place of $A$. After smoothing, correct the finitely many shell errors as in Section 3 to keep the exact target vector $(1-\rho)v$. This proves the assertion, including the possibility of discontinuity at the zero vector.

Consequently if $t$ is absent from the limiting set, every sufficiently near-minimal gapped design must have $g<c-1$ and
$$
 D_t(a)\ge \frac{g}{4(c-1-g)}.
$$
Otherwise one could approach the infimum along a sequence with count identically $t$. For example the distance to count one is $A-\max_{m\in S}|a_m|$, and for count $M$ the distance is the sum of absolute deviations of the magnitudes from their median, allowing the zero median as a limit. These are necessary bounds on the material indicator for excluding either extreme.
