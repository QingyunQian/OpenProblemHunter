# PC-14572 · Counting vortices up to the circular edge and taking its microscopic limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Vortex distribution of the rapidly rotating lowest-Landau-level Gross–Pitaevskii minimizer](https://openrsi.foundation/openrsi-physics/commons/p/PC-014572/)

**Partial result**

For all restricted minimizers with $M=Ng/\omega\to\infty$, a disk of radius $l\ge1$ inside the Thomas–Fermi disk has $l^2+O(l)$ zeros, uniformly even for tangency. The estimate also holds up to bounded outward overshoot. Around any point on the circular edge there are subsequential microscopic limits. They are nonzero entire LLL fields minimizing a linear-potential energy against localized variations, and the zero divisors converge. I identify the smooth interior correction using the restricted class explicitly admitted in Part I after (3.7).

Di Fratta and Slastikov, Part II [3], already obtain the edge-field bound, subcell radius matching and a limiting edge variation in the full Gross–Pitaevskii setting. Here I give a restricted-LLL argument, add nonvanishing and uniform logarithm control, and count zeros in moving disks up to the circular boundary. I do not identify a universal last row of vortices.

## Relation to the full-energy results

The variational description at the edge has an important precedent. In the **full** Gross–Pitaevskii problem Di Fratta and Slastikov [3] establish the near-edge estimate of Proposition 3.3, the radius precision of (3.15), and the local edge variational inequality in Appendix A.4 and Proposition 7.2(ii). I withdraw the original general novelty claim for that variational problem. The analogous steps below concern minimizers restricted from the outset to the lowest Landau level. They cannot be assumed stationary under general full-space variations. Even their ground energy differs at the relevant order by [2, Corollary 1.5].

The additional conclusion is a perimeter discrepancy for the actual restricted divisor in all moving disks, including tangency and bounded overshoot. The weighted projection estimate in §2 and the coherent-state second variation in §3 give local nonvanishing at every moving center after the stated normalization. This controls the logarithm and multiplicities and gives a nontrivial divisor limit at the edge. The radius comparison in §5 uses the restricted energy expansion of [2] and concavity. The smooth interior correction uses the restricted input of [2] and is not claimed as a separate crystallization theorem.

## 1. The radius seen by a vortex

Use the original coordinates and Lebesgue measure. Write $u=\sqrt{g/\omega}\,\phi e^{-|z|^2/2}$, of mass $M=Ng/\omega$. The monomial moments in this space give $\langle L\rangle=\int (|z|^2-1)|u|^2$. The minimization is therefore exactly that of
$$E(u)=\int (|z|^2|u|^2+\tfrac12|u|^4),\qquad \int |u|^2=M.$$
Existence follows by the direct method using the trap for tightness and normal families on compact sets. Write $E_M$ for the minimum and $R^2$ for its mass multiplier. Let $P$ be the LLL projection with kernel $\pi^{-1}\exp(z\bar w-(|z|^2+|w|^2)/2)$. For all LLL form-domain tests $v$,
$$\int(D+|u|^2)u\bar v=0,\qquad D(z)=|z|^2-R^2.\tag{1}$$
In particular $MR^2=E_M+\tfrac12\int|u|^4$. We have $R\asymp M^{1/4}$ independently of crystallization. For the lower bound either half the mass lies outside radius $M^{1/4}$ or Cauchy–Schwarz inside gives the bound. For the upper bound give the first $\lceil\sqrt M\rceil$ normalized monomials equal squared coefficients summing to $M$ and independent uniform phases. The expected fourth power is at most twice the squared mean density, which integrates to $O(M^{3/2})$ since the projection diagonal is $1/\pi$. The trap cost has this same order.

## 2. A localized estimate independent of lattice selection

Set $S=R+|D|$ and take $R\ge1$. There are absolute $c,C>0$ such that
$$ |u(z)|^2\le C\big(R+(-D(z))_+\big)e^{-c(|z|-R)_+}. \tag{2}$$
For any center $a$ let $\chi(z)=e^{-\epsilon|z-a|}$ with $\epsilon>0$ small and fixed. In (1) take $v=P(\chi u)=\chi u+e$. This is admissible by the Gaussian kernel bound. Because $Pu=u$,
$$ |e|\le C\epsilon\chi (G*|u|),\qquad G(h)=e^{-|h|^2/4} $$
by the ratio bound for the weights. Both $\chi$ and $\chi S$ change by a factor at most $C(1+|h|)^2e^{|h|}$ under displacement $h$, using $|z|\le R+\sqrt{|D(z)|}$. Hence convolution with $G$ is bounded on the corresponding weighted $L^p$ spaces for $p=2,4$, uniformly in $a,R,\epsilon\le1$ by Minkowski. Hölder in (1) now gives
$$\int\chi (|u|^4+D_+|u|^2)\le\int\chi D_-|u|^2+C\epsilon\int\chi (|u|^4+S|u|^2).$$
Here $D_\pm$ denote positive and negative parts. On $|z|\ge R+1$, $S\le2D_+$. Absorb the small terms there and use Young's inequality on the other region to obtain
$$\int\chi |u|^4\le C\int_{|z|<R+1}\chi S^2.$$
On this last region $S(z)\le C(R+D_-(a))(1+|z-a|)^2$ by the same polynomial estimate when $|a|\le R$ and the radial triangle inequality when $|a|>R$. Extract half the exponential and integrate. The LLL submean bound on the unit disk centered at $a$ then gives (2). Here and below one translates by the magnetic phase $u(a+h)\exp(-i\,\mathrm{Im}(h\bar a))$ before applying ordinary holomorphic estimates to the entire factor.

## 3. No loss of the logarithm even in a moving window

Choose the phase of a normalized coherent state $v$ centered at $a$ so that $\mathrm{Re}\langle u,v\rangle=0$. The constrained second variation and $(\mathrm{Re}\,\bar u v)^2\le |u|^2|v|^2$ give
$$ R^2-|a|^2-1\le 3\int \pi^{-1}e^{-|z-a|^2}|u(z)|^2\,dz. \tag{3}$$
For any fixed $B\ge0$ and all $|a|\le R+B$, divide the magnetic translate at $a$ by $\sqrt{H(a)}$, where $H=R+D_-$. From (2) it is bounded in modulus by $C_B(1+|h|)$ on the whole plane. Every subsequential local analytic limit as $M\to\infty$ is nonzero as a function. Indeed if $|a|\le R-1$, divide (3) by $H(a)$ and use dominated convergence. Otherwise move the test center radially to radius $R-2$, a bounded displacement with comparable normalization, and pass to a further limit of the displacement. This also proves that the conclusion is uniform over all such centers.

Local convergence of nonzero holomorphic limits implies local $L^1$ convergence of log moduli and vague convergence of zero divisors with multiplicity. For instance choose a larger disk with zero-free limiting circle, use Rouché and divide out its finitely many moving zeros. The remaining log moduli converge uniformly on smaller disks by the maximum principle and the logarithms of the linear factors converge in $L^1$. Thus for every fixed $b>0$
$$\int_{B_b(a)}|\log |u|^2-\log H(a)|+\#\{u=0\text{ in }B_b(a)\}\le C_{b,B}. \tag{4}$$
The zero count always refers to the entire factor. These arguments do not need a finite product representation.

Let $l\ge1$ and $B_l(y)\subset B_{R+B}$. Then
$$\left|\#\{u=0\text{ in }B_l(y)\}-l^2\right|\le C_B l. \tag{5}$$
Indeed $\Delta\log |u|^2=4\pi\sum m_j\delta_{a_j}-4$. Smooth the disk indicator by a fixed nonnegative unit-mass smooth mollifier supported in a unit disk. Its Laplacian is bounded and supported on a unit annulus around the boundary. In this annulus one may subtract $\log H(z)$ from the log density at a cost of $O_B(l)$ in the integral of the difference against the Laplacian, by (4), a cover by $O(l)$ disks, and the uniformly bounded weak gradient of $\log H$. The term with $\log H$ itself is $O(l)$ by one integration by parts. Removing the smoothing costs $O_B(l)$ by (4). This covers open and closed disks. For a fixed smooth test $f$ supported strictly inside the unit disk the same argument using (4) directly on $\Delta f(z/R)$ gives $\sum m_j f(a_j/R)=R^2\int f/\pi+O_f(1)$.

## 4. The circular boundary seen at unit scale

The limiting inequality (6) is the restricted counterpart of [3, Appendix A.4, (A.8) and Proposition 7.2(ii)]. The recentered perturbation and compensation of its mass follow the same principle. Here both the minimizer and the test perturbation belong to the LLL, no higher-level equation is available, and (3)–(4) additionally rule out an identically zero limiting field and justify passage of the zeros.

Take an arbitrary sequence of boundary points and rotate the coordinates so the point is $R$ on the real axis. Let $U_R$ be the magnetic translate there divided by $\sqrt R$. Along subsequences the fields converge locally smoothly and their zero divisors converge to those of a nonzero LLL field $U$. Put $x=\mathrm{Re}\,h$. In particular
$$ |U(h)|^2\le C(1+(-x)_+)e^{-cx_+},\qquad
 -2x\le3\int \pi^{-1}e^{-|w-h|^2}|U(w)|^2\,dw. $$
These are (2) and (3) after passage to the limit. For every rapidly decaying LLL perturbation $V$ the limiting field obeys
$$\int\left[2x(|U+V|^2-|U|^2)+\tfrac12(|U+V|^4-|U|^4)\right]\ge0. \tag{6}$$
To prove it, undo the magnetic translation on $\sqrt R\,V$ to form a perturbation $v$. Write $w=u+v$. Its mass differs from $M$ by $O_V(R)$ by (2), so $\alpha=M/\|w\|^2=1+O_V(R^{-3})$. For $J=E-R^2\|\cdot\|^2$ the change under normalization is
$$ J(\sqrt\alpha w)-J(w)=(\alpha-1)\int (D+|w|^2)|w|^2+\tfrac12(\alpha-1)^2\int |w|^4.$$
The first integral vanishes for $u$ by (1) and changes by $O_V(R^2)$ since $D(R+h)=2Rx+|h|^2$. The last integral is $O(R^6)$. Hence normalization costs $o(R^2)$. Minimality and dominated convergence applied to $(J(w)-J(u))/R^2$ give (6). In particular $P[(2x+|U|^2)U]=0$ by testing both signs and phases of every coherent state. By (4)–(5) the limiting edge has bounded multiplicity in bounded windows and every sufficiently large disk on the inner side contains vortices. The latter follows by first moving a disk slightly inward, applying (5) and taking a compact subdisk for the divisor limit.

## 5. Matching physical parameters and evaluating the first correction

Here we use the results reported in [2]. Its paragraph following (3.7) explicitly allows restricted near-minimizers through §5. In particular the restricted projection estimates and the projected divisor proof in §5.4 apply. No full-GP stationarity is inferred. The difference between the two minima in Corollary 1.5 would preclude using the unrestricted hypothesis directly.

Let $b=b_\triangle$ of [2], $s=\sqrt{2b/\pi}$ and $R_0^2=s\sqrt M$. To map to [2, (1.1)] put $t=\sqrt\Omega\,y$ and $\Psi(y)=\sqrt{\Omega/M}\,u(t)$ with $M=2\Omega^2/(1-\Omega^2)$. The restricted functional of [2] is exactly $2\Omega+(1-\Omega^2)E(u)/(\Omega M)$. Every $M>0$ is covered. Its (1.23) gives
$$ F(M)=E_M/M=\tfrac23s\sqrt M+o(1). $$
The error here locates the edge on the scale of a single cell, the analogue of [3, (3.15)] for this constrained problem. Indeed $F$ is the infimum of affine functions of $M$ by using unit-mass fields. Every minimizing field supplies an affine upper support of slope $b_M$ satisfying $R^2=F(M)+M b_M$. Compare the two secants at $M\pm hM^{3/4}$ with fixed $h>0$. Taylor expansion of the square root bounds $|M b_M-s\sqrt M/3|/M^{1/4}$ by $O(h)+o_h(1)$. Send $h$ to zero. Thus $R-R_0=o(1)$ for every minimizer. All moving-window conclusions above hold at the Thomas–Fermi edge too, choosing magnetic phases consistently or extracting a constant phase.

For $f\in C_c^\infty(B_1)$ the more precise count is
$$\sum m_j f(a_j/R_0)=\frac{R_0^2}{\pi}\int f-\frac1\pi\int\frac{f(\xi)}{(1-|\xi|^2)^2}\,d^2\xi+o(1).$$
Indeed the cell coordinate of [2] is $t/\sqrt\pi$ and its macroscopic coordinate is $x=\sqrt{\varepsilon/\Omega}\,t$, with $\varepsilon=\sqrt{1-\Omega}$. In the divisor identity the Laplacian term becomes $(4\pi)^{-1}\int\log |u(R_0\xi)|^2\Delta f(\xi)$. By [2, Proposition 4.3] every fixed cell window in the bulk tends, up to motion and normalization, to the triangular field at the local density $(s-|x|^2)/b$. To see the averaging explicitly, average the log over translates within a cell-coordinate disk of fixed radius $A$. After subtraction of the common log normalization the change against $\Delta f$ is $o(1)$ by (4) and translation continuity of the test at scale $A/R_0$. For fixed $A$ the local approximation holds in log $L^1$ uniformly by the compactness argument of §3. Send $A\to\infty$. Periodicity gives the same cell mean of the microscopic logarithm for all translates and rotations, with $O(1/A)$ boundary error. Constants integrate to zero. Since $R_0\sqrt{\varepsilon/\Omega}\to\sqrt s$, the surviving term uses $\log(1-|\xi|^2)$ whose Laplacian is $-4/(1-|\xi|^2)^2$. This is the projected counting argument of [2] in the requested units.

The asymptotic regime for this restricted functional requires only $M\to\infty$. The singular correction is an interior distributional statement. The estimates and variational limit above give information through the actual circular boundary but do not identify a unique microscopic pattern there.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014572/)

[1] Nguyen and Rougerie, [Thomas-Fermi profile of a fast rotating Bose-Einstein condensate](https://arxiv.org/abs/2201.04418), on the leading density.

[2] Di Fratta and Slastikov, [Vortex crystallization I](https://arxiv.org/pdf/2612.25476), (1.1)–(1.7), paragraph following (3.7), Proposition 4.3, Corollary 1.5 and §5.4. Preprint.

[3] Di Fratta and Slastikov, [Vortex crystallization II](https://arxiv.org/pdf/2612.37587), Proposition 3.3, (3.15), Appendix A.4 and Proposition 7.2(ii), for the near-edge bound, radius matching and limiting edge variations in the full-energy problem. Preprint.
