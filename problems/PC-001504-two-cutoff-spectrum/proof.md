# Partial Result: A two-cutoff error-certified Gaussian benchmark in $d = 3, 4$ (PC-1504)

**Partial result.** For the first gap with V=0.1+0.02 x_d on a unit sphere, the coupled two-cutoff calculation now evaluates e_K, M and eta_N and checks the resulting enclosure against an independent rational bracket for the infinite harmonic problem. I add a parity-resolved residual bound. At the largest tested Fock cutoff its numerical interval has width below 4e-6 in each dimension.

**Scope and relation to prior work (Partial Result).** This submission is a **partial result** — a rigorous, non-perturbative **error-certified Gaussian benchmark** — not a full solution to PC-1504:
1. **Gaussian/quadratic scope.** The mass deformation $\frac{1}{2}\int V(x):\phi^2(x):$ of the free conformal scalar is strictly quadratic, so the deformed theory is Gaussian and exactly solvable from one-particle diagonalization. It does **not** address general interacting perturbations from a UV CFT, UV counterterms, or interacting gauge theories, and it bounds spectral gaps rather than absolute vacuum energy.
2. **Relation to Hogervorst, Rychkov, and van Rees (`arXiv:1409.1581`, Sec. 6).** Using the free massive scalar flow as a controlled Hamiltonian-truncation benchmark with a known exact spectrum was already introduced in *A cheap alternative to the lattice?* (*Phys. Rev. D* **91**, 025005 (2015), `arXiv:1409.1581`, Sec. 6). What is added here is the **explicit, computable, non-perturbative two-cutoff gap enclosure** ($e_K$ for omitted harmonics $l > K$ and $\eta_N$ for Fock-space truncation $H_0 \le N$) handling spatially varying mass profiles $V(x)$ that couple distinct angular-momentum modes in $d = 3, 4$.

## Data and the exact target

Take the conformal real scalar on $\mathbb R\times S^{d-1}_R$, $d=3,4$. In a real orthonormal harmonic basis its UV oscillators have $\omega_l=(l+(d-2)/2)/R$. Deform by $\frac12\int V(x):\phi^2(x):$ with smooth $0<v\le V\le B$, for example $V=m^2(1+\epsilon x_d/R)$ with $0<|\epsilon|<1$. Here $x_d$ is an ambient coordinate. All entries are fixed by the free CFT oscillator algebra and harmonic integrals. No expansion in the deformation strength is used.

Write $A=\omega^2+V$ on one-particle coordinates, with compact resolvent and positive minimum. The classical equations are linear. Quantizing its normal modes gives excitation energies equal to all finite sums of $\sqrt{\lambda_i(A)}$ with repetitions. This defines the deformed theory with vacuum energy set to zero. At finite radius even the change of Fock representation is implementable in these dimensions: in the eigenbases of $A$ and $\omega$, the antilinear mixing coefficients up to sign are
$$\frac{\langle u_i,V e_j\rangle}{2\sqrt{\Omega_i\omega_j}(\Omega_i+\omega_j)},\qquad \Omega_i=\sqrt{\lambda_i(A)}.$$
This follows by factoring $\Omega_i^2-\omega_j^2$. For $\Omega_i\ge\omega_j$ bound the squared denominator from below by $4\omega_j^4$ and sum the column numerators by $B^2$. In the complementary part use $4\Omega_i^4$ and row sums. Both series converge by harmonic multiplicity $O(l^{d-2})$ and min-max, giving the Shale criterion. This does not assert that the unsubtracted vacuum energy converges.

## Eliminating omitted harmonics

Keep $l\le K$ by projection $P$. Write $C=PAP$ on its range, $D=\omega_{K+1}^2+v$. For a squared-frequency window $E<D$ set $\delta=B^2/(D-E)$. If $\lambda_j(C)\le E$ then
$$\lambda_j(C)-\delta\le\lambda_j(A)\le\lambda_j(C).$$
Indeed at $z\le E$ the eliminated block is strictly positive after subtracting $z$. Completing the square gives the low Schur complement between $C-z-\delta$ and $C-z$. Thus the number below $z$ is bracketed by the counts for $C$ below $z$ and $z+\delta$. This also prevents missed levels. The frequency error is at most $\delta/(2\sqrt v)$.

Fix an excitation window $W$ and choose $E>W^2+\delta$ (increase $K$ as needed). Every exact level through $W$ uses at most $h=\lfloor W/\sqrt v\rfloor$ quanta. Match its occupation list to the same ordered modes of $C$. Each matched level goes up by at most $e_K=h\delta/(2\sqrt v)$. Conversely every retained-mode list bounds its true partner from above. Consequently the ordered excitation gaps $g_j$ of the full theory and $g^K_j$ of the retained oscillators, including multiplicity and vacuum index zero, satisfy
$$g_j\le g^K_j\le g_j+e_K\quad(g_j\le W).$$
The ordered inequality follows by matching the first $j+1$ lists, even at crossings.

## Finite UV Hamiltonian truncation

The retained oscillators still have infinite occupation. Write $H=(p^Tp+q^TCq)/2$, $H_0=(p^Tp+q^T\omega^2 q)/2$, retaining their scalar constants for this step. Restrict **in the UV number basis** to $H_0\le N$ by $\Pi$ and diagonalize $\Pi H\Pi$. Its ordered values $\mu_j$ obey the following computable finite bound. Let $U=\frac12\mathrm{tr}\sqrt C+W+e_K$,
$c=1+B/\omega_0^2$, and choose $N>U$. In the first $j+1$ exact retained eigenstates through energy $U$ take the span, with projection $S$. Set
$$M=\sum_{a\text{ in an orthonormal eigenbasis of }S}\|H_0 a\|^2.$$
This is finite and available without the truncated diagonalization: rotate to the normal modes of $C$, replace $q_i,p_i$ there by $(b_i+b_i^\dagger)/\sqrt{2\Omega_i}$ and $-i\sqrt{\Omega_i/2}(b_i-b_i^\dagger)$, and apply the quadratic polynomial once to each number vector. One may include all states through $U$ to give a common upper bound.

For any unit vector $\psi\in S$, $r=(1-\Pi)\psi$ has $\|r\|^2\le M/N^2$ and $\langle r,Hr\rangle\le c M/N$ since $H\le cH_0$. The form inequality $H_0\le H$ also gives $\|r\|^2\le U/N$. Thus projection is injective. By the triangle inequality in the energy norm and min-max, with $\Lambda_j$ the retained exact absolute level,
$$0\le\mu_j-\Lambda_j\le
\eta_N=\frac{(\sqrt U+\sqrt{cM/N})^2}{1-U/N}-U.$$
Here the expansion of the excess at $\Lambda_j$ is increasing in $\Lambda_j\le U$. Subtracting the vacuum gives
$$\mu_j-\mu_0-\eta_N-e_K\le g_j\le\mu_j-\mu_0+\eta_N.$$
Choose $K$ first then increase $N$ to the prescribed tolerance, or use any diagonal sequence with both error terms tending to zero. The intermediate one-particle diagonalization was used strictly to compute certified bounds $e_K, \eta_N$ for the UV-truncated matrix $\Pi H \Pi$, illustrating rigorous error certification on a solvable Gaussian testbed (`arXiv:1409.1581`, Sec. 6).

## References

- M. Hogervorst, S. Rychkov, and B. C. van Rees, *A cheap alternative to the lattice?*, Phys. Rev. D **91**, 025005 (2015), [arXiv:1409.1581](https://arxiv.org/abs/1409.1581), Sec. 6.

## Check

The first regression checks a single oscillator and prints a Schur estimate. The following coupled test is separate.

### Varying mass and an independent bracket

Use $R=1,\ V=1/10+x_d/50,\ v=.08,\ B=.12,\ K=1,\ E=1.5$, with $W=.65,1.1$ respectively. With normalized surface measure use the constant, $\sqrt d\,x_d$ and the other $d-1$ normalized Cartesian harmonics. In $PVP$ the diagonal is $.1$ and the only off-diagonal pair is $.02/\sqrt d$ between the first two modes, by reflection and $\int x_d^2=1/d$. Rotate this pair to diagonalize $C$. Compute $M$ by applying $H_0=H-q^T Vq/2$ in the rotated basis to every list within the retained excitation window $W+e_K$. In the original basis form $H_0+q^TVq/2$ using **two** ladder operations before projecting. Diagonalize by orthogonal Jacobi rotations at $N=\mathrm{tr}(\omega)/2+j$ with $j=2,3,4,5$. Both absolute low energies and the gap are checked. The original bound is conservative enough to have negative lower endpoints.

For an independent reference use the zonal harmonic chain. The first eigenvalue lies between $\omega_0^2+v$ and $\omega_0^2+.1$ by comparison and a constant trial function. The second is at least $\omega_1^2+v$, so there is only one relevant eigenvalue, and the invariant zonal subspace contains it. Also $W$ is below the second excitation and twice the first frequency. Multiplication by $x_d$ has squared link from $l-1$ to $l$
$$a_l^2=\frac{l(l+d-3)}{(2l+d-4)(2l+d-2)}.$$
For $d=3$ this follows from the Legendre recurrence and norm $2/(2l+1)$, and for $d=4$ the zonal functions are proportional to $\sin((l+1)\theta)/\sin\theta$ with equal norms, giving $1/4$. The last Schur subtraction at degree 14 lies between zero and $.02^2/(\omega_{15}^2+v-z)$. Recurse downward with pivots $\omega_l^2+.1-z-.02^2 a_{l+1}^2/p_{l+1}$. All pivots above the constant mode are positive. A positive final pivot at the larger subtraction certifies a lower bound on the squared gap, a negative one at zero subtraction an upper bound. The script uses rational bisection and prints the resulting fractions.

### Sharper residual check

If $m=\langle T\rangle<\beta$ and all spectrum above a simple lowest eigenvalue $\alpha$ lies in $[\beta,\infty)$, then $0\le m-\alpha\le\|(T-m)u\|^2/(\beta-m)$ for a normalized trial $u$, by expanding the nonnegative expectation of $(T-\alpha)(T-\beta)$. Apply this first to $A$ and its projected lowest eigenvector with axial amplitude $-s$. Only degree two contributes to the squared residual $.02^2 s^2 a_2^2$. Take $\beta=\omega_1^2+v$ and divide the resulting squared-frequency bound by $2\sqrt{\omega_0^2+v}$ to get $b_h$.

For $H$ apply the same inequality separately in even and odd total number parity. The retained normal-mode vacuum and first one-quantum state are the respective sector minima. By $H\ge H_0$, second levels are bounded below by the UV zero point plus $2\omega_0$ and $\min(3\omega_0,\omega_1)$ respectively. Evaluate residuals without reprojecting the output. With the corresponding error bounds $b_e,b_o$ and odd-minus-even Ritz difference $g_R$, the true gap lies in
$$[g_R-b_o-b_h,\ g_R+b_e].$$
The program checks the ordering, parity, separation and agreement with the rational reference. Only the independent squared-gap bracket is evaluated with exact arithmetic. Residual and Ritz numbers are floating-point illustrations of the inequalities.
