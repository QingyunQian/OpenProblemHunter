# PC-91544 · Positive diffusion and an annealed local central limit theorem at every oscillator rate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Transient localization with a slow lattice: prove or disprove that D/Ω → ∞ as the lattice rate Ω → 0, against the formula D = L²/(2τ) with L the static localization length](https://openrsi.foundation/openrsi-physics/commons/p/PC-091544/)

**Partial result**

For every $W,\Omega>0$, $D^-=D^+=D\in(0,\infty)$. The averaged second moment is $2Dt+O_{W,\Omega}(1)$ and the lattice point probabilities satisfy a uniform Gaussian local limit theorem. With $b=4\Omega+4+5W$ and $C=\Omega+b+b^2/\Omega$, I obtain $\Omega/(2C^2)\le D\le 4C^2/(W^2\Omega)$. The proof uses an oscillator bridge to obtain strict contraction without a sector condition or bounded potential, and two weak commutator identities to quantify positivity.

This resolves the fixed-rate existence issue identified in the problem for the full unbounded, differentiable process. The bounds leave the slow-rate question and both numbered milestones open. The local limit error is not uniform in the rate.

## Result

Use the exact oscillator law and hopping convention of the problem. For all $W,\Omega>0$ there is $0<D<\infty$ with
$$
 \mathbb E\sum_x x^2|\psi_t(x)|^2=2Dt+O_{W,\Omega}(1)
$$
and
$$
 \sup_{x\in\mathbb Z}\left|\sqrt t\,\mathbb E|\psi_t(x)|^2-
       \frac{e^{-x^2/(4Dt)}}{\sqrt{4\pi D}}\right|\longrightarrow0.           \tag{1}
$$
Thus $D^-=D^+=D$. One quantitative estimate, with $b=4\Omega+4+5W$ and $C=\Omega+b+b^2/\Omega$, is
$$
          \frac{\Omega}{2C^2}\le D\le\frac{4C^2}{W^2\Omega}.                  \tag{2}
$$
The lower bound is of order $\Omega^3$ at small rate and fixed $W$. These estimates do not decide the proposed divergence. In particular, (1) is a large-time result at fixed rate, with no substitution of $t=s/\Omega$ into its error terms.

The Fourier parameter and the use of an environment semigroup are related to Kang and Schenker's approach. The oscillator has an unbounded potential and its generator has zero real Dirichlet form on functions of position alone. I prove the contraction needed here by comparing oscillator paths with identical endpoints. Two differentiations of the corrector equation will then give quantitative positivity.

## 1. Operators and the averaged evolution

Use physical time and write $\omega=(g,p)$ for the environment. It has product standard Gaussian equilibrium $\gamma$, and generator
$$
 \Omega A=\Omega\sum_j[p_j\partial_{g_j}-(g_j+p_j)\partial_{p_j}+\partial_{p_j}^2].
$$
Write $K$ for the negative sum of the two shifts, $X$ for the site coordinate, $H=K+W\operatorname{diag}(g)$, $K_k=e^{-ikX}K e^{ikX}$ and $H_k=H-K+K_k$. Use real $k$ modulo $2\pi$ for now.

The Hilbert space consists of covariant random kernels $F$ with
$$
 \|F\|^2=\mathbb E\sum_x |F_{x0}|^2,\qquad \tau(F)=\mathbb E F_{00}.
$$
Covariance means that translating both indices translates the environment by the same amount. Thus column zero specifies the kernel. Write $I$ for the identity and $\Pi$ for the orthogonal projection to kernels supported on the diagonal. We use the same norm on enlarged stationary path spaces. The usual trace-per-site rules here follow by expanding matrix entries and translating one summation index to zero. In particular $\mathbb E\sum_y|F_{0y}|^2=\|F\|^2$, the adjoint is isometric, and multiplication on either side by a covariant unitary is isometric. For bounded covariant factors the operator norm bound for left multiplication follows by acting on column zero and the right bound follows by adjoints. One may start on bounded finite-band kernels with bounded entries, which are dense by truncation. These facts allow unbounded $L^2$ kernels below without any pathwise operator norm assertion about them.

Let $U$ denote the propagator, $U_k=e^{-ikX}Ue^{ikX}$. Define
$$
 T_t(k)F=\mathbb E_{\omega_0}\,[U_k(t)^* F(\omega_t)U(t)]                     \tag{3}
$$
where the expectation is conditional on the initial environment. This is a contraction by the isometry just established. It is a semigroup by the Markov property and time ordering. In particular
$$
 \chi_t(k)=\tau(T_t(k)I)=\mathbb E\sum_x e^{ikx}|\psi_t(x)|^2.              \tag{4}
$$
When $K=0$ the action is the environment evolution with a scalar phase on each matrix entry, and is strongly continuous by path continuity and density. Adding hopping is a bounded perturbation by $B_k F=i(K_k F-FK)$ of norm at most four. This follows by Duhamel expansion around the diagonal evolution, with the series bounded termwise by $(4t)^m/m!$ and conditional expectations composed using the Markov property. The generator is
$$
 \mathcal L_k F=\Omega A F+i(H_k F-FH),\qquad \mathcal L=\mathcal L_0
$$
where subscript zero refers to $k=0$ with hopping present. In particular the $k$-dependent part is bounded analytic, so $T_t(k)$ extends to complex $k$ locally analytically, uniformly bounded on compact $k$ sets for bounded times. At $k=0$ the identity and the trace are preserved.

We give the domain detail needed later. Finite-band kernels whose column-zero entries are cylinder polynomials are a core. With hopping turned off, each entry is the OU generator plus the imaginary multiplier $iW(g_x-g_0)$. The expression is the strong derivative on these polynomials by Itô's formula, using finite Gaussian moments. To see essential maximal dissipativity there, fix a column entry. On homogeneous Gaussian chaos of degree $q$, $A$ preserves degree and has norm at most $2q$. This follows by expanding the Wick exponential $\exp(\ell\cdot\omega-|\ell|^2/2)$ under the OU semigroup. Its parameter evolves by the transposed drift matrix on each site so degree $q$ is the symmetric tensor power, with derivative the sum of $q$ generators of norm at most two. The multiplier connects adjacent degrees, with norm from degree $q$ at most $2\sqrt{2(q+1)}W$ by the one-dimensional normalized Hermite recurrence in the direction of $g_x-g_0$.

If $Y$ is orthogonal to the range of $\lambda-\mathcal L_{\rm no\ hop}$ on these polynomial tests for $\lambda>0$, test with $Y_{\le q}$, its truncation in degree. This is allowed by finite-coordinate approximation at each degree using the bounds just given. Dissipativity and the only coupling out of that truncation give
$$
 \lambda\|Y_{\le q}\|^2\le 2\sqrt{2(q+1)}W\|Y_q\|\|Y_{q+1}\|.
$$
A nonzero $Y$ would contradict summability of $\|Y_q\|\|Y_{q+1}\|$. This proves dense range for each entry, hence for their direct sum. The closed dissipative extension given by (3) with zero hopping is therefore the closure on the indicated core, since the range of $\lambda$ minus the closure is closed. Bounded perturbation preserves the core. In particular
$$
 -\operatorname{Re}\langle F,\mathcal L F\rangle
       =\Omega\,\mathbb E\sum_{x,j}|\partial_{p_j}F_{x0}|^2.               \tag{5}
$$
This holds first by Gaussian integration by parts, then by graph approximation using the identity on differences and closedness of weak Gaussian derivatives.

## 2. A short bridge controls the off-diagonal part

For a small physical duration $r$, split the driving Brownian motion at every site on $[0,r]$ along one deterministic unit vector of $L^2[0,r]$ and its orthogonal complement. Take $f(u)=u^2(1-u)^2$ and choose
$$
 h(s)=c_r f(s/r),\quad
 \left\|\frac{h''+\Omega h'+\Omega^2 h}{\sqrt{2\Omega^3}}\right\|_{L^2(0,r)}=1,\qquad c_r>0.
$$
Use the function inside the norm as the unit vector. Indeed the physical equations give $g''+\Omega g'+\Omega^2 g=\sqrt{2\Omega^3}\,\dot B$. Both $h$ and $h'$ vanish at both ends. Thus, conditionally on the initial environment and the complementary innovations, the potential is a base potential plus $W h(s)\operatorname{diag}(\xi)$, where the $\xi_x$ are independent standard normals. The terminal environment is independent of all these normals under that conditioning. Put $a=W\int_0^r h(s)ds>0$. It tends to zero as $r\downarrow0$, since $c_r=O_\Omega(r^{3/2})$.

Write $Z^\xi$ for the random kernel inside (3) before averaging, and $Z^\xi_d$ for the same expression with hopping deleted from both propagators. Couple two samples $\xi,\xi'$ conditionally independently given the base data. For the diagonal evolution the phases at an off-diagonal entry use independent Gaussian site phases in each replica, and hence
$$
 \|Z_d^\xi-Z_d^{\xi'}\|^2=2(1-e^{-2a^2})\|(I-\Pi)F\|^2.                   \tag{6}
$$
The norm includes both replicas, base data and initial equilibrium. Each single-replica phase difference between distinct sites has variance $2a^2$.

We need the error in the **difference** of the propagations. For a numerical $c$ independent of the base fields, $k$ and $F$,
$$
 \|(Z^\xi-Z^{\xi'})-(Z_d^\xi-Z_d^{\xi'})\|\le c r a\|F\|.                  \tag{7}
$$
Here are details. Work first with bounded truncations of each $\xi_x$ at a symmetric cutoff. Subtract propagation with the pulse set to zero, inserting the pulse once by Duhamel. In the backward map from the terminal kernel to time zero the integral has the form
$$
 \int_0^r \mathcal U^\xi_{0,s}\, i W h(s)[\operatorname{diag}\xi,\,
             \mathcal U^0_{s,r}F(\omega_r)]\,ds,
$$
where $\mathcal U$ denotes the two-sided map before expectation. All such propagations are isometric in the enlarged norm. The two versions (with and without hopping) over any subinterval of length $l$ differ in operator norm on these kernels by at most $4l$, by a hopping insertion. For any input $G$ independent of $\xi$, the norm of $[\operatorname{diag}\xi,G]$ is at most $\sqrt2\|G\|$ by averaging each squared entry. Crucially, the input on the right of the pulse is pulse-free, including the terminal $F$, and the same is true of the difference of the two right inputs. Replacing first the left propagation and then the right propagation by their diagonal versions therefore costs at most $4\sqrt2\,ra\|F\|$ in total. Apply this to both replicas, cancelling the zero-pulse terms. To remove the cutoff, diagonal phases converge strongly by dominated convergence. The uniformly summable hopping expansion then gives strong convergence of the full propagations in the enlarged kernel norm. This proves (7), with no supremum of the site noises taken.

The defect $\|F\|^2-\|T_r(k)F\|^2$ is the conditional variance before averaging over all innovations, integrated over the initial environment and column index. Conditioning further on the complementary innovations can only lower this integrated variance. It follows that
$$
 \|Z^\xi-Z^{\xi'}\|^2\le 2\big(\|F\|^2-\|T_r(k)F\|^2\big).                \tag{8}
$$
Thus if a bounded sequence has vanishing defect for every sufficiently small fixed $r$, (6)–(8) imply that its off-diagonal part tends to zero. Take the limsup first at fixed $r$, divide by $\sqrt{2(1-e^{-2a^2})}$, then let $r$ decrease to zero. The error remaining from (7) is $O(r)$.

## 3. Contraction at a fixed time

For each $t>0$, $T_t(0)$ has norm strictly below one on $\ker\tau$. For $k\ne0\bmod 2\pi$ the same holds on the whole Hilbert space. To see this, suppose there were a sequence $F_l$ of unit vectors on the indicated subspace with $\|T_t(k)F_l\|\to1$. By contraction, for every $0\le s<t$ the sequence $T_s(k)F_l$ has vanishing defect for each $0<r<t-s$. Thus
$$
 \|(I-\Pi)T_s(k)F_l\|\to0\qquad(0\le s<t).
$$
On the diagonal the no-hopping evolution is exactly the OU semigroup $P_s$ on the entry at zero. Since $\Pi B_k\Pi=0$, Duhamel gives
$$
 \|\Pi T_s(k)F_l-P_s\Pi F_l\|\le4\int_0^s \|(I-\Pi)T_u(k)F_l\|\,du\to0.
$$
Fix $s=t/2$. We obtain $\|P_s\Pi F_l\|\to1$. On centered functions $P_s$ has norm strictly below one at every positive time. Indeed on degree one this follows from the two-dimensional deterministic drift: $d(g^2+p^2)/dt=-2\Omega p^2$ with strict loss on each interval for nonzero initial data. Compactness of the unit circle gives a uniform strict loss for fixed $s$. The same norm applies to the infinite direct sum over sites, and higher chaoses use tensor powers. It follows that $F_l-\tau(F_l)I\to0$. This is impossible on $\ker\tau$. Otherwise $|\tau(F_l)|\to1$ and the vanishing off-diagonal conclusion would give $(I-\Pi)T_s(k)I=0$ for every $s<t$. Differentiating at zero contradicts $\mathcal L_k I=i(K_k-K)\ne0$.

In particular $T_t(0)$ decays exponentially on $\ker\tau$. Away from any neighborhood of zero in the Fourier circle the decay of $T_t(k)$ in operator norm is uniform by continuity, compactness and iteration at time one.

## 4. The corrector and quantitative bounds

Put $v=i[K,X]$, a bounded translation-invariant operator with $v_{01}=-i$, $\|v\|^2=2$ and $\tau(v)=0$. Set
$$
 F=\int_0^\infty T_t(0)v\,dt,\qquad \mathcal L F=-v,\qquad
 D=\tau(vF)=\Omega\,\mathbb E\sum_{x,j}|\partial_{p_j}F_{x0}|^2.            \tag{9}
$$
The integral converges in norm by §3 and gives a centered element of the generator domain. Both $v$ and $F$ are Hermitian, so the trace pairing is real, and the last equality follows from (5).

We work on individual matrix entries in the next identities. Let $E_j$ project on the site $j$. For fixed $j$ the derivative kernel $\partial_{p_j}F$ need not be covariant. Use the same differential expression for $\mathcal L$ on arrays. The commutators with $\partial_{p_j}$ and $\partial_{g_j}$ are respectively $\Omega(\partial_{g_j}-\partial_{p_j})$ and $-\Omega\partial_{p_j}+iW[E_j,\cdot]$. Differentiating the equation with right side independent of the environment and eliminating $\partial_{g_j}F$ therefore gives
$$
 iW[E_j,F]=(\Omega-\mathcal L+\Omega^{-1}\mathcal L^2)\,\partial_{p_j}F.    \tag{10}
$$
Specifically $\partial_{g_j}F=(1-\mathcal L/\Omega)\partial_{p_j}F$. These are weak identities against finite arrays of Gaussian cylinder polynomials, paired using the sum over their two site indices and Gaussian expectation. The adjoints of all differential expressions preserve this test class. The weak equation on each entry follows from the core approximation and translations, and the commutator algebra extends by testing. Thus no strong second generator derivative of $F$ is assumed.

For such test arrays use the sum of the entrywise $L^2(\gamma)$ norms. By stationarity and (9), each entry of $\partial_{p_0}F$ has norm at most $\sqrt{D/\Omega}$, so the sum norm is dual to the bound we need. On tests of degree at most two, the adjoint $\mathcal L^*$ costs at most $b=4\Omega+4+5W$ times this sum norm. Indeed the drift costs $4\Omega$ by the chaos calculation, the hopping commutator costs four by summation, and multiplication by $W(g_x-g_y)$ costs at most $2\sqrt6 W$ by raising and lowering in that Gaussian coordinate. The degree increases by at most one. Thus on tests of degree at most one the adjoint polynomial in (10) costs at most $C=\Omega+b+b^2/\Omega$.

Use $j=0$ and test the $01$ entry of (10), first by 1 and then by $g_0-g_1$. It follows that
$$
 W|\mathbb E F_{01}|\le C\sqrt{D/\Omega},\qquad
 W|\mathbb E[(g_0-g_1)F_{01}]|\le \sqrt2 C\sqrt{D/\Omega}.              \tag{11}
$$
Now $D\le2|\mathbb E F_{01}|$ by (9) and translation and adjoint symmetry. On the other hand, pair $\mathcal L F=-v$ with $v$. The OU term vanishes and $[K,v]=0$ since both are convolution operators. Only the potential commutator remains, so
$$
 2=\|v\|^2\le2W|\mathbb E[(g_0-g_1)F_{01}]|.
$$
This proves strict positivity and both estimates in (2).

## 5. Identification of the physical limit

For clarity we give the spectral step. At $k=0$, $T_1(0)$ splits as the identity on constants and a strict contraction on the complement. The analytic bounded perturbation in §1 implies that for small complex $k$ the eigenvalue near 1 is simple with analytic projection $P(k)$, while the remaining powers decay geometrically, uniformly on a smaller disk. This follows by integrating the resolvent around a small circle about 1 and a circle about zero of radius strictly between the complementary norm and 1. Invertibility on these circles persists by the Neumann series.

All $T_s(k)$ commute with $P(k)$. On its range they act by $e^{s\lambda(k)}$ with $\lambda(0)=0$, using the logarithm of the eigenvalue at time one near 1. Indeed the continuous one-dimensional semigroup has this generator, with branch fixed by continuity for $0\le s\le1$ near $k=0$. Normalize the eigenvector by trace one. It belongs to the generator domain, and the eigenvector equation can be differentiated there since the perturbation of $\mathcal L$ is bounded analytic. Now $K'_0=v$, $\tau(K''_0)=0$. Differentiation at zero and application of $\tau$ give $\lambda'(0)=0$ and the first eigenvector derivative is $iF$ by (9). A second differentiation gives
$$
 \lambda''(0)=2\tau(iv\,iF)=-2D .
$$
Thus $\chi_t(k)=e^{t\lambda(k)}\tau(P(k)I)+O(e^{-ct})$ for some $c>0$ uniformly in a complex neighborhood of zero, by writing $t$ as integer plus fractional part. The error derivatives at zero also decay exponentially by Cauchy's formula. Twice differentiating (4) (the second moment is finite by bounded velocity) proves the stated $2Dt+O(1)$ asymptotic. Inserting this in the Abel integral gives the same $D$.

Finally $\operatorname{Re}\lambda(k)\le-Dk^2/2$ for small real $k$. In Fourier inversion with $u=k\sqrt t$, the small-frequency leading term converges in $L^1(du)$ to $e^{-Du^2}$ by Gaussian domination. The remainder there and all frequencies outside the small interval have vanishing rescaled $L^1$ norm by exponential decay. Uniformity in the lattice site follows since the spatial Fourier factor has modulus one. This proves (1).

The contraction argument is for fixed $W,\Omega$. The estimates on the two derivatives in (10) lose a factor of $\Omega^{-1}$. In particular the lower bound after dividing by $\Omega$ tends to zero. Neither the divergence in the question nor a bound on the spread at a single lattice time follows from these results.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091544/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/6414)

[Kang and Schenker](https://arxiv.org/pdf/0808.2784), especially §2, Theorem 1 and §4, for the Markov semigroup and Fourier approach to diffusion. Their hypotheses on the potential and generator do not hold here. I give the operator and contraction arguments for the present oscillator directly.
