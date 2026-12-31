# First draft of the bridge argument

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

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

Write $Z^\xi$ for the random kernel inside (3) before averaging, and $Z^\xi_d$ for the same expression with hopping deleted from both propagators. Couple two samples $\xi,\xi'$ conditionally independently given the base data. For the diagonal evolution the phases at an off-diagonal entry differ by independent Gaussian site phases in each replica, and hence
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

The squared defect $\|F\|^2-\|T_r(k)F\|^2$ is the conditional variance before averaging over all innovations, integrated over the initial environment and column index. Conditioning further on the complementary innovations can only lower this integrated variance. It follows that
$$
 \|Z^\xi-Z^{\xi'}\|^2\le 2\big(\|F\|^2-\|T_r(k)F\|^2\big).                \tag{8}
$$
Thus if a bounded sequence has vanishing defect for every sufficiently small fixed $r$, (6)–(8) imply that its off-diagonal part tends to zero. Take the limsup first at fixed $r$, divide by $\sqrt{2(1-e^{-2a^2})}$, then let $r$ decrease to zero. The error remaining from (7) is $O(r)$.
