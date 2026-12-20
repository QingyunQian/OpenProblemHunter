# PC-5739 · A convergent external-field formula with a continuum spin test

**Result.** For a class of spatially localized time pulses in three space dimensions we give a convergent integral representation of the spin-resolved spectra and total mean number, with an explicit error in Hilbert–Schmidt norm. It controls the momentum integral, not just each incident wave. The construction admits arbitrary finite field amplitude and a time expansion at fixed coupling. For a rotating pulse localized independently in all three coordinates we prove a strict spin imbalance in the continuum and test the method against direct Dirac evolution and a one-coordinate area law.

## 1. Class of backgrounds and observables

Use $\hbar=c=1$, $m>0$, plane waves normalized to $\delta^3(p-q)$ and Lebesgue momentum measure. The Hamiltonian is $H_0+V$, with $H_0(p)=\boldsymbol\alpha\cdot p+\beta m$ and $V=e(A_0-\boldsymbol\alpha\cdot{\bf A})$ a Hermitian multiplication operator for real prescribed potentials. Include the signed charge in $V$. Write
$V(t,x)=\int W(t,k)e^{ik\cdot x}d^3k$
so the momentum kernel is $W(t,p-q)$. Assume a pulse of finite duration, zero outside, with two weak time derivatives of the zero extension and

$$
\|\partial_t^j W(t,k)\|_{\rm op}\le f_j(t)w(k),\qquad
w\ge0,\quad \|w\|_1=1,\quad \|w\|_2<\infty,\quad
x_j=\int f_j(t)\,dt<\infty,\quad 0\le j\le2 .
$$

Use a common nonnegative envelope, and write $x=x_0,y=x_1,z=x_2$. For the explicit bounded-domain recipe below take compact momentum-transfer support, piecewise smooth known kernels and piecewise analytic time dependence with known bounds. The general integral estimate does not need compact transfer support. These are sufficient hypotheses. We allow external conserved sources: set $F=dA$ and $j^\nu=\partial_\mu F^{\mu\nu}$, so the homogeneous Maxwell equations and charge conservation hold identically. We do not require a nonzero free Maxwell field to vanish before and after a finite time everywhere. Gauge representatives are chosen free in the asymptotic regions.

Let $u_s(p),v_s(p)$ be orthonormal canonical-spin columns in the positive and negative subspaces of $H_0(p)$ with energy magnitudes $E_p=\sqrt{m^2+|p|^2}$. Evolve the free negative sea through the pulse with the external-field Dirac propagator $U$. Strip free endpoint phases if desired. With $B=u^\dagger U v$ in kernel notation, the electron spectrum and total mean are

$$
n_s(p)=\sum_r\int |B_{sr}(p,q)|^2\,d^3q,\qquad
\mathcal N=\sum_s\int n_s(p)d^3p=\|B\|_{\rm HS}^2.
$$

Indeed the outgoing one-body density is $UP_-U^\dagger$, restricted to positive energy. For the positron spectrum use the complementary holes $P_-UP_+U^\dagger P_-$, i.e. repeat with outgoing negative and incoming positive columns, and relabel by charge conjugation (the physical hole momentum is the negative of the single-particle label). Its trace equals $\mathcal N$: the diagonal block $P_-UP_-$ is Fredholm since the off-diagonal blocks are Hilbert–Schmidt as shown below, and has index zero by norm continuity in the amplitude from zero. The traces of its two unitarity defects then agree by singular-value pairing. These are inclusive spectra. A squared transition kernel by itself need not be an exclusive one-pair distribution. The approximation is external-field QED without dynamical photon loops or backreaction.

## 2. Integral formula and integrated error

Order the times $t_1<\cdots<t_l$. Set $p_0=q,p_l=p$ and $W_i=W(t_i,p_i-p_{i-1})$. Define for $l\ge1$

$$
B^{[l]}_{sr}(p,q)=(-i)^l\int_{t_1<\cdots<t_l}
e^{iE_p t_l+iE_q t_1}
u_s(p)^\dagger W_l e^{-iH_0(p_{l-1})(t_l-t_{l-1})}
W_{l-1}\cdots e^{-iH_0(p_1)(t_2-t_1)} W_1 v_r(q)
\,d^lt\,\prod_{i=1}^{l-1}d^3p_i .
$$

At $l=1$ there is just one $W$. The internal exponentials equal $\cos(E t)I-iH_0\sin(E t)/E$. The interaction-picture Volterra series converges in operator norm since $\|V(t)\|\le f_0(t)$. The free term has zero off-diagonal block. We sum **all** orders, with error controlled even for $x>1$. The first useful kernel estimate, in two-by-two operator norm, is

$$
\|B^{[l]}(p,q)\|\le w^{*l}(p-q)\frac{x^l}{l!}.
\tag{1}
$$

It bounds pointwise row $L^2(dq)$ errors by Young's inequality. On its own this does not control the total yield in infinite space.

For that purpose translate **all times together**. The derivative $\sum_i\partial_{t_i}$ is tangent to every coincidence face of the simplex. The internal free propagators do not change, and the exterior phase differentiates by $i(E_p+E_q)$. Integrate by parts twice along this common time, with relative times fixed. There are no contact terms or endpoint terms for the zero-extended pulses. The sum of absolute majorants for differentiated kernels is symmetric in the times, so integration over the ordered region costs $1/l!$ of the full integral. Thus

$$
\|B^{[l]}(p,q)\|
\le\frac{w^{*l}(p-q)}{(E_p+E_q)^2}
\left(z\frac{x^{l-1}}{(l-1)!}+y^2\frac{x^{l-2}}{(l-2)!}\right)
\tag{2}
$$

with the second term absent for $l=1$. The weak version follows by the same one-dimensional integration by parts or smooth approximation. Interchanging the signs of both external energies gives the hole estimate.

Let $F_k(x)=\sum_{j\ge\max(k,0)} x^j/j!$ and $B_N=\sum_{l=1}^N B^{[l]}$. Using $\|w^{*l}\|_2\le\|w\|_2$, the two spin rows, and $\int d^3p/E_p^4=\pi^2/m$ gives

$$
\|B-B_N\|_{\rm HS}\le R_N=
\pi\sqrt{2/m}\|w\|_2 [z F_N(x)+y^2 F_{N-1}(x)] .
$$

In particular $R_0$ bounds the total amplitude norm. A uniform bound on mean-number error and on summed $L^1$ error in spin spectra is $(2R_0+R_N)R_N$ by Cauchy–Schwarz. The tails fall factorially. For $k>x$ one may use $F_k(x)\le x^k/[k!(1-x/(k+1))]$. The absolute bound may be conservative for exponentially small yields. Relative accuracy needs a lower bound or further refinement.

## 3. Fixed-coupling evaluation without a weak-field ansatz

For compact transfers $|k|\le K$, keep outgoing $|p|\le P$. From (2) the discarded Hilbert–Schmidt norm is bounded by replacing $\pi/\sqrt m$ in $R_0$ by $\sqrt{4\pi/P}$. Through order $N$ all internal and incident momenta are within the ball of radius $P+NK$. Hence one may instead **solve the projected Hamiltonian at full coupling** on this larger ball. Its first $N$ terms coincide on the output ball. The tail estimates apply to the projected problem too, by inserting time-independent momentum masks. The additional Hilbert–Schmidt error is therefore at most $2R_N$. This bound addresses the momentum domain, without any claim about an unrefined grid.

On this domain $H_0$ is bounded. About a time $t_*$ write $H=\sum H_j(t-t_*)^j$. Compute the propagation coefficients by

$$
U_0=I,\qquad
U_{k+1}=-\frac{i}{k+1}\sum_{j=0}^{k}H_j U_{k-j}.
$$

Here the subscripts refer to the local time series and $H_0$ in the recurrence denotes the full instantaneous coefficient. Split at pulse breakpoints. If the continuation on a disk of radius $r$ has operator bound $M$, a step $h<r$ has degree-$b$ remainder at most $e^{rM}(h/r)^{b+1}/(1-h/r)$ by Cauchy's estimate. For integrated observables subtract the **exact free propagator** and apply the recurrence to the difference, or subtract its free coefficients. On the disk the difference is Hilbert–Schmidt with bound $r V_2 e^{r(M+\|H_{\rm free}\|)}$ by Duhamel along radii, where $V_2$ bounds the restricted interaction Hilbert–Schmidt norm. This is finite on the bounded domain for the example, directly by the $L^2$ kernel. Use this prefactor instead in the same tail formula. Composing steps of Hilbert–Schmidt errors $e_i$ costs at most $\prod_i(1+e_i)-1$ by unitarity on real steps and the ideal property of this norm.

The finite integrals in the truncated formula may be enclosed by piecewise quadrature. For example partition compact boxes into cells, enclose the matrix products using interval extensions and bound cells intersecting the simplex or cutoff boundaries by supremum times volume. For the continuous tent kernels below, oscillatory factors on compact sets have bounded derivatives and the boundary cells have vanishing total measure. The same construction applies after squaring by using a second set of integration variables. Thus a finite precision prescription exists without identifying a box sum with a continuum integral. The cost need not be small. Pulse duration, integrated interaction and frequency bandwidth affect the required orders. No small-gradient, weak magnetic field, ultrarelativistic, or small charge assumption enters the all-order formula.


## 4. Spatially localized rotating pulse and an analytic continuum prediction

Set $m=1$, $0<t<\pi$, and zero outside. In temporal gauge take

$$
-e{\bf A}(t,{\bf r})=a\sin^4 t\,(\cos 2t,\sin 2t,0)\,
\prod_{i=1}^3\left[\frac{\sin(b r_i/2)}{b r_i/2}\right]^2,\qquad b=1/4.
$$

The magnetic field includes the cross product of the envelope gradient with the rotating direction. It varies in space and cannot be removed by taking a single spatial coordinate along the field. The pulse has finite spatial energy and uses the conserved current specified in Section 1. It is a sourced background outside the e-dipole family. Here

$$
w(k)=\prod_i b^{-1}(1-|k_i|/b)_+,\quad
\|w\|_2^2=(2/(3b))^3,\quad
x=3\pi a/8,\quad y\le a(2+3\pi/4),\quad
z\le a(4\pi+8+3\pi/2)
$$

for $a>0$. Use $\int|(\sin^4t)'|=2$ and $|(\sin^4t)''|\le4$. For $a=1.2$, $x>1$, the order-20 mean error from truncation alone is below $3.4\times10^{-8}$ by the bounds above. This is an error for the analytic integrals, independent of how they are later evaluated.

**Spin contrast.** Use the Dirac representation and canonical spin along $z$, with
$u(p)=c_p(I,\sigma\cdot p/(E_p+1))^T$ and
$v(q)=c_q(-\sigma\cdot q/(E_q+1),I)^T$ in block-column notation, $c_p=\sqrt{(E_p+1)/(2E_p)}$. At $p=0$ the first kernel has up and down rows, each with one nonzero entry of modulus

$$
a c_q w(-q)\left|\int_0^\pi \sin^4 t\,
 e^{i(1+E_q\mp2)t}\,dt\right|.
$$

The upper sign is resonant. Put $d=\sqrt{1+3b^2}-1$ and $h=\pi d/2$. On the transfer support $0\le E_q-1\le d$. Center time at $\pi/2$. For up, real-part projection on the central phase gives a factor at least $1-h^2/2$ relative to the zero-frequency integral. For down, the zero-detuning Fourier amplitude at frequency four is $\pi/16$, one sixth of $3\pi/8$. The detuning changes its modulus by at most $h$ times the zero-frequency integral. By (1) the sum of all remaining rows has $L^2(dq)$ norm at most $\|w\|_2(e^x-1-x)$ for either spin. Thus, putting $r=e^x-1-x$ and $a=.16$,

$$
n_\uparrow(0)\ge \|w\|_2^2
\left[x\sqrt{\frac{2+d}{2+2d}}(1-h^2/2)-r\right]^2>0.5088,\qquad
n_\downarrow(0)\le\|w\|_2^2[x(1/6+h)+r]^2<0.1122.
$$

The lower bracket is positive. In particular $n_\uparrow(0)>4.53 n_\downarrow(0)$. These are densities per $d^3p$. They include the all-order tail, with no numerical box assumptions.

For a nonzero lower bound on the **mean**, use $P=.1$, $Q=P+\sqrt3b$, $h_*=\pi(E_P+E_Q-2)/2$ and $\rho=PQ/[(1+E_P)(1+E_Q)]$. For $|p|\le P$ the first term has $|q|\le Q$. In $u^\dagger\boldsymbol\alpha\cdot\hat A\,v$, the additional two-small-component product after removing $c_p c_q$ has norm at most $\rho$ for the unit rotating direction $\hat A$. Repeating the up-row bound uniformly gives

$$
\mathcal N\ge\frac{4\pi P^3}{3}\|w\|_2^2
[x c_P c_Q(1-h_*^2/2-\rho)-r]^2>0.00195 .
$$

Here $c_P,c_Q,E_P,E_Q$ denote functions of the radial arguments. [Arithmetic](bounds.py) and [output](bounds.txt) give conservative truncation estimates. The initial total upper bounds are loose. The convergent formula is intended for refinement.

## 5. Comparison with direct evolution

[The separate benchmark](verify.py) uses momenta $\Delta k\{-1,0,1\}^3$, the same Galerkin truncation on both sides. The convolution matrix has entries $(\Delta k)^3w(p-q)$, with no wraparound. All 54 incoming negative-energy columns evolve in 108 dimensions. One method uses the local analytic time recurrence with Fourier coefficients of the trigonometric polynomials. The other integrates the Dirac equation by DOP853 from the trigonometric functions directly. The table reports the total box yield, two central mode occupancies, and Frobenius difference of all propagated columns for 16 equal steps of Taylor degree 18 against direct evolution.

|$a$|$b/\Delta k$|box yield|central up|central down|difference|
|---:|---:|---:|---:|---:|---:|
|.16|1|.930193|.0351118|.0009665|$1.37\,10^{-12}$|
|.16|2|.0359835|.0018587|.0000507|$2.59\,10^{-13}$|
|1.2|1|25.950919|.9755283|.0128699|$1.65\,10^{-11}$|
|1.2|2|1.765388|.0826747|.0018739|$1.38\,10^{-12}$|

At $b/\Delta k=1$ only zero transfer survives, with unit weight. This is the spatially homogeneous test, where the resonant central two-level interaction in the free picture is a fixed Pauli operator times $a\sin^4t$. The exact probability $\sin^2(3\pi a/8)$ agrees at both amplitudes. At ratio two all three spatial directions mix. The coarse box checks time integration and spin conventions only. In particular its yields and per-mode occupations are **not** the infinite-volume mean and densities. The continuum inequalities in Section 4 do not rely on those numbers. [Raw outputs](check_output.txt) include the coarser time series and orthogonality residuals.

[The strong-field review](https://arxiv.org/abs/2203.00019), [four-dimensional e-dipole calculation](https://arxiv.org/abs/2308.01659) and [numerical multidimensional Dirac solver](https://arxiv.org/abs/2512.16889) provide context. The new control used here is a common-time derivative estimate on every transfer path, converting an all-order kernel series to an integrated error and supplying a continuum spin test on a nonseparable space-time evolution.

