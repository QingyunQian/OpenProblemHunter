# Splitting closes the upper gap in the full moment hierarchy

**Yes** to closure and **no** to finite accumulation. A genuine amplitude admits a continuation argument forcing meromorphy. A sequence of truncated positive data need not a priori be a sequence of such amplitudes. I show separately that even a weak columnwise moment relaxation closes the gap as the order goes to infinity.

I use the stated planar analyticity in the following form. After subtracting both massless poles, one may take $`s`$ off the physical slit $`[1,\infty)`$ and $`t`$ in a small complex disk about zero. No analyticity through the slit is presumed. For the hierarchy this domain will be *derived* from positivity. Statements about numerical bounds concern exact feasibility with all orders restored. They give no rate or claim about roundoff or runs retaining a fixed finite set of spins or nonlinear constraints.

## 1. An imaginary translation removes the slit

Write

```math
A(s,t)=-1/s-1/t+B(s,t),\qquad \phi(s)=B(s,0),\quad
 P(z)=\int_0^z\phi(v)\,dv,\quad F(z)=z e^{-P(z)}.
```

On $`D=\mathbb C\setminus[1,\infty)`$ the primitive is single valued and $`F`$ has just one zero there, simple at zero. Locally splitting implies

```math
A(s,t)=-\frac{F(s+t)}{F(s)F(t)}. \tag{1}
```

Indeed compare constant terms at $`c=0`$ in $`A(s,t+c)A(t,c)=A(s,t)A(s+t,c)`$. With $`b(t)=-1/t+\phi(t)`$ this gives $`\partial_t A=A[b(t)-b(s+t)]`$. Use $`F'/F=-b`$ and the $`-1/t`$ singularity to integrate. This is a germ identity.

Fix $`\tau=i\epsilon`$ in the small disk and define on $`D+\tau`$

```math
F_{\rm ext}(w)=-A(w-\tau,\tau)\,F(w-\tau)F(\tau).
 \tag{2}
```

The apparent pole at $`w=\tau`$ cancels. On $`D\cap(D+\tau)`$ this agrees with $`F`$ by (1) and the identity theorem, since the complement of the two parallel rightward rays is connected. The union is the whole plane. **Thus $`F`$ is entire.** Formula (1) now provides meromorphic continuation with no finite accumulation of poles or continuum cuts. A singularity allowed on a shifted $`s+t`$ channel could invalidate (2), which is why planar analyticity matters.

A zero of order $`d`$ at a massive location $`\mu`$ produces a pole of order $`d`$ for generic small negative $`t`$. The absorptive parts in the stated dispersion relation are measures there. Higher isolated poles would require derivatives of delta functions and are excluded. With simple zeros the coefficient of $`1/(\mu-s)`$ is

```math
r_\mu(t)=\frac{F(\mu+t)}{F'(\mu)F(t)},\qquad r_\mu(0)=1 . \tag{3}
```

This reduces genuine amplitudes to the isolated-pole case in the question. The next steps give an independent bound and control truncations.

## 2. Compactness from columnwise positivity

Put $`b_{pq}=[s^pt^q]B`$, $`a=b_{10}=a_{0,0}>0`$, $`c_{pq}=b_{pq}/a`$. Then

```math
c_{10}=1,\quad c_{00}=0,\quad X=c_{20},\quad
 Y=5c_{30}-2c_{21}=a . \tag{4}
```

For the last equality expand (1) through total degree three in $`B`$. In fact $`b_{21}=(5b_{30}-a^2)/2`$. The massless coupling is one as in the question.

For $`p\ge1`$, the once-subtracted partial-wave moments have the form

```math
c_{pq}=\int u^{p-1}u^q L_q(J)\,d\pi(u,J),\quad
 L_q(J)=\begin{cases}
 (J+q)!/[(q!)^2(J-q)!],&J\ge q,\\
 0,&J<q ,
 \end{cases} \tag{5}
```

where $`u=1/\mu\in[0,1]`$ and $`\pi`$ includes the forward weight $`\mu^{-2}/a`$. Indeed the subtracted pole expands as $`\sum_{p\ge1}s^p/\mu^{p+1}`$ and the Legendre polynomial is $`P_J(1+2ut)`$. The subtraction function is fixed by crossing. Here $`p`$ is the **actual power of $`s`$**.

We need only these linear tests for each column, valid also on the closed moment cone:

```math
\sum_{i=0}^d(-1)^i \binom di c_{p+i,q}\ \ge0
 \qquad(p\ge1,\ q,d\ge0). \tag{6}
```

They insert $`u^{p-1}(1-u)^d`$ in a positive column measure. No joint moment reconstruction in spin is needed.

Take finite sections including (6), crossing, the hidden zero, and all Taylor coefficients of the splitting identity up to increasing order, clearing the massless denominators. Include (4). At any order the nonlinear equalities may be imposed directly or by exact scans. In normalized variables use $`A=A_0+a C`$, $`A_0=-1/s-1/t`$, $`C=B/a`$, and divide the splitting difference by $`a`$ before imposing it. The resulting equations are polynomial since $`A_0`$ itself splits. This is immaterial at positive $`Y`$ and preserves the closure as $`Y\downarrow0`$. The proof applies to any stronger tests exhausting these constraints.

For each fixed index, eventually

```math
0\le c_{p0}\le1,\qquad
 0\le c_{pq}\le c_{1q}=c_{q1}\le c_{11}=2X\le2
 \quad(p,q\ge1).
 \tag{7}
```

Use crossing and the first finite difference in (6). The hidden zero and crossing give $`c_{11}=2c_{20}`$. Also $`0<a=Y\le5`$ by (4). From any sequence of increasing-order feasible points one can therefore extract a diagonal subsequence converging coefficientwise, including $`a`$, with all infinite constraints.

In the limit the Hausdorff criterion (6) gives positive measures $`\sigma_q`$ on $`[0,1]`$ with $`c_{pq}=\int u^{p-1}d\sigma_q`$ for $`p\ge1`$. One short proof puts weights $`\binom mj\mathcal L_q[u^j(1-u)^{m-j}]`$ at $`j/m`$, where $`\mathcal L_q(u^j)=c_{j+1,q}`$. These are nonnegative with total $`c_{1q}`$. A weak subsequential limit has the stated moments because Bernstein polynomials of a fixed monomial converge coefficientwise to it.

Consequently the normalized germ has continuation

```math
C(s,t)=t\int\frac{d\sigma_0(u)}{1-tu}
       +s\sum_{q\ge0} t^q\int\frac{d\sigma_q(u)}{1-su},
 \qquad s\in D,\quad |t|<1 . \tag{8}
```

The first term is crossing. The series converges normally by (7) and compactness of the $`u`$ interval. All formal splitting relations therefore give analytic identities near zero. This is the step between infinite constraints and a function on which (2) can be used.

## 3. Recovering a discrete forward measure, including the point at infinity

First suppose the limiting $`a>0`$. Apply (1)–(2) to (8). For fixed $`|t|<1`$ the $`s`$-dependent measure in (8) is finite, even for complex $`t`$. Near $`s=\mu+i\eta`$ with finite $`\mu\ge1`$ its kernel is $`O_\mu(1/|\eta|)`$ uniformly in $`u`$ as $`\eta\to0`$. Thus the zeros of $`F`$ on the massive slit are simple, by taking generic $`t`$. For $`0<t<1`$ the measure $`\sum_q t^q\sigma_q`$ is positive **and contains $`\sigma_0`$**.

The forward function satisfies

```math
\phi(s)=a s\int\frac{d\sigma_0(u)}{1-su}=\frac1s-\frac{F'(s)}{F(s)}.
 \tag{9}
```

Apart from $`u=0`$, the measure is supported precisely at $`u=1/\mu`$ for massive zeros $`\mu`$. To see this, set $`z=1/s`$. The left side divided by $`a`$ becomes $`\int d\sigma_0(u)/(z-u)`$. On any open interval off the poles with $`z>0`$ it continues analytically with real boundary values. Integrating the negative imaginary part from the upper half plane recovers the measure by the Poisson kernel, so the interval has zero mass. The coefficient of $`1/(\mu-s)`$ from an atom is $`a\mu^2\sigma_0(\{1/\mu\})`$. By (9) this equals one. Applying the same atom computation to (8) now gives

```math
r_\mu(t)\ \ge 1,\qquad 0<t<1.
```

In particular a neighboring zero at $`\mu+t`$ in this range contradicts (3). Hence the ordered zeros $`\mu_i`$ obey $`\mu_1\ge1`$, $`\mu_{i+1}-\mu_i\ge1`$.

It is important to check $`u=0`$, since spectra can escape to infinity in finite sections. Put $`\gamma=a\sigma_0(\{0\})`$. Equation (9) gives $`\phi(-R)\le-\gamma R`$. Thus along $`[-R,-R+t]`$ at fixed $`0<t<1`$,

```math
\frac{d}{dx}\log |F(x)|=\frac1x-\phi(x)
 \ \ge\ \gamma(R-t)-\frac1{R-t}.
```

If $`\gamma>0`$, (1) would grow at least exponentially at $`s=-R`$ for this positive $`t`$. But (8) grows at most linearly there by $`1+Ru\ge1`$ and (7). So $`\gamma=0`$. This argument uses the derived positive-transfer representation, without strengthening the original negative-transfer Regge assumption.

Since $`\sigma_0`$ has total one, we conclude

```math
Y=a=\sum_i\mu_i^{-2},\qquad XY=\sum_i\mu_i^{-3}. \tag{10}
```


For a genuine amplitude the same steps can be reached directly after (3). The pole function (3) is analytic on a neighborhood of the physical $`t`$ interval $`[-\mu,0]`$. Its nonnegative Legendre coefficients give nonnegative Taylor coefficients at zero (analyticity gives exponential Legendre convergence and termwise endpoint differentiation). As (3) has no singularity in $`|t|<1`$, this gives $`r_\mu(t)\ge1`$ there for positive $`t`$. The gap follows as above. Moreover $`|r_\mu(t)|\le r_\mu(0)=1`$ at fixed $`-1<t<0`$. In the once-subtracted relation the sum is then dominated locally off the slit by a constant times $`\sum_i\mu_i^{-2}<\infty`$. Taking $`t\uparrow0`$ gives (9) with just the discrete weights, proving (10) directly.

If $`a\to0`$ along the finite sections, the limiting normalized identity is the linearization at $`A_0`$. Put $`P_1(z)=\int_0^z C(v,0)\,dv`$. The same local differential equation used for (1), at first order in a formal parameter multiplying $`C`$, gives

```math
C(s,t)=\frac{s+t}{st}\,[P_1(s+t)-P_1(s)-P_1(t)] .
```

Taking $`t=\tau`$ as in (2) solves this identity for $`P_1(s+\tau)`$ and extends it to an entire function. The apparent division by $`s+\tau`$ at zero is removable by the local identity. Hence $`C(s,0)`$ is entire. Its coefficients are moments of the probability $`\sigma_0`$, which must be supported at zero since any positive mass on $`[\epsilon,1]`$ forces a finite radius of convergence. Thus $`X=0`$ at this limiting endpoint.

## 4. The boundary and convergence

The ordered entries $`v_i=\mu_i^{-2}`$ satisfy $`v_i\le i^{-2}`$. For total $`Y`$ with $`H_n^{(2)}\le Y\le H_{n+1}^{(2)}`$ the sequence

```math
(1,1/4,\ldots,1/n^2,\ Y-H_n^{(2)},0,\ldots)
```

dominates all prefix sums, taking the initial list empty for $`n=0`$. By convexity it maximizes $`\sum_i v_i^{3/2}`$. For infinite lists this follows also by comparing $`\sum_i(v_i-h)_+`$ for every $`h>0`$ using prefix sums, then integrating against $`3/(4\sqrt h)`$. Therefore

```math
\boxed{\displaystyle
 X\le\frac{H_n^{(3)}+(Y-H_n^{(2)})^{3/2}}{Y}.}
```

The limiting endpoint at $`Y=\zeta(2)`$ follows by taking all entries at their caps. At $`Y=0`$ the continuous extension is zero. Requiring an actual pole precisely at one restricts the attainable range to $`Y\ge1`$ for nontrivial amplitudes. The usual bootstrap gap convention permits masses starting above one as well.

The bound is sharp on the stated isolated-pole boundary by the positive integer-prefix plus final-pole constructions of [Shao and Vichi, Secs. III–IV](https://arxiv.org/pdf/2607.27300), including the Veneziano limit. Those amplitudes satisfy the finite tests. If points at increasing orders retained any fixed excess on the displayed range, the diagonal subsequence above and continuity of the boundary would give a limiting point with that excess, a contradiction. In particular the **maximal positive excess tends to zero**, with no assumption that spin or mass support stabilizes at finite order.

The numerical setup and elimination of the cubic coupling are discussed by [Berman, Elvang and Figueiredo, Sec. 3](https://arxiv.org/pdf/2506.22538). The [analytic Veneziano bootstrap](https://arxiv.org/abs/2605.11084) addresses uniqueness with additional input. Here the meromorphic boundary and its extremizers are prior results. The added ingredients are the passage from a local splitting germ to an entire reciprocal factor, the convergence argument for positive truncated columns and the exclusion of escaped forward weight. The script checks rational examples of the identities, residues and prefix inequalities independently of the proof.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
