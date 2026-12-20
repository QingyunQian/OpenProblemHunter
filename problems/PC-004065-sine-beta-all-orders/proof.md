# An all-orders expansion of the Sine-beta pair correlation for every positive beta

Qingyun Qian and Huai-Ming Yu

## The result

Write $a=\beta/2>0$, $x=2\pi r$, $d_m=2m^2/a$ and
$$
C_0=1,\qquad C_m=\prod_{j=1}^m\left[\Gamma(1+j/a)\,\frac1{\Gamma(1-(j-1)/a)}\right]^2 .
$$
Use entire reciprocal Gamma, including at zeros. Define the real matrix H on indices $n\ge0$ by a zero row at zero and
$$ H_{n,n-1}=n(n-1-a)/a,\quad H_{nn}=-d_n,\quad H_{n,n+1}=n(n+1+a)/a.$$
For a fixed m put $u_0=e_m$. At step $k\ge1$ first compute
$$u_{k,n}=\frac{[(H+(d_m+k-1)I)u_{k-1}]_n}{n-m}\quad(n\ne m),\qquad
u_{k,m}=-\frac1k\sum_{n\ne m}H_{mn}u_{k,n}.$$
Write $c_{mk}=\sum_n u_{k,n}$. The support is within k of m. In particular $c_{m0}=1$.

**Theorem.** At unit intensity, for every fixed real $B>0$,
$$
h_\beta(r)=2\operatorname{Re}
\sum_{\substack{m,k\ge0\\0<d_m+k<B}}
 C_m e^{imx} i^k c_{mk}\,x^{-d_m-k}
 +O_{a,B}(x^{-B}).
$$
There is no logarithmic exception when two exponents coincide. The smooth term begins with $-2/(a x^2)=-1/(\pi^2\beta r^2)$ because $c_{02}=1/a$ and odd smooth powers are imaginary. Taking $B=4$ gives precisely the asked form, with
$$a_m=2C_m(2\pi)^{-d_m},\qquad b_m=-c_{m1}/(2\pi).$$
For example, at $\beta=4/3$ this gives $h=-3/x^2+(9\pi/8)\cos(x)/x^3+O(x^{-4})$, since $2\Gamma(5/2)^2=9\pi/8$.

## Inputs and scope of the extension

We use the Qu–Valkó series and moment equations as normalized in Assiotis, equations (2), (4)–(8). In particular $q_0=1$, the $q_n$ are moments of one unit complex random variable, $q_n(0+)=1$, and
$$
q_n'=in q_n+\frac n{ax}[(n+a)q_{n-1}-2nq_n+(n-a)q_{n+1}].
$$
With $\psi_n=(-1)^n\Gamma(2a+1)/(2^{2a}\Gamma(a+n+1)\Gamma(a-n+1))$ let $z_n=\psi_n q_n$, including $z_0=\psi_0$. Direct recurrence gives
$$z'=(iN+H/x)z,\quad N_{nn}=n,\qquad h_\beta(r)=2\operatorname{Re}\sum_{n\ge1} z_n(x)/\psi_0.$$
This does not divide by any possibly vanishing $\psi_n$ for $n>0$. A key external estimate is **Assiotis, Lemma 3.1**, uniform rapid decay of $q_n$ in n for $x\ge1$ at each real a. Consequently z is bounded there in every seminorm $\sup_n(1+n)^s|z_n|$. We also use the even-beta Selberg representation quoted below. These are substantive inputs.

The new steps are an arbitrary-order normal form with summable error, extraction and continuation of *each* corrected mode, including small a, and identification of every coefficient. We follow Assiotis's first-harmonic strategy for integer interpolation and explicitly retain his finite-section boundary correction.

## 1. Diagonalization to finite order suffices

Let $D_{nn}=d_n$. Form a left multiplier $P=I+\sum_{k=1}^K P_k x^{-k}$ and cancel powers through K in
$$P'+P(iN+H/x)-(iN-D/x)P.$$
For row m the coefficient at k is
$$i(n-m)(P_k)_{mn}+[P_{k-1}(H+(d_m-k+1)I)]_{mn}.$$
Set the off-diagonal entries to annul it. At the next order the diagonal equation sets $(P_k)_{mm}=\sum_{n\ne m}(P_k)_{mn}H_{nm}/k$. At order one the diagonal vanishes automatically. Thus the polynomials are consistent in K, of bandwidth at most k with entries polynomially bounded in the indices. The residual is exactly $x^{-K-1}(P_K H+(D-KI)P_K)$. Formal inversion is unique. Its mth column is $\sum i^k u_k x^{-k}$ by the right equation, giving the recurrence in the theorem. These are finite products at each order. No bounded inverse of an infinite matrix at a numerical x is needed.

For $w=Pz$ the inhomogeneous term in
$$w_n'=(in-d_n/x)w_n+f_n$$
is $O(x^{-K-1})$ in every rapid-decay seminorm by the cited estimate. Take $K>B+1$ integral. For $d_n<B$ integration gives
$$w_n=A_n e^{inx}x^{-d_n}+O(x^{-K}),\qquad
A_n=\lim_{x\to\infty} e^{-inx}x^{d_n}w_n(x).$$
This limit is independent of any truncation order greater than $d_n$. For the other n use $(t/x)^{d_n}\le(t/x)^B$ on $1\le t\le x$. Variation of constants from 1 now gives $O(x^{-B})$ simultaneously in every seminorm on that tail. Multiplication by the truncated formal inverse through K costs only finitely many higher seminorms. Its product with P differs from I by $O(x^{-K-1})$ on this bounded family. Thus the asserted expansion follows by summation once $A_m=\psi_0 C_m$ is proved. Row zero is fixed, and in the inverse all positive-order entries of row zero vanish. In particular the leading constant is subtracted only once in the pair correlation.

## 2. Holomorphic corrected amplitudes

Use the connected complex domain
$$\mathcal U=\{\operatorname{Re}a>1/2\}\ \cup\ \{\operatorname{Re}(1/a)>1\}.$$
It contains the entire positive axis. Put $\sigma=\operatorname{Re}(1/a)>0$. Work first on positive indices $1,\ldots,R$, with source $b=-\psi_0 e_1$ in the numerator of the $1/x$ term. Let $H_R$ omit row and column zero, truncate at R, and replace the last diagonal by $-R^2/a-R$. This is Assiotis's correction. For the truncated entrance vector $\psi^R$ on these indices we have $H_R\psi^R+b=0$ by the Gamma recurrence. Denote the propagator of $iN+H_R/x$ by $V_R(x,t)$.

We give bounds sufficient for the higher-order argument. For $R\ge2$ the real part of the quadratic form of $H_R$ is
$$-\sigma E-\operatorname{Re}\sum_{n<R}\bar u_nu_{n+1}-R|u_R|^2,\qquad
E=\sum_{n<R}n(n+1)|u_n-u_{n+1}|^2+R|u_R|^2.$$
Indeed the imaginary parts of the $1/a$ terms cancel in the Hermitian part. Telescoping gives $\|u\|^2\le E+2\sqrt E\|u\|$, hence $E\ge\|u\|^2/6$. Therefore $\|V_R(x,t)\|\le(x/t)^\kappa$, $\kappa=1-\sigma/6<1$. When $\sigma\ge1$ one may instead take $\kappa=-1/2$. The Hermitian tridiagonal matrix has nonnegative upper entries $\sigma n(n+1)-1/2$ and its row sums are at most $-1/2$.

Define
$$Z_R(x)=\psi^R+i\int_0^x V_R(x,t)N\psi^R\,dt.$$
It solves the forced equation and is holomorphic in a at fixed x by locally uniform convergence. For $\operatorname{Re}a>1/2$, $\|N\psi^R\|$ is locally bounded uniformly in R and is $O(1+|a|)$ on $\operatorname{Re}a>3$, by Parseval on $|\sin(\theta/2)|^{2a}$ and its derivative. The same Fourier representation gives $|\psi_0|\le1$ and $\|\psi^R\|\le1$. On the second region $\sigma>1$ use instead
$$Z_R(x)=\int_0^x V_R(x,t)b\,dt/t.$$
This identity follows by variation from a positive lower endpoint and passage to zero for each finite R using $\kappa=-1/2$. It bounds the norm by 2 even where the derivative Parseval bound would fail. Consequently $\|Z_R(x)\|\le C(1+x)$ locally uniformly in a and uniformly in R. On $\operatorname{Re}a>3$ one can use $C=C_*(1+|a|)^3$ since $\sigma^{-1}=|a|^2/\operatorname{Re}a$.

For fixed m on a compact subdomain choose $K>1+\sup\operatorname{Re}d_m$ and $R>m+K+2$. Adjoin the constant zeroth entry $\psi_0$. Apply just row m of P to this augmented vector and multiply by $e^{-imx}x^{d_m}$ with real log x. The derivative on $x\ge1$ is bounded by
$$C x^{\operatorname{Re}d_m-K}.$$
Indeed the residual row only uses finitely many indices away from the modified boundary. Thus the limits $A_{m,R}$ are holomorphic and locally uniformly bounded, with locally uniform tails independent of R. Different sufficient orders K agree by the linear growth bound. On the **whole** half-plane $\operatorname{Re}a>3$ choose one K greater than $1+2m^2/3$. The finitely many P entries are bounded there, as polynomials in $1/a$ with fixed denominators. This yields $|A_{m,R}|\le C_m'(1+|a|)^3$ for all sufficiently large R.

### Matching real parameters

For real $a\ge1$ we can use Assiotis's finite-section argument (Lemma 4.1, step 4). Here are details. For $h=1-\operatorname{Re}q_1$, writing $c$ for the cosine of the random phase, the equation gives
$$h'\le\sqrt{2h}-x^{-1}\mathbb E[(1-c)(2+(2-2/a)c)]\le\sqrt{2h}.$$
Thus $h\le x^2/2$, by integration after regularizing the square root. Hence $|q_n-1|\le nx$ and $|q_{n+1}-q_n|\le x$. The physical and finite sections differ initially by $O(x)$ in norm. Their difference satisfies the finite equation with one extra last-row forcing bounded by
$$\frac{R(R+a+1)}{a x}|\psi_{R+1}|\,|q_R-q_{R+1}|=O_a(R^{1-2a}).$$
Here $|\psi_n|=O_a(n^{-1-2a})$, with eventual zeros at integral a. Variation of constants and $\kappa<1$ give convergence at every fixed x.

For $0<a<1$, no positive-index $\psi_n$ vanishes. Divide the finite coordinates by these weights. In log time the real part of the evolution operator before the imaginary diagonal is a birth-death generator with rates $n(n+a)/a$ down and $n(n-a)/a$ up, absorbing zero, and upward jumps deleted at R. This description concerns the matrix acting on functions. Its finite solution has modulus at most one by the maximum principle from the entrance value one. The imaginary potential does not increase modulus. On the interior $1,\ldots,R-1$ compare it with the physical moments. The difference has zero boundary at zero and modulus at most two at R. The function $2n/R$ is a supersolution since the generator applied to n is $-2n$. On any finite log-time interval add the maximum initial difference, then let its left endpoint tend to minus infinity for fixed R. The modulus comparison follows by taking the upper right derivative at zeros. Hence the fixed-coordinate error is at most $2n/R$.

We have proved convergence at fixed x in all the finitely many coordinates needed for each corrected row. Uniform tail control then gives convergence of the corrected amplitudes to the real $A_m$ of Section 1. Vitali's theorem extends these amplitudes holomorphically to $\mathcal U$, retaining the polynomial bound. More formally exhaust the domain by nested relatively compact connected sets meeting the positive axis, using one sufficiently large K on each and ignoring finitely many R. Uniqueness on overlaps identifies the limits. This avoids requiring a single K all the way to $a=0$.

## 3. Integer interpolation data from the corners

For positive integer $a=l$ use Forrester's integral as printed in Qu–Valkó (17), in the unit-intensity convention. Up to an x-independent normalization it gives $1+h$ as
$$
x^{2l}\int_{[0,1]^{2l}}e^{ix(\sum u_i-l)}
\prod_i [u_i(1-u_i)]^{1/l-1}\prod_{i<j}|u_i-u_j|^{2/l}\,du.
$$
We spell out the leading coefficient at *each* frequency. Off small corner neighborhoods, integrate by parts repeatedly using the vector field with components $u_i(1-u_i)$, divided by their sum. Its action on the phase sum is one. It is tangent to the faces and collisions. In particular differences of its components are smoothly divisible by $u_i-u_j$ away from corners, so all iterated adjoints leave the original weight times a smooth bounded factor. Boundary terms vanish by the same tangencies, or by transporting with the local flow. These pieces are rapidly decreasing.

At a corner with $l-m$ coordinates near zero and $l+m$ near one, scale distances to the endpoints separately by their sums in each group. A group of size j has radial density proportional to $s^{j^2/l-1}$. Its simplex density is integrable by the positive Vandermonde exponent and the endpoint exponent greater than $-1$. All cross factors are smooth near that corner. Use smooth cutoffs in the two sums equal to one near zero. Taylor expansion or the one-sided Fourier endpoint formula in each radial variable gives a series in integer inverse powers multiplying
$$e^{imx}x^{-2m^2/l}.$$
For clarity, a radial power $s^{b-1}$ contributes $\Gamma(b)e^{\pm i\pi b/2}x^{-b}$ with the sign of the phase. This follows by exponential regularization. For a Taylor remainder vanishing to order k after removing the power, split at $1/x$ and integrate by parts more than $b+k$ times outside to get $O(x^{-b-k})$, uniformly in smooth parameters and their derivatives. This justifies iteration. Empty groups contribute one. The two leading phases multiply to $\exp(i\pi[(l-m)^2-(l+m)^2]/(2l))=1$.

The simplex factor times its radial Gamma factor is the Laguerre Selberg integral
$$Z_j=\prod_{h=1}^j\frac{\Gamma(1+h/l)\Gamma(h/l)}{\Gamma(1+1/l)},\qquad Z_0=1.$$
The zero-frequency constant is one by Section 1. Taking ratios of corner multiplicities and these integrals gives the positive-frequency coefficient
$$\frac{\binom{2l}{l-m}}{\binom{2l}{l}}\frac{Z_{l-m}Z_{l+m}}{Z_l^2}=C_m(l),\qquad 1\le m\le l.$$
For each fixed m it suffices to compare at integers $l>2m^2$. Then $d_m<1$, so no subleading term can interfere. Distinct lower powers can be removed in increasing order, since a finite trigonometric polynomial that tends to zero vanishes identically. Consequently $A_m(l)=\psi_0(l)C_m(l)$.

## 4. Uniqueness and checks

On $\operatorname{Re}a>3$ the Gamma product for fixed m is bounded. Its positive Gamma arguments stay in a compact subset of the right half-plane and the reciprocal factors are entire on a bounded set. Thus
$$[A_m(a)-\psi_0(a)C_m(a)]/(1+a)^4$$
is bounded and holomorphic there. Its integer zeros violate the Blaschke condition under $w=(a-4)/(a-2)$ since the sum of $2/(l-2)$ diverges. The function vanishes identically. Analytic continuation on $\mathcal U$ proves the amplitude formula for every positive a. Together with Section 1 this proves the theorem.

The exact checker tests the series equations, including the smooth coefficient and the decoupling at integer a. The optional independent finite-section integration uses NumPy and SciPy. Run `OPENBLAS_NUM_THREADS=1 python3 numerics.py`. In numerical.txt the columns are beta, x, computed truncated correlation at R=32, the absolute difference from R=18, then errors of the expansions keeping powers up to and including 2 and 6. These finite-section differences are diagnostics only.

The optional script `pfaffian.py` also compares the expansion through exponent 12 against the closed classical formulas for beta 1, 2 and 4 using sine integrals at three distances each. This tests the phase and the normalization independently of the ODE integration.

## Sources

- [PC-4065](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4065)
- [Qu and Valkó, pair-correlation hierarchy and Eq. (17)](https://arxiv.org/abs/2509.15446)
- [Assiotis, BKT transition for Sine beta, especially Lemma 3.1 and Section 4](https://arxiv.org/abs/2610.13484)
- [Background on what the rational-coupling truncation does not prove](https://arxiv.org/abs/2603.15289)
- [Laguerre normalization as a Selberg limit](https://arxiv.org/abs/cond-mat/9803355)
