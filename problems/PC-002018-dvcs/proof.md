# What a wider DVCS lever arm can and cannot measure

## 1. Observable, conventions and distinct targets

Fix momentum transfer $t$, a common scheme and an input scale $\mu_0$. Write

$$D^q(z)=(1-z^2)\sum_{n=1,3,\ldots}d_n^q C_n^{3/2}(z),\qquad D_q=\int_{-1}^1zD^q(z)\,dz=\tfrac45d_1^q.$$

The design variable is the leading-twist **subtraction constant**, assumed isolated. Errors made isolating it must enter the data budget. Its Born value at scale $Q$ is $4\sum_q e_q^2\sum_{n\ {\rm odd}}d_n^q(Q)$. We divide by $4\sum_q e_q^2=8/3$ and call the normalized signal $y$. The [form-factor review](https://arxiv.org/abs/2303.08347) poses the separation problem. [Dutrieux et al.](https://arxiv.org/abs/2101.03855), Eqs. (50)–(59), give the evolution conventions. The [collider analysis](https://arxiv.org/abs/2410.13518), especially Eqs. (56)–(65) and Sec. 6, studies shadow D-terms, the two-mode lever arm and NLO fits. [Cloët et al.](https://arxiv.org/abs/2612.00206), Sec. V and the discussion of the independent D-term, examine resolved directions of finite discretizations. Our questions are whether *prescribed low moments* remain identifiable with an unrestricted tower, and which extra matrix element best stabilizes them under an explicit budget. The [related PC-9950 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/3434) sets the separate D-term to zero and studies a different ambiguity.

Use three massless flavors. At each odd index set $q=(d^u+d^d+d^s)/3$, $r=(d^u-q)/2$ and $v=(d^d-d^s)/2$. The electromagnetic combination at the input is $q+r$, and

$$d^u=q+2r,\qquad d^d=q-r+v,\qquad d^s=q-r-v.$$

Thus a quark average, a flavor-symmetric coefficient and an individual flavor require distinct assumptions. The direction $v$ is exactly invisible in this channel in massless QCD with equal down and strange charges, even with singlet mixing. Independent flavor information is necessary to bound it. The calculation below gives the common-flavor case, an explicit up-quark example and a formula for the other flavors.

## 2. Leading-log response with quark–gluon mixing

Use $\tau=(2/\beta_0)\log[\alpha_s(\mu_0^2)/\alpha_s(Q^2)]$, $\beta_0=9$, on $0\le\tau\le T$. A lower reference may always be used for a finite perturbative window, with the finite low-mode transformation inverted to report at another scale. With $H_j=\sum_{k=1}^j1/k$, $L=n^2+3n+4$, set

$$
\begin{aligned}
a&=\tfrac43(2H_{n+1}-\tfrac32-1/[(n+1)(n+2)]),\\
b&=-\tfrac32 L/[n(n+1)(n+2)],\\
c&=-\tfrac83 L/[(n+1)(n+2)(n+3)],\\
d&=1+3(2H_{n+1}-\tfrac{11}6-2/[n(n+1)]-2/[(n+2)(n+3)]).
\end{aligned}
$$

Let $\lambda_\pm=(a+d\pm\sqrt{(a-d)^2+4bc})/2$ and $w=(\lambda_+-a)/(\lambda_+-\lambda_-)$. The nonsinglet rate is $a$. Normalize the independent gluon coordinate $h$ by writing the two quark eigen-amplitudes as $d^-=wq+h$ and $d^+=(1-w)q-h$. Equivalently $h=d^g/(a_n^--a_n^+)$ with $a_n^\pm$ the gluon-to-quark factors of Eq. (57) of Dutrieux et al., since $w a_n^-+(1-w)a_n^+=0$. A budget on $h$ must be translated before comparison with a raw gluon coefficient. Define $E_\lambda(\tau)=\exp(-\lambda\tau)$. The observation is the sum over odd $n$ of

$$ X_n(\tau)(q_n,h_n,r_n)^T,\qquad
X_n=(wE_{\lambda_-}+(1-w)E_{\lambda_+},\ E_{\lambda_-}-E_{\lambda_+},\ E_a). $$

At the input the gluon drops out of the Born signal. At higher scales even a vanishing input gluon allows radiatively generated mixing. The two lowest nonsinglet rates are $16/9,157/45$. The spin-two eigenvalues are $0,25/9$. For $n=3$ the singlet rates lie in $(3.419,3.420)$ and $(7.369,7.370)$ by direct substitution. Thus the six low exponents are distinct. Six distinct scale nodes suffice in noiseless arithmetic with the higher tower known and the visible six coordinates free, by the exponential zero-count argument below. Conditioning is a separate issue.

## 3. An obstruction independent of the number of retained nuisance parameters

**Theorem.** Permit arbitrary finite higher Gegenbauer expansions. Arbitrary changes of $q_1,q_3$, including with their input gluon changes fixed to zero, can be hidden exactly at any finite set of scales by changing higher modes. They can also be hidden to any prescribed positive uniform tolerance on the entire compact scale interval. One may protect any finite set of higher modes and work within flavor symmetry. The same construction hides any specified changes of the visible low vector. In the unrestricted flavor model one can instead use only higher nonsinglets, leaving *all* gluons fixed.

**Proof.** Choose only slow singlet eigenvectors at high indices, with $q_n$ their amplitude and $h_n=(1-w_n)q_n$, so that each supplies exactly $E_{\lambda_-(n)}$. The sequence of slow rates is positive and strictly increasing for $n\ge3$. Indeed $a,d$ increase, $|b|,|c|$ decrease by the rational formulas (the common factor $L/[(n+1)(n+2)]=1+2/[(n+1)(n+2)]$ decreases), and the lower eigenvalue increases with either diagonal and decreases with $bc$. At $n=1$ it is zero. Also $0<\lambda_-<a=O(\log n)$ for $n>1$, and $0<w<1$. The nonsinglet rates have the same growth and strict ordering.

For $m$ distinct nodes choose any $m$ unprotected higher rates. Their evaluation matrix is invertible. Divide a putative nonzero linear combination with $m$ distinct zeros by its first exponential and differentiate. Rolle's theorem gives at least $m-1$ zeros for a combination of $m-1$ distinct exponentials, contradicting induction after removal of zero coefficients. Solving this square system cancels the low signal exactly. Repeated nodes add no constraints.

For continuous coverage, take $m$ consecutive available higher rates $\lambda_j$ beyond the last protected mode. Interpolate $e^{-\lambda\tau}$ as a function of **rate** at a low rate $\lambda_*$ using the Lagrange weights $L_j(\lambda_*)$. The interpolation remainder, valid also for extrapolation by applying Rolle's theorem on the hull including the evaluation point, obeys

$$
\sup_{0\le\tau\le T}\left|E_{\lambda_*}(\tau)-\sum_jL_j(\lambda_*)E_{\lambda_j}(\tau)\right|
\le\frac{T^m}{m!}\prod_j|\lambda_j-\lambda_*|
\le\left(\frac{eT\,C\log(m+2)}m\right)^m\longrightarrow0.
$$

Use linearity on the finite low signal. For any fixed low shift choose $m$ large enough for its size. This proves unbounded worst-case uncertainty already at a zero data vector with any strictly positive tolerance. For general data with a strictly feasible fit, apply the construction within the slack. Finite sets of bounded linear bin averages can even be matched exactly: their higher-mode images form a subspace of a finite-dimensional space, hence are closed and contain the limits just constructed. This argument does not say that exact noiseless continuum data have a nontrivial kernel.

The examples are finite polynomials with the required parity and endpoints and may enter the usual D-term contribution to polynomiality. Their sizes can be extreme. For $\mu_0^2=2$ and $Q^2\le100$ in the running model below, nine slow rates $n=5,\ldots,21$ (odd) hide a unit low slow mode with uniform error at most $2.32\times10^{-6}$. Their absolute weights sum to approximately $4.06\times10^7$. This is an instability example, not a naturalness estimate. It explains exactly which inference needs a size bound. Additional dynamical restrictions on possible proton matrix elements can rule out such inputs. Nor does a finite list of pure higher **coefficients** remove the obstruction. A higher-spin **Mellin** measurement generally also contains the low coefficients, which is why it helps.

## 4. Sharp errors with a bounded infinite tower

Let $\theta$ contain the free low coordinates. Subtract any fixed or central inputs. Stack observations in $z=B\theta+Fu+e$, where $u$ is a square-summable vector of normalized nuisance coordinates, $F$ includes their imposed scales, and $R$ is a positive definite error shape. Use a *joint* deterministic budget

$$e^TR^{-1}e+\|u\|_2^2\le1.$$

Include independent linear measurements as additional rows, putting their tail responses into the **same** $F$. This is a bounded-error model, not a Gaussian confidence level. If separate bounds are desired an enclosing joint budget follows by summing their squared budgets. With $D=R+FF^T$ the minimum cost at fixed $\theta$ is $(z-B\theta)^TD^{-1}(z-B\theta)$. Indeed take $u=F^TD^{-1}(z-B\theta)$ and $e=RD^{-1}(z-B\theta)$. Orthogonality to every homogeneous perturbation proves optimality even with infinitely many coordinates.

Write $V=(B^TD^{-1}B)^{-1}$, $\hat\theta=VB^TD^{-1}z$ and $s^2=(z-B\hat\theta)^TD^{-1}(z-B\hat\theta)$. When $s^2\le1$, the **exact** interval of any contrast $l^T\theta$ is

$$ l^T\hat\theta\ \pm\ \sqrt{(1-s^2)l^TVl}. $$

Complete the square and take the displacement proportional to $Vl$ to attain both ends. Inconsistent data have $s^2>1$. For deficient rank only contrasts annihilating the kernel have finite widths, with inverses on the identifiable subspace. The largest radius over consistent observations is attained at $s=0$. In particular the two endpoints at zero data show that no nonlinear rule can reduce the worst-case absolute error, and the displayed center attains it. For $D_q$ multiply the $d_1^q$ radius by $4/5$. For down and strange include $v$ with a separate observation or prior. For example a centered bound $v_n^2/\sigma_v^2$ in the joint budget adds $\sigma_v^2$ to the squared worst radius for the $q_n-r_n$ contrast in the absence of any other $v_n$ information.

This calculation uses linear response only. It also applies with higher-order Wilson coefficients, threshold matching, correlated subtraction errors or extra observables once the corresponding rows are supplied and bounded. The explicit exponential argument and the tables use the leading-log model. We make no claim that the same numerical errors apply at NLO.

## 5. How much a wider scale range buys

Take nine geometrically spaced $Q^2$ values from 2 to either 10 or 100 in $\mathrm{GeV}^2$, one-loop running with $\Lambda=0.2$ GeV and three fixed active flavors. Thus $\tau_j=(2/9)\log[1+(j/8)\log(Q_{\max}^2/2)/\log 50]$. Keeping three flavors throughout is a sensitivity experiment. Real data crossing heavy thresholds require matching. Use $R=0.01^2I$ for normalized subtraction data. For a free high tower set

$$\sum_{n\ge5,\ {\rm odd}} (n/5)^6(q_n^2+h_n^2+r_n^2)/0.1^2$$

as its contribution to the joint budget. This tail is an explicit hypothetical regularity assumption. No suppression of the two target coefficients is assumed. In the following table $r_1=r_3=0$ except in the last row. The higher $r_n$ are allowed when the tail is enabled. The first two rows set **input** $h_1=h_3=0$ while evolving the coupled system. The next rows free them. Auxiliary rows constrain each low $h$ at scale 0.05 and supply the spin-four moment of the quark mean at scale 0.01. The last row additionally constrains each low $r$ at scale 0.02 and reports the up quark.

| Low inputs and tail | Target | Maximum 10, radii 1 and 3 | Maximum 100, radii 1 and 3 |
|---|---|---:|---:|
| Fixed input gluons, no tail | mean | 0.08144, 0.08690 | 0.04172, 0.04748 |
| Fixed input gluons, bounded tail | mean | 0.25737, 0.34085 | 0.14253, 0.25032 |
| Free gluons, no tail | mean | 221.122, 221.117 | 31.012, 31.009 |
| Free gluons, bounded tail | mean | 221.136, 221.132 | 31.070, 31.068 |
| Auxiliary information, bounded tail | mean | 0.26839, 0.36093 | 0.17841, 0.24316 |
| Auxiliary and flavor information, bounded tail | up | 0.27106, 0.36164 | 0.18006, 0.24643 |

Large values with free gluons are caused by nearly dependent columns and the lack of any size prior on the low gluons. They are worst-case design radii. No observed proton central values are postulated.

For replication, each high index adds $0.1^2(5/n)^6 X_n X_n^T$ to the data covariance shape, with nine rows of $X_n$. All entries of $X_n$ have magnitude at most one. Beyond $J=2001$ the omitted matrix is bounded in positive-semidefinite order by $0.1^2\,27\cdot5^6/(5J^5)$ times the identity using the squared Frobenius norm and integral comparison. The auxiliary rows in this table have no high response. Inversion reverses this order twice in forming $V$. The two radii computed with zero and this upper remainder bracket the infinite-tail result in exact arithmetic. The [numerics](results.csv) agree at displayed precision using 65 and 90 decimal digits. The bracket concerns truncation, with high-precision agreement as a separate numerical check.

## 6. Choosing one additional higher-spin matrix element

Consider a second design at $\mu_0=Q$. Use a quark D-term in the same combination as the normalized signal. It can be the common per-flavor D-term under flavor symmetry, the charge-weighted D-term without that assumption, or a single flavor after independently subtracting all other contributions and rescaling. In the latter case the subtraction and rescaling errors belong in the budget. Write its coefficients as $x_n$. Obtain one independent highest-polynomiality form factor in the convention $M_k=\int_{-1}^1 z^k D(z)\,dz$ for odd $k\ge3$ (spin $k+1$). This needs the highest-power coefficient in skewness, not merely a forward Mellin moment. All matrix elements must be renormalized in the same convention. The choice of a common scale makes this test insensitive to the initial gluon at Born order, whatever the mixing history. For a non-Born extraction one must subtract the hard-coefficient correction or include a bound on the residual in the normalized signal error.

Write $c_{kn}=\int z^k(1-z^2) C_n^{3/2}(z)\,dz$ on $[-1,1]$. Using $C_n^{3/2}=P'_{n+1}$ and integrating by parts,

$$c_{kn}=(k+2)I(k+1,n+1)-kI(k-1,n+1),\quad I(j,l)=\frac{2j!}{(j-l)!!(j+l+1)!!}$$

for $j\ge l$ of equal parity and zero otherwise. The integral for $I=\int z^j P_l(z)\,dz$ follows by integrating the Rodrigues formula $l$ times and evaluating the remaining beta integral. In particular $c_{kn}=0$ for $n>k$, and

$$a_k=c_{k1}=\frac{12}{(k+2)(k+4)},\qquad b_k=c_{k3}=\frac{40(k-1)}{(k+2)(k+4)(k+6)}.$$

The two coefficients coincide only at $k=4$, outside the allowed odd set. Spin four gives $M_3=(12/35)x_1+(16/63)x_3$ exactly, regardless of the tail.

Let the errors in the normalized signal and moment be $e_y,e_M$. Impose

$$ (e_y/\epsilon)^2+(e_M/\eta)^2+\sum_{n\ge5,\ {\rm odd}}(n/5)^6 x_n^2/\rho^2\le1, $$

where $\rho=0$ sets the tail to zero. Solve with central estimates

$$\widehat x_1=(M_k-b_k y)/(a_k-b_k),\qquad \widehat x_3=(a_k y-M_k)/(a_k-b_k).$$

Here the inputs to the estimators are the observed values. For $u=b_k$ for the first coefficient and $u=a_k$ for the third, the respective sharp radii are

$$
R_k(u)^2=\frac{\eta^2+u^2\epsilon^2+\rho^2\sum_{n\ge5,\ {\rm odd}}(5/n)^6(c_{kn}-u)^2}{(a_k-b_k)^2}.
$$

This follows by maximizing a linear functional over a unit ball. Each extremum is realized by the normalized vector parallel to the error functional, adjusting the two unconstrained low coefficients to leave the two measured numbers unchanged. The two signs at the same observation prove minimax optimality for arbitrary estimators. If finite polynomials alone are allowed these are sharp suprema by truncation. For the maximum of the two marginal errors one takes the larger radius. The same formula lets a reader substitute different spin-dependent noise scales. With no size constraint on the tail a single extra moment leaves an unbounded direction because $c_{kn}=0$ above $k$ while $u\ne0$.

### Exact comparison over all spins

Set $\epsilon=\eta=0.01$ at every candidate spin. The deterministic optimum over **all** odd $k\ge3$ is as follows.

| Tail scale $\rho$ | Best spin | First radius | Third radius | Next-best spin |
|---:|---:|---:|---:|---:|
| 0 | 4 | 0.11607 | 0.11893 | 10 |
| 0.01 | 4 | 0.12014 | 0.12608 | 10 |
| 0.1 | 10 | 0.18280 | 0.16303 | 12 |
| 0.5 | 12 | 0.35590 | 0.42898 | 10 |

For $k\ge103$ one has $0<b_k-a_k<40/k^2$, so either radius exceeds $0.01 k^2/40$. For $3\le k\le101$ sum the rational terms through $n=101$. The remaining sum inside the factor $\rho^2$ lies between zero and $u^2 5^6/(5\cdot101^5)$. [spin.py](spin.py) compares upper and lower squared radii with exact fractions and certifies the winner. The best spin can increase because higher-spin measurements include correlated tail contamination that partly cancels in $M_k-u y$. Choosing the lowest possible spin simply because its individual moment is tail-free can be suboptimal.

The spin comparison presumes equal attainable absolute precision across spins. It is a criterion for deciding what precision to request, not evidence that a lattice calculation can supply high-spin matrix elements at that precision. When flavor or gluon inputs are weakly constrained, the joint design in Sections 4–5 is appropriate. Neither widening the scale range nor fixing a finite collection of higher Gegenbauer coefficients alone replaces the missing control of the whole tail.
