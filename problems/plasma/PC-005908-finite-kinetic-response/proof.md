# PC-5908 · Which collisionless responses transfer with finitely many fluid coefficients?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We give an exact criterion for time-translation-invariant linear response, including an accuracy test for approximate transfer. For field-parallel electrostatic transport in a uniform magnetized plasma the criterion reduces to a condition on the velocity distribution. We construct a nonrational smooth family for which six fluid moments suffice exactly, transfer the coefficients to different wave numbers and plasma frequencies, and show why no fixed list of moments can guarantee transfer over unrestricted smooth distributions.

## Meaning of a small closure

At a given Fourier mode allow $r$ resolved or auxiliary fields, with constant-coefficient equations $\dot X=AX+Bu$, $y=CX$ for the applied input and the measured transport. Known dependence on wave number and equilibrium scales is allowed, including spatially nonlocal multipliers. Calibration fixes all coefficients before the test. Inputs are arbitrary time histories about the same equilibrium, with zero initial perturbations. Independent initial disturbances, when needed, count as extra impulse channels. The question of exact transfer is distinct from a tolerance on a specified time window.

A general test for a continuous causal kinetic impulse matrix $G(t)$ is that the linear span of the functions
$$
 s\mapsto G(s+\tau)e_j,\qquad \tau\ge0
$$
have dimension at most $r$. Necessity follows from $G(t)=Ce^{At}B$. Conversely on that span the forward shifts form a continuous finite-dimensional semigroup. Continuity follows by choosing finitely many point evaluations giving coordinates (these separate a finite-dimensional space). It is exponential: integrate shifts $S_s$ from 0 to a small $h$ to get an invertible matrix $D$ close to $hI$ relative to $h$. Then $S_tD=\int_t^{t+h}S_s ds$ is differentiable, so $S'_t=S_t S'_0$. Taking the unshifted columns for $B$ and evaluation at zero for $C$ constructs the closure. For multiple kinetic settings requiring identical coefficients after a specified normalization, the normalized responses must coincide by narrow-pulse testing and this same rank test applies. Known linear field feedback can be stripped off before testing and reattached afterward. This is the usual realization principle, included to specify what is being classified.

A falsification test needs only finitely many samples: matrices of entries $G_{ij}(s_a+\tau_b)$ (including row and column channel labels) must have rank at most $r$. For an $m\times n$ sample matrix, the $(r+1)$st singular value divided by $\sqrt{mn}$ lower bounds the maximum entry error of any such approximation, by restricting to the first $r+1$ right singular vectors and taking a unit vector killed by the approximating matrix. For a scalar output and independent inputs of sup norm at most one, the **exact** worst-case output error up to time $T$ is the sum of the $L^1[0,T]$ kernel errors of the channels, by choosing the reversed signs (complex conjugate phases in Fourier coordinates) at final time. These tests specify a valid scale window without assuming a short memory.

## An equilibrium shape criterion

Consider a homogeneous magnetized collisionless plasma, immobile neutralizing ions, gyrotropic equilibrium and perturbations depending only on distance along the uniform field. Integrate out perpendicular velocity. In this geometry the gyromotion term integrates to zero and the parallel electric field acts only on parallel velocity. For a Fourier mode $k\ne0$, normalized equilibrium marginal $f$ and perturbation $g$,
$$
 (\partial_t+ikv)g=-a(t) f'(v), \qquad
 a=a_{\rm ext}+\alpha n,\quad \alpha=\omega_p^2/(ik),\qquad
 M_j=\int v^jg\,dv,\quad n=M_0 .
$$
The sign follows from Poisson's equation since the charge enters twice. Assume a real nonnegative unit-mass $C^1$ marginal vanishing at infinity, with $f'$ integrable and the moments used below absolutely finite. The calculation concerns forced linear transport with the plasma's **self-consistent** longitudinal field. It also describes the open response when total acceleration is prescribed.

**Theorem.** A finite constant-coefficient fluid realization reproducing parallel density and momentum for every forcing exists exactly when $f'$ is a rational function of velocity with no real poles, after cancellation. The minimum number of fields equals the sum of pole orders of $f'$ in one open half-plane. The coefficients obtained from the open impulse at a single nonzero wave number transfer to all other wave numbers by time scaling and to arbitrary plasma frequencies by the displayed feedback. All finite polynomial moments for which $v^j f'$ is integrable are available as additional outputs without increasing dimension.

**Proof.** The open impulse kernel from acceleration to density is
$$
 K_0(k,t)=-\widehat {f'}(kt)=-ikt\,\widehat f(kt),\quad
 \widehat f(s)=\int e^{-isv}f(v)\,dv .
$$
The other open kernels are $K_j=(-ik)^{-j}\partial_t^j K_0$. Continuity gives $\dot n=-ikM_1$. With Laplace transforms denoted by a tilde, the closed kernel is $\widetilde K_0/(1-\alpha\widetilde K_0)$. This feedback preserves finite realizability and minimum dimension in both directions since one can add or subtract the same instantaneous output feedback in the state equations. In particular the statement does not require stability of every feedback gain on infinite times.

For $k>0$, a rational integrable $f'$ gives a sum of exponential polynomials by closing the Fourier contour in the lower half-plane. A pole $z$ of order $m$ contributes $e^{-ikzt}$ times a polynomial of exact degree $m-1$, by the nonzero top Laurent coefficient. Integrability gives decay at least quadratic at infinity. Differentiation preserves the span. These functions require exactly the sum of the orders: the Laplace transform has those poles with those multiplicities so any state resolvent needs a denominator of at least that degree. The corresponding Jordan chains give attainment. Negative $k$ gives conjugate kernels.

Conversely a finite realization gives a finite exponential polynomial $\widehat {f'}(s)$ for $s>0$. Its exponents must have strictly negative real parts since it tends to zero by the Riemann–Lebesgue lemma. Indeed a nonzero leading group after division by the largest exponential rate and polynomial power is a trigonometric sum of strictly positive mean square. Reality determines negative $s$ by conjugation. Fourier inversion of each half-line monomial uses $\int_0^\infty s^j e^{-(c-iv)s}ds=j!/(c-iv)^{j+1}$ for $\Re c>0$, so $f'$ is rational with off-real poles. This proves both directions. The open density response at one $k$ determines the whole marginal by the same inversion. Thus after stripping known field feedback **distinct normalized marginals cannot share an exact all-history closure**, even with arbitrarily many common low moments. For density plus momentum one uses the same poles since $K_0(0)=0$. For other outputs one differentiates the impulse function before convolving. This completes the proof.

## A six-moment transfer example

Take the equilibrium obtained by uniformly shifting a broadened distribution,
$$
 L(v)=\frac8{3\pi(1+v^2)^3},\qquad f(v)=\tfrac12\int_{-1}^1 L(v-u)\,du .
$$
Here $f'=(L(v+1)-L(v-1))/2$ is rational, but $f$ includes arctangents. Two poles of order three occur in each half-plane. Polynomial moments of $f$ through order four exist. Symmetry and elementary integration with $v=\tan\theta$ give $\int L=1$, $\int v^2 L=1/3$, $\int v^4 L=1$. Thus the equilibrium second and fourth moments are $2/3$ and $28/15$. The Fourier transform of $L$ is $(1+|s|+s^2/3)e^{-|s|}$, obtained by differentiating twice with respect to $a^2$ in the transform $\pi e^{-a|s|}/a$ of $(a^2+v^2)^{-1}$ at $a=1$, with the normalization above. Therefore
$$
 K_0(k,t)=-i\sin(kt)(1+|k|t+k^2t^2/3)e^{-|k|t}.
$$
Calibration at $k=1$ gives roots $-1\pm i$ of multiplicity three. At new $k$ set
$$
 \sum_{j=0}^6 d_j z^j=((z+|k|)^2+k^2)^3.
$$
The closed fluid equations, with **no new fit**, are
$$
 \dot M_j=c_j a-ik M_{j+1}\ (j<5),\qquad
 \dot M_5=c_5 a-\sum_{j=0}^5 d_j(-ik)^{j-5} M_j,\quad
 (c_0,\ldots,c_5)=(0,1,0,2,0,28/3).
$$
Indeed the kernels satisfy the monic sixth-order equation for positive time, and $K_j(0)=-\int v^jf'=c_j$. This avoids imposing a fictitious finite sixth absolute moment. The parallel momentum and linearized parallel heat flux in unit particle mass are $M_1$ and $(M_3-2M_1)/2$, respectively, the latter from centering the cubic moment at the moving mean. Spatial nonlocality enters through $|k|$. The model makes no claim of a scalar local viscosity.

The verifier compares these six coupled equations in Laplace space with an independent kinetic calculation integrating the two shifted third-order poles by residues. It varies $k$, the field feedback and the Laplace frequency. The identities above extend the checks to all time histories. For a velocity rescaling $f(v)\mapsto f(v/v_*)/v_*$ the open kernel is $K_0(kv_*,t)/v_*$, supplying temperature transfer within that shape family.

## When low moments fail, and a controlled use of an approximation

A Maxwellian derivative is not rational, ruling out **every** finite exact linear time-local closure of this kind. More strongly, for any fixed $m$ choose a nonzero compactly supported smooth bump $b$ and perturb a Maxwellian by $\pm\delta b^{(m+1)}$. For small positive $\delta$ these are nonnegative and have the same moments through order $m$ by integration by parts. Their impulse responses differ by Fourier uniqueness, hence so do their self-consistent responses and their momenta by continuity. Even a deterministic nonlinear prescription supplied only those equilibrium moments and the same forcing cannot be exact for both.

For approximate prediction in an open channel the uncertainty under a shape change is at most $T\|v^j(f'-f_{\rm fit}')\|_1$ in the scalar kernel test. For feedback, let $K,\bar K$ denote the two open density kernels and suppose $|\alpha|\max(\|K\|_1,\|\bar K\|_1)\le q<1$ on $[0,T]$. The closed density error in kernel norm is bounded by $\|K-\bar K\|_1/(1-q)^2$, by factoring the difference with the two Volterra inverses, each bounded by its geometric series. Other outputs follow by convolving their open kernels with the acceleration response. This is a sufficient scale condition, while the direct kernel error test is necessary and sufficient for the stated input norm.

These are cross-calculation criteria for linear transport and exact kinetic tests, with the distribution classification specific to parallel electrostatic response. Turbulent, nonstationary or nonlinear regimes and unrelated initial perturbations are not classified by the rational derivative test.

## Nonlinear transfer with a local moment state

The previous rationality test allows linear auxiliary fields and spatially nonlocal operators. There is a different sharp restriction for **nonlinear** transfer with a local moment state. We include an observability step because exact prediction of bulk moments need not, by definition, imply prediction of the distribution.

Use the periodic parallel Vlasov equation
$$
 \partial_t F+v\partial_x F+a(t,x)\partial_v F=0,
$$
with the field from density by Poisson (subtract the spatial mean) plus arbitrary applied longitudinal acceleration. Equivalently prescribe the total acceleration. The equivalence for prediction tests follows by computing the self-field of one experiment and subtracting it from the desired forcing. Any other experiment having identical density under that applied force sees the same total acceleration.

Fix an open chart of first $r$ raw moments $m_0,\ldots,m_{r-1}$, $r\ge2$. Preparations are $F(x,v)=P(m(x),v)$ for arbitrary smooth profiles in the chart. Assume nonnegative ordinary integrable velocity densities, with locally uniform exponential velocity moment, and a local lift $P$ continuously differentiable into distributions with those moments (the differential of taking the first $r$ moments of the lift is the identity). Include compactly supported step profiles among these distributionally differentiable lifts. Assume short-time characteristic solutions and sufficiently regular moments to restart with the updated profiles in the chart. Tests allow piecewise smooth controls, including the force cancellation just described. A transferable closure here uses **only** these $r$ moment fields as a deterministic time-homogeneous restart state, with exact predictions for every preparation and every such control on short intervals. No assumption is made that the closure evolves $P$.

**Nonlinear criterion.** At each state of local constant jump count, exact transfer forces a waterbag with precisely $r$ distinct moving velocity edges and locally fixed jump heights. Such states form an open dense subset in any exactly transferable chart. Conversely every regular fixed-height $r$-edge chart gives exact transfer up to the first fold, edge collision or chart exit. Thus on regular charts this is an equivalence. In particular no open smooth positive thermal profile family of this kind works, even allowing nonlinear evolution of the retained moments.

**Observability.** Compare a short-time evolved distribution with the fresh lift of its current moments. For every common future forcing their densities must agree by the restart property. Choose zero total acceleration. For their difference $D$ at restart, Fourier transformation in space and velocity gives $\widehat D(k,kt)=0$ on a short interval $t>0$ for every spatial integer $k$. For $k\ne0$ the exponential moment gives holomorphy in a strip in the velocity frequency, hence the entire $k$th component vanishes by uniqueness. The remaining difference is spatially uniform, $d(v)$. Apply a short total acceleration $\sin x$ and then zero, varying the switch time. The same free observation forces the difference at each switch to be spatially uniform. Differentiating at zero switch time gives $-\sin(x)d'(v)$ spatially uniform as a distribution. Thus $d'=0$, and integrability forces $d=0$. Exponential tails persist for these tests since bounded acceleration shifts velocities by bounded amounts. This proves that moment-only prediction under these controls actually forces invariance of the lift.

**Tangency.** Put $W=\operatorname{span}\{P_{m_j}\}$ at a given state. Its dimension is $r$ by the moment hypothesis. Differentiating the now-proved invariance at the initial time, with arbitrary local gradients of the moment profile and arbitrary acceleration value, gives
$$
 vW\subset W,\qquad \partial_vP\in W .
$$
Let $p$ be the characteristic polynomial of multiplication by $v$ on $W$. Cayley–Hamilton gives $p(v)w=0$ for every $w\in W$, so every such distribution is supported on the real roots of $p$ (divide a test by $p$ away from them). In particular $P$ is constant on complementary intervals, zero on unbounded ones by integrability, and has at most $r$ jumps. Delta beams are excluded by the ordinary-density hypothesis.

The number of nonzero jumps is lower semicontinuous: disjoint test neighborhoods detecting each mass of $\partial_vP$ continue to detect it nearby. As the count is bounded and integer valued, every open set contains an open subset of constant count by taking a state of maximal count there. On a constant-count neighborhood of a state with $s$ jumps, shrink it so each of $s$ disjoint small intervals contains exactly one jump, with no others. The jump sizes and positions are $C^1$ in the moment coordinates, by testing $\partial_vP$ against local cutoffs equal to one near the jumps, and against $v$ times those cutoffs. No plateau height can vary to first order, since that would give some $P_{m_j}$ a nonzero constant value on an open velocity interval, contradicting its finite support. Therefore jump heights are locally constant. The tangent directions now consist of at most $s$ edge delta functions. Hence $s\ge r$ and so $s=r$.

**Sufficiency and coefficients.** Write the fixed jumps as $c_i\ne0$ with $\sum c_i=0$, ordered edges as $V_i$, and $P=\sum_i c_i {\bf1}_{v>V_i}$. Direct integration gives
$$
 m_j=-\frac1{j+1}\sum_i c_i V_i^{j+1}.
$$
The first $r$ moments have Jacobian $(-c_i V_i^j)_{j,i}$, a nonsingular scaled Vandermonde matrix. They determine the edges locally. Evolve
$\partial_t V_i+V_i\partial_x V_i=a$
with Poisson feedback and the applied force. Substitution into the distributional kinetic equation gives zero at every edge. These are exact moment equations in the chart and predict all polynomial transport moments. Only the fixed jump heights are needed across preparations. This nonlinear result explains why linear response transfer for the smooth six-moment example does not extend to arbitrary nonlinear preparations with that same state.

The observability argument needs the permitted resets, variable controls and exponential tails. The class excludes singular velocity distributions and hidden fields. For example a cold stream represented by a delta function falls outside this classification.
