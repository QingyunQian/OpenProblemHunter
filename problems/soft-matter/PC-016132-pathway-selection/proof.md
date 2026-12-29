# An exact pathway correction to elastic shoving

## 1. Separating lower-path selection from the net correction

Write $x=G_\infty/(k_BT)$, and hold the microscopic time $\tau_0$ fixed. An elementary barrier $G_\infty v_e$ gives a rate proportional to $\exp(-xv_e)$ when its prefactor is constant. This supplies a **local** rule. The way these rates combine depends on network topology, occupancies and the relaxation observable. Here is a computable correction and a proof that even its sign relative to a constant shoving volume cannot be universal.

Take a connected finite network of metastable configurations, with an edge for each reversible local rearrangement. First isolate the pathway effect by keeping equilibrium probabilities $\pi_i>0$ fixed and assuming
$$
 c_e=\pi_i k_{ij}=\pi_j k_{ji}=c_e^0 e^{-xv_e},\qquad R_e=1/c_e .
$$
Rates use the fixed time unit. Use a structural observable $g$ with equilibrium mean zero and variance one and take $\tau$ to be its integrated normalized equilibrium autocorrelation time. Section 4 gives the prescription for a decay-time definition and changing occupancies. Let $B$ be the vertex-edge incidence matrix with arbitrary edge orientations, $b_i=\pi_i g_i$. Define a signed edge flow $j(x)$ by
$$
 \tau(x)=\min_{Bj=b}\sum_e R_e j_e^2,\qquad
 w_e=\frac{R_e j_e^2}{\tau}. \tag{1}
$$
Indeed the generator is $-\operatorname{diag}(\pi)^{-1}B R^{-1} B^t$. Integrating its semigroup on mean-zero functions gives the Poisson equation $B R^{-1}B^t\phi=b$ and $\tau=b^t\phi$. Then $j=R^{-1}B^t\phi$ is feasible and orthogonal in the $R$ inner product to every circulation $\ker B$, proving (1). Thus the weights are observable-dependent dissipation fractions. Raw counts of jumps alone do not supply them.

A direct comparison at a reference $x_*$ follows by keeping the old flow. Orthogonality at $x$ gives
$$
 \frac{\tau(x)}{\tau(x_*)}
 =\sum_e w_e(x_*) e^{(x-x_*)v_e}
 -\frac{\|j(x_*)-j(x)\|_{R(x)}^2}{\tau(x_*)}. \tag{2}
$$
The subtracted term is the gain from rerouting at the new temperature and is never negative. The first term includes the cost of continuing to use expensive barriers.

## 2. Exact correction from local statistics

Put $L(x)=\log(\tau(x)/\tau_0)$ and let $\mathcal P_x$ be orthogonal projection onto $\ker B$ in the $R(x)$ inner product. With $vj$ denoting componentwise multiplication,
$$
 L'=\mu=\sum_e w_e v_e,\qquad
 L''=\operatorname{Var}_w(v)-
 \frac{2\|\mathcal P_x(vj)\|_R^2}{\tau}. \tag{3}
$$
To prove this, differentiate $Bj=b$ to obtain $j'\in\ker B$. Differentiation of $\langle j,h\rangle_R=0$ for any fixed circulation $h$ gives $j'=-\mathcal P_x(vj)$. In $\tau'$ the derivative of the minimizing flow drops out. Another differentiation yields the negative squared projection in (3), and taking the logarithm subtracts $\mu^2$. All quantities are smooth by invertibility of the reduced weighted Laplacian.

For **any** chosen $V_c$ the desired correction is exactly
$$
 E-G_\infty V_c
 =k_BT\left[L(x_*)-x_*V_c+(x-x_*)(\mu(x_*)-V_c)
 +\int_{x_*}^x (x-u)L''(u)\,du\right]. \tag{4}
$$
The first two terms in brackets are reference and slope mismatches. Keeping them avoids fitting away a prefactor effect. With the normalization $\tau(0)=\tau_0$, $V_c=\mu(0)$, only the integral remains. Equations (1)–(4) require transition rates, barrier volumes, occupancies and a specified structural observable. There is no residual fit to cold relaxation times.

The rerouting norm divided by $\tau$ is at most $\operatorname{Var}_w(v)$ because $\mathcal P_xj=0$. On a tree it vanishes. Two unequal barriers in series between source and sink then give *positive* curvature. For parallel routes each with a single edge, $\tau$ is proportional to $1/\sum_e c_e$ and $L''=-\operatorname{Var}_w(v)$. Both signs therefore occur under the same microscopic scaling. Even a network with some genuine rerouting can have positive curvature, by adding a sufficiently weak parallel bypass to the series example on a finite temperature interval. This follows from continuity of the reduced Laplacian inverse at zero bypass conductance. Neither a shift toward cheaper sequences nor the common rescaling assumption alone fixes the full departure from shoving.

## 3. A held-out model test

The verifier uses four equally probable basins, the five undirected edges $01,13,02,23,12$, volumes $(.30,.41,1.15,1.20,.63)$ and zero-$x$ rates proportional to $(.15,.15,1,1,.3)$. The common multiplier sets $\tau(0)=\tau_0=1$ for $g=\sqrt2(1,0,0,-1)$. Set $k_B=1$. The derivative volume falls from 1.06804 to 0.53176 between $x=0$ and 4. At $x=2$, the variance and twice the rerouting cost in (3) are 0.16598 and 0.32789. The script checks both derivatives independently by finite differences.

For prediction, estimate outgoing rates from counts divided by residence times at $x=.5,1.5$ using independent exponential holding records. Infer the edge volumes from the log-rate differences. At three other temperatures, measure a synthetic fast harmonic cage modulus from the variance $T/G_\infty$ of its unit-volume strain. Use that modulus and the inferred rates in (1). For the held-out target, sample independent equilibrium pairs at successive lags from the original process and integrate their empirical correlation. This tests the inference chain against independently sampled data in a known model. It is not evidence for a particular liquid.

| $T$ | measured $G_\infty$ | predicted $E$ | held-out $E$ | $G_\infty\mu(0)$ |
|---:|---:|---:|---:|---:|
| .80 | 1.5990 | 1.5340 | 1.5409 | 1.7078 |
| .65 | 1.9498 | 1.7282 | 1.7276 | 2.0825 |
| .55 | 2.2000 | 1.7889 | 1.7931 | 2.3497 |

## 4. When the experimental observable differs

For a decay criterion such as $C(t)=e^{-1}$, propagate the same fitted generator and solve for the crossing of the normalized correlation instead of integrating it. For changing occupancies or directed barriers the general finite-horizon prescription is to reweight trajectories, including waiting times. With reference rates $k^*$ and initial equilibrium distribution $\pi^*$ of common support, the likelihood ratio through time $t$ is
$$
 W_t=\frac{\pi_x(i_0)}{\pi^*(i_0)}
 \prod_{\text{jumps }i\to j}\frac{k_{ij}(x)}{k_{ij}^*}
 \exp\left[-\sum_i t_i\left(\sum_j k_{ij}(x)-\sum_j k_{ij}^*\right)\right],
$$
where $t_i$ is total residence time including the final censored interval and the sums use outgoing off-diagonal rates. Multiplying the exponential holding and jump densities proves the formula directly. The expectation of $W_t g_x(i_0)g_x(i_t)$ at reference conditions gives the target correlation with $g_x$ standardized under $\pi_x$. With any consistent relaxation definition the resulting correction is $k_BT\log[\tau_\alpha/(\tau_0e^{xV_c})]$. The sign decomposition (3) assumes the fixed-source setting of Section 1.

A material test should extract transitions and residence times from independent trajectories, check exponential waiting and the common-slope-in-$x$ hypothesis for **each** local log rate, test detailed balance and coverage of alternate routes, then use measured plateau moduli at withheld temperatures. Compare predicted and measured log relaxation with the same observable, prefactor and crossing or integration rule. Bootstrap whole trajectories and propagate modulus uncertainty. A changing state space, missing rare paths or shifts in attempt rates and occupancies require extra information. Relaxation and modulus curves alone cannot identify a rerouting term.
