# A conditional friction diagnostic from stretch histories

**Partial result.** What this submission adds beyond the known pre-threshold divergence of Hookean polymer moments (E. Balkovsky, A. Fouxon, and V. Lebedev, *Phys. Rev. Lett.* 84, 4765 (2000)) is: (i) expressing the matched-zero-shear-viscosity fixed-flux tangent friction response as a signed Lagrangian stretch-history integral $R = \mathcal{L}(S_\lambda)$ with masked motion-class attribution and a checkable single-timescale collapse test, (ii) separating the ideal sign onset $W_c$ from the concentration-dependent detection threshold $W_{\det} = W_c + \delta/(\epsilon R'(W_c)) + O((\delta/\epsilon)^2 + \epsilon)$, and (iii) giving a finite-age truncation error bound $b_T$ and conditional root bracket strictly inside the integrable-history domain. The block-strain example below explicitly illustrates Balkovsky, Fouxon, and Lebedev's power-tail moment-divergence effect within this history integral rather than claiming it as a new result.

Consider a fixed-flux channel or pipe. Here is a proposed dilute-response test for Newtonian flow data with explicit conditions on its applicability. It distinguishes a stretching instability, a change in sign of friction response, and a detectable change. They need not coincide.

Use density one, fixed total zero-shear kinematic viscosity $\nu$, polymer fraction $\epsilon=\nu_p/\nu\ll1$, no slip, and a statistically stationary turbulent reference. Take a rheologically matched constant-viscosity solution first (Oldroyd B). At fixed Reynolds number the added stress divided by $\epsilon$ at zero loading is
$$S_\lambda=\nu[(C-I)/\lambda-2D],\qquad D=(\nabla u+\nabla u^t)/2.$$
The subtraction is essential. For a different matched shear law subtract its actual first viscosity variation instead. The conformation solves the upper-convected equation with relaxation $-(C-I)/\lambda$. On a Newtonian trajectory let $F(t,t-s)$ carry a material line from time $t-s$ to $t$. Variation of constants gives
$$ C(t)=\int_0^\infty e^{-s/\lambda} F F^t\,ds/\lambda.$$
Require decay of the initial term and integrable moments in the response below. In particular if $\langle\|F\|^2\rangle\le K e^{\gamma_2 s}$ the mean is controlled for $\lambda\gamma_2<1$. Persistent constant extension at rate $e$ has stretching eigenvalue $1/(1-2e\lambda)$ when stable. Rigid rotation of arbitrary vorticity gives $C=I$. Superposing rotation on strain changes the material axes. Neither wall shear nor rms vorticity alone determines this history.

## Which motions change friction?

For a finite observation window and fixed initial state, solve the Newtonian tangent equation
$$\partial_t v+u\cdot\nabla v+v\cdot\nabla u=-\nabla p'+\nu\Delta v+\nabla\cdot S_\lambda+g(t)e_x,\quad \nabla\cdot v=0,\quad \int v_x=0.$$
Use no slip and $v(0)=0$; the scalar $g$ is the derivative of the required mean pressure gradient. The equations follow by differentiation because the polymer stress already has the factor $\epsilon$. Wall force is proportional to pressure gradient by the section momentum balance. Denote the resulting linear map from a prescribed stress to minus mean $g$ divided by the Newtonian gradient by $\mathcal L$. Average over initial records. For steady-state use require differentiable statistical response with this finite-time derivative converging after ensemble averaging. Alternatively use a finite, common laboratory protocol. No infinite chaotic tangent trajectory is required as an assumption about all Reynolds numbers.

Assuming a bounded second variation as well, fractional drag reduction is $\epsilon R+O(\epsilon^2)$ with
$$R=\mathcal L(S_\lambda)=\nu\int_0^\infty e^{-s/\lambda}\mathcal L(FF^t-I)ds/\lambda^2-2\nu\mathcal L(D).$$
The integral follows by linearity under absolute convergence. In particular the signed contribution of any motion class is obtained by inserting a Newtonian mask into both stresses before taking the divergence (use a smooth partition of unity). Eigenvectors of $FF^t$ give the stretched directions. Sorting the resulting signed contributions by age, buffer distance and event type would test which motions contribute under the chosen partition, including cancellation and redistribution of Reynolds stress. A vortex is relevant through its stretching surroundings and momentum response. A high strain far from the friction-sensitive region may have little weight. This prescription needs only Newtonian trajectories and a linear forced problem.

## Reduction to one number and failure tests

If the full dimensionless history $\nu\tau\mathcal L(FF^t-I)$ plotted against $s/\tau$ and $\nu\mathcal L(D)$ collapse across Reynolds numbers or geometries, $R$ is the same function of $\lambda/\tau$ by substitution. This specifies a checkable similarity condition, including when an inverse buffer-vorticity time works as a proxy. If a simple first zero $W_c$ with positive slope lies strictly within a uniform domain of convergence and smooth response, the ideal sign onset is common there. For detection threshold $\delta>0$, the leading threshold solves $R(W)=\delta/\epsilon$, giving
$$W_{\rm det}=W_c+\delta/(\epsilon R'(W_c))+O((\delta/\epsilon)^2+\epsilon)$$
for small $\delta/\epsilon$ and regular response. Otherwise there may be no detectable onset. Even identical flow statistics at the same Reynolds number cannot remove this concentration dependence. A bounded response remainder $K\epsilon^2$ brackets the crossing by replacing $\delta$ with $\delta\pm K\epsilon^2$.

With FENE-P replace $C-I$ in the force and relaxation by $fC-I$, $f=(L^2-3)/(L^2-\mathrm{tr}C)$. Compute the passive trajectory equation before the same tangent test. The Hookean approximation requires negligible extension fraction in the **weighted events**, with stable response to the stress change. Near maximum extension or beyond Hookean moment convergence the extra parameter cannot generally be removed. Thus no universal Reynolds-number boundary follows from dilution alone. Different pressure geometry, loss of similarity, shear thinning and finite feedback require separate responses.

The check verifies the distinction between extension and rotation at equal gradient norm, and the detection shift for a specified smooth response.

## A failure before typical coil stretch (illustration of Balkovsky–Fouxon–Lebedev 2000)

E. Balkovsky, A. Fouxon, and V. Lebedev, *Turbulent Dynamics of Polymer Solutions*, *Phys. Rev. Lett.* 84, 4765–4768 (2000) (DOI: 10.1103/PhysRevLett.84.4765), established that below the coil-stretch transition the polymer extension PDF exhibits a power tail $R^{-\alpha-1}$ with $\alpha \to 0$ at the transition, so Hookean moments diverge strictly before the typical coil-stretch threshold. The block-strain example below is an explicit elementary illustration of that known mechanism inside our history-integral domain, not a new result.

If the almost-sure line growth rate is $\chi$ then, for any $\eta>0$, $\|F(s)\|\ge e^{(\chi-\eta)s}$ with probability tending to one. This forces the second moment growth exponent to be at least $2\chi$. No Hookean mean convergence guarantee based on the strict inequality extends to $2\lambda\chi=1$. Equality at a general exponent needs a separate tail analysis.

Consider unit-duration blocks of incompressible planar strain $\mathrm{diag}(a,-a,0)$ with independent $a=0,1$ of equal probability, randomizing the clock phase for stationarity. The typical exponent is $1/2$. For integer numbers of complete blocks the mean squared elongation is $[(1+e^2)/2]^n$. A partial block changes this estimate by bounded positive factors. Integration over the age gives a geometric series with ratio $e^{-1/\lambda}(1+e^2)/2$, so the mean diverges already at $\lambda=1/\log((1+e^2)/2)<1$. At $\lambda=0.8$ the typical line is below threshold while the mean conformation diverges. This is a local gradient model, without a wall-friction prediction.

## When finite records could certify a crossing

Suppose $|\mathcal L(FF^t-I)|\le C e^{\gamma s}$ independently of record length and the retained stress term is otherwise evaluated exactly. Truncation at age $T$ incurs
$$|R-R_T|\le b_T=\nu C e^{-(1/\lambda-\gamma)T}/[\lambda^2(1/\lambda-\gamma)]$$
when $\lambda\gamma<1$. A negative value of $\epsilon R_T-\delta$ at one endpoint and a positive value at the next, each exceeding $\epsilon b_T+K\epsilon^2$ in absolute value, bracket at least one detection crossing by continuity. To identify the first one further monotonicity or earlier exclusions are needed. Neither this bound nor the synthetic detection example in the script verifies such a bracket in turbulence.
