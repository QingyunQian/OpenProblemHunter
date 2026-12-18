# The onset rate is a response-weighted history of stretch

Consider a fixed-flux channel or pipe. Here is a dilute-response prediction from Newtonian flow data with explicit conditions on its applicability. It distinguishes a stretching instability, a change in sign of friction response, and a detectable change. They need not coincide.

Use density one, fixed total zero-shear kinematic viscosity $\nu$, polymer fraction $\epsilon=\nu_p/\nu\ll1$, no slip, and a statistically stationary turbulent reference. Take a rheologically matched constant-viscosity solution first (Oldroyd B). At fixed Reynolds number the added stress divided by $\epsilon$ at zero loading is
$$S_\lambda=\nu[(C-I)/\lambda-2D],\qquad D=(\nabla u+\nabla u^t)/2.$$
The subtraction is essential. For a different matched shear law subtract its actual first viscosity variation instead. The conformation solves the upper-convected equation with relaxation $-(C-I)/\lambda$. On a Newtonian trajectory let $F(t,t-s)$ carry a material line from time $t-s$ to $t$. Variation of constants gives
$$ C(t)=\int_0^\infty e^{-s/\lambda} F F^t\,ds/\lambda.$$
Require decay of the initial term and integrable moments in the response below. In particular if $\langle\|F\|^2\rangle\le K e^{\gamma_2 s}$ the mean is controlled for $\lambda\gamma_2<1$. Persistent constant extension at rate $e$ has stretching eigenvalue $1/(1-2e\lambda)$ when stable. Rigid rotation of arbitrary vorticity gives $C=I$. Superposing rotation on strain changes the material axes. Neither wall shear nor rms vorticity alone determines this history.

## Which motions change friction?

For a finite observation window and fixed initial state, solve the Newtonian tangent equation
$$\partial_t v+u\cdot\nabla v+v\cdot\nabla u=-\nabla p'+\nu\Delta v+\nabla\cdot S_\lambda+g(t)e_x,\quad \nabla\cdot v=0,\quad \int v_x=0.$$
Use no slip and $v(0)=0$; the scalar $g$ is the derivative of the required mean pressure gradient. The equations follow by differentiation because the polymer stress already has the factor $\epsilon$. Wall force is proportional to pressure gradient by the section momentum balance. Denote the resulting linear map from a prescribed stress to minus mean $g$ divided by the Newtonian gradient by $\mathcal L$. Average over initial records. For steady-state use require differentiable statistical response with this finite-time derivative converging after ensemble averaging. Alternatively use a finite, common laboratory protocol. No infinite chaotic tangent trajectory is required as an assumption about all Reynolds numbers.

Then fractional drag reduction is $\epsilon R+O(\epsilon^2)$ with
$$R=\mathcal L(S_\lambda)=\nu\int_0^\infty e^{-s/\lambda}\mathcal L(FF^t-I)ds/\lambda^2-2\nu\mathcal L(D).$$
The integral follows by linearity under absolute convergence. In particular the signed contribution of any motion class is obtained by inserting a Newtonian mask into both stresses before taking the divergence (use a smooth partition of unity). Eigenvectors of $FF^t$ give the stretched directions. Sorting the resulting signed contributions by age, buffer distance and event type identifies the rate-setting motions, including cancellation and redistribution of Reynolds stress. A vortex is relevant through its stretching surroundings and momentum response. A high strain far from the friction-sensitive region may have little weight. This prescription needs only Newtonian trajectories and a linear forced problem.

## Reduction to one number and failure tests

If the full dimensionless history $\nu\tau\mathcal L(FF^t-I)$ plotted against $s/\tau$ and $\nu\mathcal L(D)$ collapse across Reynolds numbers or geometries, $R$ is the same function of $\lambda/\tau$ by substitution. This specifies a checkable similarity condition, including when an inverse buffer-vorticity time works as a proxy. At a simple zero $W_c$ with positive slope the ideal sign onset is then common. For detection threshold $\delta>0$, the leading threshold solves $R(W)=\delta/\epsilon$, giving
$$W_{\rm det}=W_c+\delta/(\epsilon R'(W_c))+O((\delta/\epsilon)^2+\epsilon)$$
for small $\delta/\epsilon$ and regular response. Otherwise there may be no detectable onset. Even identical flow statistics at the same Reynolds number cannot remove this concentration dependence. A bounded response remainder $K\epsilon^2$ brackets the crossing by replacing $\delta$ with $\delta\pm K\epsilon^2$.

With FENE-P replace $C-I$ in the force and relaxation by $fC-I$, $f=(L^2-3)/(L^2-\mathrm{tr}C)$. Compute the passive trajectory equation before the same tangent test. The Hookean approximation requires negligible extension fraction in the **weighted events**, with stable response to the stress change. Near maximum extension or beyond Hookean moment convergence the extra parameter cannot generally be removed. Thus no universal Reynolds-number boundary follows from dilution alone. Different pressure geometry, loss of similarity, shear thinning and finite feedback require separate responses.

The check verifies the distinction between extension and rotation at equal gradient norm, and the detection shift for a specified smooth response.
