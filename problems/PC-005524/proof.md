# Frequency and local stress in performance bounds, with a tight inverse-stiffness certificate

## General finite-element containment

Maximize $z^TQz$ (negate $Q$ for minimization) with real affine $A(\theta)z=b$, affine stiffness and mass, $\ell\le\theta_i\le u$, positive mass, and fixed supports. The stiffness after support elimination is positive definite on the design box. An example of $A$ is static stiffness. In a frequency-domain forced response split real and imaginary parts first. The **free** undamped frequency test uses the symmetric free matrices, not the loaded dynamic matrix. For a required circular frequency $\omega_0$ impose
$$
 K(\theta)-\omega_0^2 M(\theta)\succeq0 .
$$
This follows by congruence with $M^{-1/2}$ and covers multiple lowest eigenvalues.

Here is one explicit semidefinite extension of the [performance-bound approach](https://arxiv.org/abs/2410.20375). Form a moment matrix $X$ for $(1,\theta,z)$, impose $X\succeq0$, $X_{00}=1$, and denote substitution of entries for monomials by $L$. Use $L(Az-b)=0$, the frequency LMI on $L(\theta)$, the box and $L[(\theta_i-\ell)(u-\theta_i)]\ge0$. Bound the objective by maximizing $\mathrm{tr}(QX_{zz})$. For an element with affine constitutive interpolation, each Voigt component of its stress $\sigma_e=C_e(\theta)B_e z$ is of degree at most two. With $V$ the map taking a tensor to $\sqrt{3/2}$ times its deviator in Frobenius coordinates, impose
$$
 \|V L(\sigma_e)\|_2\le s_e .
$$
This second-order cone has a standard arrow LMI with diagonal blocks $s_e$ and $s_e I$. Include every required evaluation point. A stronger order-two moment matrix on monomials through degree two permits $L(\|V\sigma_e\|^2)\le s_e^2$, shared moments for identical products and equilibrium multiplied by monomials of degree at most two. For a uniformly coercive static problem $K\succeq\alpha I$, include $\mathrm{tr}(X_{zz})\le\|b\|^2/\alpha^2$ to prevent free second moments from making a bound infinite. At resonance such a displacement cap cannot simply be assumed.

Each physical solution gives its monomial outer product and satisfies every constraint with true stresses. Thus the objective bounds are one-sided even if a relaxed stress arising by cancellation has no physical interpretation. Higher-degree interpolations require lifting all occurring monomials. Stress in a zero-density void is avoided here by a positive floor.

## Reproducible mesh family

Take a unit axial member of unit modulus with $n$ equal elements, clamped left, unit end force, free axial nodal displacements $z_1,\ldots,z_n$. The section fraction is $\theta_i\in[1/4,1]$. With $D$ the backward difference including $z_0=0$,
$$
 K=n D^T\operatorname{diag}(\theta)D,\qquad
 M={1\over4n}\operatorname{diag}(4+\theta_i).
$$
This is a right-node lumping rule with a fixed distributed payload and a design-dependent structural mass. Maximize $z_n^2$. Equilibrium gives unit axial internal force throughout, strain $1/\theta_i$ and tensile material stress $1/\theta_i$. Uniaxial von Mises equals its absolute value. Thus a local limit of 2 replaces the lower bound by $\ell=1/2$. The frequency case requires $\omega_1^2\ge4/3$. Test each separately and together. In the stress-only case the objective maximum is exactly 4, achieved at the lower box. Without either constraint it is 16.

## Two bounds and how to check them

**First relaxation.** Minimize mean area under the box and frequency LMI. The secant $1/\theta\le1+(1-\theta)/\ell$ bounds displacement, then square the positive upper endpoint. The first output block brackets this min-mean SDP. For any $y_0=0$, set $d=3n^2$ and subtract the nonnegative quadratic form of the scaled frequency matrix divided by $d$ from $\sum_i\theta_i$. This gives the lower certificate
$$
 \sum_i [4y_i^2/d+\min_{\theta_i\in[\ell,1]}\theta_i(1-(y_i-y_{i-1})^2+y_i^2/d)].
$$
Divide by $n$. A feasible design bounds the mean from above. The program proposes a vector by propagating internal force $F_i=\theta_i(y_i-y_{i-1})$ with $F_{i+1}=F_i-(4+\theta_i)y_i/d$ and seeking zero coefficient of each interior design variable. It also tests a stiff-prefix feasible witness. At 512 elements the frequency-only secant bound exceeds this witness by about 35%.

**Inverse SDP.** The large gap can be removed on this family. Put $H=D^{-1}$ (prefix sums) and $s_i=1/\theta_i$. Inverting both positive matrices reverses their order. Hence the full frequency constraint is equivalent to
$$
 B(s)=d\,\operatorname{diag}(s_i/(4s_i+1))-H\operatorname{diag}(s_i)H^T\succeq0.
$$
This is an SDP after writing $s/(4s+1)=(1-1/(4s+1))/4$ and introducing $r_i$ with $\left(\begin{smallmatrix}4s_i+1&1\\1&r_i\end{smallmatrix}\right)\succeq0$ and replacing the reciprocal by $r_i$. Necessity uses equality and sufficiency follows by diagonal monotonicity. Maximize the mean of $s_i\in[1,1/\ell]$ and square the result. For this member the change of variables is exact.

Here is an independently checkable upper bound without trusting solver tolerances. For any vector $y$ let $F_i=\sum_{j\ge i}y_j$. Adding $y^TB(s)y\ge0$ majorizes the unsquared sum by
$$
 \sum_i f_i(s_i),\qquad f_i(s)=(1-F_i^2)s+d y_i^2 s/(4s+1).
$$
Each function is concave. At any positive $s_i^0$ take its tangent and maximize that line at one box endpoint. Sum, divide by $n$, and square. The script rounds each tangent maximum **up** to a rational grid. To find good dual vectors set $v_i=\sum_{j\le i}s_j F_j$. The desired null equation is $y_i=(4+\theta_i)v_i/d$. The derivative at the design is $1-F_i^2+(\theta_i v_{i-1}+F_i)^2/d$. Solve for its zero, clip to the box or use the indicated endpoint, and shoot on $F_1$. Neither convergence of shooting nor a claim about the rank of an optimal dual is required. Exact checks decide whether a proposal is good.

For the primal, round areas to multiples of $10^{-8}$, with a small trial adjustment toward solid if needed. Positive leading minors of $dD^T\operatorname{diag}(\theta)D-\operatorname{diag}(4+\theta)$ certify the strict frequency test after integer scaling. The tridiagonal determinant recursion uses two prior minors. The witness value is computed as a rational. Both upper and lower checks are independent of the accuracy of the floating proposals.

## Cost and gaps

The [deterministic run](trace/check.txt) reports both methods. Here are relative gaps $U/L-1$ in the inverse SDP (dimensionless, not percent), and sample CPU milliseconds for the frequency-only inverse run. Feasibility includes the primal objective. Proposal time is shared by witness and bound. The [timing log](trace/timing.txt) also includes the secant and stress cases. Times are illustrative single-process measurements before adding the final rational gap assertion.

| Elements | Frequency | Stress | Both | Proposal ms | Feasible check ms | Dual check ms |
|---:|---:|---:|---:|---:|---:|---:|
|8|1.83e-9|0|3.22e-8|0.37|0.030|0.21|
|32|6.40e-8|0|2.23e-10|1.22|0.094|0.68|
|128|6.49e-8|0|3.57e-8|4.65|0.43|2.64|
|512|6.53e-8|0|5.58e-11|18.39|3.63|10.33|

At 512 elements the joint optimum is between 3.275095546 and 3.275095548. The final program rejects any frequency or joint instance with relative gap reaching $7\cdot10^{-8}$. At fixed shot count the number of recurrence and verification steps is linear, while the integer bit lengths grow. These are structured bar results, not performance claims for general meshes. In particular the bar has a genuine local stress limit but no multiaxial redistribution. The moment containment argument above applies more widely than the exact inverse formulation. Related frequency design work includes [Tyburec et al.](https://arxiv.org/abs/2405.08894).
