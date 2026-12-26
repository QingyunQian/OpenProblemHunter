# A two-leaf obstruction for nonintegrable Bohm–Dirac guidance

Consider two ordinary equal-time hyperplanes on which the simultaneity rule of [Dürr et al., ``5–6, in particular (27)](https://arxiv.org/pdf/1307.1714) gives exactly those hyperplanes, for **every** event on each one. Suppose a single law on histories is to give the quantum probabilities for joint position readout on either of these leaves. Each readout asks which positions the worldlines cross there. One could choose either leaf as the readout leaf. This requires two marginals of the law, with no demand about a joint distribution of two successive quantum measurements.

**Result.** Such a law does not in general exist. There are smooth, covariantly specified, arbitrarily small nonintegrable perturbations of an inertial time direction and normalizable entangled free Dirac solutions for which even these two marginals are incompatible with guidance. The obstruction holds already in one frame. It also works for positive-energy packets and for antisymmetric data. It uses a region with unique crossings, smooth trajectories and no nodes.

These are equilibrium requirements where the rule itself supplies ordinary flat leaves. The usual [foliated construction](https://arxiv.org/abs/quant-ph/9801070) gives Born probabilities on its leaves. The [all-frames obstruction of Berndl et al.](https://arxiv.org/abs/quant-ph/9510027) concerns imposing equilibrium in different Lorentz frames. Here the two leaves are parallel. We impose no Born rule in the middle of the evolution. The result is a counterexample to a general equilibrium construction for the stated class of prescribed fields. It does not assert failure for every nonintegrable field or rule out contextual models which change how a position readout relates to a crossing.

## 1. A reciprocal incidence relation

Use units with light speed one and signature $`(+---)`$. Supply an origin and an oriented inertial orthonormal tetrad as external geometric data, transformed together with the state. In their coordinates let

```math
n(t,X)=\frac{(1,\epsilon b(t,X))}{\sqrt{1-\epsilon^2|b(t,X)|^2}},\qquad
 b(t,X)=g(t)\chi(X_1)e_2.
```

Here $`X`$ is a three-vector, $`e_2`$ the second spatial axis. Take $`\chi`$ smooth bounded and equal to the identity on $`[-1,2]`$. Take $`g`$ smooth nonnegative, supported in $`[0,T]`$, positive inside it, with maximum one. We choose $`T`$ small and then take $`\epsilon>0`$ sufficiently small. This specification uses scalar tetrad components and vector operations, so defines a transforming field. The problem allows a specified $`n`$. We make no claim to obtain it from the wavefunction alone. The one-form proportional to $`n^\flat`$ is $`dt-\epsilon g(t)\chi(X_1)dX_2`$. Its Frobenius three-form is nonzero wherever $`g\chi'\ne0`$. At either endpoint time the generated surface is the entire equal-time plane by uniqueness of the generating curves.

For two events $`(t,X)`$ and $`(s,Y)`$ on a common generating curve write the relation as

```math
s=F(t,X,Y).
```

We need it on bounded boxes near $`X^*=(0,0,0)`$ and $`Y^*=(1,0,0)`$. At $`\epsilon=0`$ it gives $`F=t`$. For small $`\epsilon`$ it is smooth, single valued and

```math
F=t+\epsilon h+O(\epsilon^2),\qquad
 h=g(t)(Y_2-X_2)(X_1+Y_1)/2 . \tag{1}
```

All expansions below hold in smooth norms on the boxes at fixed $`T`$.

Indeed the acceleration of a generating curve is along $`n`$, and its tangent remains orthogonal to $`n`$. With parameter $`r\in[0,1]`$, the first and third spatial coordinates interpolate linearly. Constancy of the squared tangent gives, for the time and second coordinate on the ray,

```math
y'(r)=\lambda(1-\beta^2)^{-1/2},\qquad t'(r)=\beta y'(r),\qquad
 \beta=\epsilon g(t(r))\chi(X_1+r(Y_1-X_1)).
```

The signed constant $`\lambda`$ is bounded by $`|Y_2-X_2|`$ for any connecting ray. The final displacement in $`y`$ has derivative one with respect to $`\lambda`$ at zero perturbation, uniformly on bounded ranges. This gives existence by the implicit function theorem and uniqueness on the entire possible range of $`\lambda`$. Integration gives (1). Time stays within the slab, since $`g`$ vanishes on the two bounding planes. Reversing any connecting ray gives the reciprocal relation.

Conditional Dirac currents are causal, since contraction on the other leg with a future timelike vector inserts a positive operator there, and every unit spatial component of the velocity operator has norm one. Thus worldlines starting in slightly smaller boxes stay in the boxes for a short slab. For a given first event the map $`s\mapsto F(t,X,Y(s))`$ on $`[0,T]`$ is a contraction for any such second worldline, since $`\nabla_Y F=O(\epsilon)`$ and speeds are at most one. This proves uniqueness of the relevant intersections. A generating curve from within the slab cannot give another intersection outside it.

## 2. The flux supplied by the Dirac equations

Use the two-time tensor $`j^{\mu\nu}=\Psi^\dagger(\alpha^\mu\otimes\alpha^\nu)\Psi`$ with $`\alpha^0=I`$. Denote its blocks by

```math
j=\begin{pmatrix}\rho&d^\top\\ a&C\end{pmatrix}.
```

Both indices have zero spacetime divergence separately, by the two free equations. In formulas on the incidence set evaluate all four blocks at $`(t,X;F(t,X,Y),Y)`$, and put $`u=F_X,\ v=F_Y`$ for the two column gradients. Define

```math
D=\rho-v^\top d,\qquad J_X=a-Cv,\qquad
 J_Y=F_t d+C^\top u .
```

Then

```math
\partial_t D+\operatorname{div}_X J_X+\operatorname{div}_Y J_Y=0. \tag{2}
```

For example the $`F_{tY}`$ and $`F_{XY}`$ terms cancel in pairs. Using ordinary partial derivatives before pullback, the terms left are the divergence in the first index of the column with $`\nu=0`$, minus $`v`$ dotted into the divergences of the spatial columns, plus $`F_t`$ times the second-index divergence of row zero and $`u`$ dotted into those of the spatial rows. In particular $`D`$ is the Born density at both endpoints. We will only use (2) as an identity, without postulating $`D`$ as a probability density at intermediate times.

## 3. The velocity supplied by the guidance law

Write $`b_A=b(t,X)`$ and $`b_B=b(F,Y)`$. By the required contractions the respective coordinate velocities in their own times are

```math
V=\frac{a-\epsilon Cb_B}{\rho-\epsilon d^\top b_B},\qquad
 W=\frac{d-\epsilon C^\top b_A}{\rho-\epsilon a^\top b_A}.
```

Parametrizing both events by $`t`$ therefore yields a single ordinary differential equation with velocity

```math
\mathcal V=\left(V,\ W\frac{F_t+u^\top V}{1-v^\top W}\right). \tag{3}
```

This follows by differentiating $`s=F(t,X(t),Y(s))`$. The time ratio is positive for small perturbations. In particular any history in the boxes has this same local propagation whenever $`\rho`$ stays positive.

Compare $`D\mathcal V`$ to the flux in (2). Set $`K=C-ad^\top/\rho`$. At zero perturbation the difference is zero. Its derivative at $`\epsilon=0`$ is

```math
(D\mathcal V-J)'_0=
 \big(K(h_Y-b_B),\ -K^\top(h_X+b_A)\big) ,\qquad J=(J_X,J_Y). \tag{4}
```

On the right all blocks and fields are at equal times. To check the second component, the factor $`D/(1-v^\top W)`$ equals $`\rho+O(\epsilon^2)`$. Multiplication by $`F_t+u^\top V`$ then cancels the $`F_t d`$ term, leaving the displayed difference. The shift of evaluation time in the common zeroth-order terms cancels as well.

Taking the configuration divergence cancels the mixed derivatives of $`h`$ exactly. With $`(\operatorname{div}_X K)_j=\sum_i\partial_{X_i}K_{ij}`$ we get

```math
\mathcal E=(\operatorname{div}_X K)\cdot(h_Y-b_B)
              -(\operatorname{div}_Y K^\top)\cdot(h_X+b_A). \tag{5}
```

Thus the mismatch depends on both the two-leg current covariance and how the incidence gradients depart from the prescribed normals. In particular a factorized current gives no first-order witness.

## 4. A local entangled witness and nonexistence of a history law

Use the chiral representation $`\alpha^i=\operatorname{diag}(-\sigma_i,\sigma_i)`$, with $`\sigma_i`$ the Pauli matrices. For a unit $`\sigma_2`$ eigenvector $`z`$ of eigenvalue one, take $`\zeta_+=(0,z)`$ and $`\zeta_-=(z,0)`$ as four-spinors. The spatial velocities are $`\pm e_2`$, and all mixed elements of every $`\alpha^\mu`$ between the two vanish. At $`t=s=0`$, $`(X^*,Y^*)`$, prescribe the following spatial first jet up to common normalization:

```math
\Psi=\zeta_+\otimes\zeta_++\zeta_-\otimes\zeta_-,\qquad
 \partial_{X_2}\Psi=\kappa\Psi,\qquad \kappa>0 ,
```

with the other spatial derivatives zero. Smooth localized initial spinors realize this directly. A positive-energy construction is below. Then $`a=d=0`$, $`C=\rho e_2 e_2^\top`$, and

```math
\operatorname{div}_X K=2\kappa\rho e_2,\qquad
 \operatorname{div}_Y K^\top=0 .
```

From (1), $`h_Y-b_B`$ has second component $`g(t)(X_1-Y_1)/2`$. The coefficient of $`g(t)`$ in (5), extended continuously to zero time, is therefore $`-\kappa\rho<0`$ at the chosen point. All terms in (5) contain this same time envelope and none contain $`g'`$. The coefficient depends only on the free solution and spatial coordinates. Choose the boxes and $`T>0`$ small enough that this coefficient stays strictly negative there and $`\rho`$ stays strictly positive even with both times varying independently within the slab. Now choose a nonzero pulse $`g`$ as above.

Take any nonnegative smooth test $`\varphi`$ of the final position pair, supported well inside the boxes and positive in a neighborhood of the center. Transport it backwards by (3) to $`\varphi_\epsilon(t)`$, so $`\partial_t\varphi_\epsilon+\mathcal V\cdot\nabla\varphi_\epsilon=0`$. By further shrinking $`T`$ if necessary the entire support stays interior. Integrating (2) by parts gives

```math
\int\rho(0)\varphi_\epsilon(0)-\int\rho(T)\varphi
 =-\int_0^T\!\int \varphi_\epsilon\,
       \operatorname{div}(D\mathcal V-J)\,dX\,dY\,dt . \tag{6}
```

Here the endpoint densities are evaluated at equal times. The right side vanishes at zero perturbation and its derivative there is $`-\int\varphi_0\mathcal E>0`$. Hence it is strictly positive for sufficiently small positive $`\epsilon`$. All operations concern a smooth compact flow in the boxes.

A law with the first Born marginal must transport at least the first integral on the left into the final test. Indeed every initial point in its support has the unique local flow just proved, and any extra contribution is nonnegative. This exceeds the second Born marginal for that test. This argument rules out even a singular probability on histories with those two marginals. It does not just test a candidate formula for a local invariant density. Dividing the test by its supremum gives a bounded acceptance probability, or one may use its superlevel sets to obtain a position event with a discrepancy.

## 5. Positive energies and identical fermions

For completeness the jet can be realized with positive energies alone, for any fixed mass $`m>0`$. For a one-particle state take the spatial Fourier amplitude $`P_+(p)f(p)`$, with $`f`$ smooth and compactly supported in momentum and

```math
P_+(p)=\tfrac12[I+(\boldsymbol\alpha\cdot p+m\gamma^0)/\sqrt{|p|^2+m^2}].
```

The map to spatial first jets at the two designated points is onto. Otherwise a nonzero linear functional killing its image would give a row

```math
q(p)=q_1(p)+e^{ip_1}q_2(p),\qquad q(p)P_+(p)=0
```

for all real momenta, where the two rows $`q_i`$ are affine polynomials from the values and derivatives. Fix real transverse momentum and vary $`p_1`$ complex analytically. If any component of $`q`$ is nonzero on that line, the corresponding component equation gives a meromorphic square root of $`p_1^2+p_2^2+p_3^2+m^2`$ by taking a quotient of entire functions. Squaring and analytic continuation contradict its simple complex zeros. Thus $`q`$ vanishes identically. The polynomial and exponential-polynomial parts vanish separately by taking $`p_1`$ up the imaginary axis. This contradicts the assumed functional.

Choose one-particle spinors with the required values and derivatives, on the first leg with derivative $`\kappa`$ times the value in direction two and on the second leg with zero derivatives. A sum of the two matching products gives the entangled jet. For identical fermions additionally set the jets of each spinor to zero at the other position and antisymmetrize the two products. The exchanged terms then have zero first jet in the displayed configuration. Use the sum of the final test and its exchange, supported in disjoint boxes. The contradiction doubles by exchange symmetry and so applies to an unordered pair of positions. The interpolants are normalizable since their momentum amplitudes are smooth and compactly supported.

## 6. Independent checks

[check.py](check.py) first tests exact first-jet rank at one point with rational momenta and energies, using the usual Dirac representation. It realifies a complex jet of length 16. This rank test illustrates the interpolation principle and the analytic argument above treats two points.

A separate full pulse calculation checks (3) and (6) on a soluble local massless solution. Use the branch spinors of Section 4 with amplitudes $`\exp(\kappa(X_2\mp t))`$, independent of the second position and time. These local data can be smoothly cut off outside the causal domain for this check. Here $`\rho`$ is proportional to $`e^{2\kappa X_2}\cosh(2\kappa t)`$ and both ordinary velocities are $`v_0=-\tanh(2\kappa t)`$ along direction two. The second-particle velocity tensor component is perfectly correlated with the first. Hold $`X_1=0,Y_1=1`$ and use $`g(t)=\exp(4-1/[t(1-t)])`$ for $`0<t<1`$, zero otherwise. To first order the guided coordinate velocities in $`t`$ are

```math
\dot X_2=v_0-\epsilon(1-v_0^2)g,\qquad
 \dot Y_2=v_0+\epsilon v_0 g'(Y_2-X_2)/2 .
```

The log of the final spatial Jacobian has derivative $`\int v_0 g'/2=\kappa\int (1-v_0^2)g`$. The log Born density at the moved endpoint has derivative $`-2\kappa\int(1-v_0^2)g`$. Thus the predicted derivative of log transported density divided by Born density is $`+\kappa\int(1-v_0^2)g`$. The program independently shoots the generating rays and differentiates the finite-pulse spatial flow by differences. For $`\kappa=0.7`$ the integral gives $`0.17088307`$ and the finest centered difference gives $`0.17088819`$. See [the mesh and pulse checks](output.txt). The numerical example tests the mechanism only. The massive positive-energy obstruction follows from Sections 1–5.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
