# A nonunit empty-mode Schur determinant on a three-orbital fermionic return path

Counterexample using the real classical Hamiltonian in Eq. (23) of Engl et al., with the endpoint blocks of Eqs. (65)–(68).

For the interacting return $`101\to101`$ at $`T=\pi/2`$ the occupied block is $`C=1`$ but $`|\det(A-BC^{-1}D)|^2=1+\pi^4/64`$. Its contribution to the diagonal weight is $`(1+\pi^4/64)^{-1/2}`$. The modulus is invariant under empty-orbital rephasing.

## Explicit Hamiltonian

Use $`\hbar=1`$, orbital order $`1,2,3`$, $`z_j=\phi_j`$, $`n_j=\bar z_j z_j`$. Use real symmetric hopping

```math
h_{13}=-e^2,\qquad h_{12}=-e/\sqrt2,\qquad h_{23}=e/\sqrt2
```

and diagonal $`(-1,-4-2U,-1)`$, with $`U=1`$ and total density interaction $`U n_2(n_1+n_3)`$ (split equally between ordered pairs). Thus the classical symbol is the diagonal plus interaction above, and

```math
2\Re\left[\sum_{j=1,3} h_{j2}\bar z_j z_2 e^{-n_j-n_2}
-e^2\bar z_1 z_3 e^{-n_1-n_3}(1-2n_2)\right].
```

Bars are independent variables for the variational derivatives. The displayed real-part convention means add the conjugate monomial with bars exchanged, retaining the density factors. The string on bond 13 matters.

Fix reference orbital 1. The constant orbit $`z=(1,0,1)`$ solves $`i\dot z=H_{\bar z}`$: the middle forces cancel and the long bond cancels the two outer onsite forces. It has the required initial and final occupations.

## Tangent dynamics

Write $`u=(\delta z_1-\delta z_3)/\sqrt2`$, $`v=\delta z_2`$. The outer symmetric variation decouples from this pair by exchange of 1 and 3 combined with $`z_2\mapsto-z_2`$. The quadratic Hamiltonian of the pair is

```math
H_2=2\bar u u+uv+\bar u\bar v.
```

Indeed the long bond gives $`3\bar u u+4\bar v v`$, the diagonal and density terms give $`-\bar u u-4\bar v v`$, and at $`z=1`$ the first variation of $`\bar z e^{-\bar z z}`$ is $`-e^{-1}\delta z`$. This last derivative is the source of the anomalous terms.

The flow on $`(u,\bar v)`$ is

```math
\exp\left[-it\begin{pmatrix}2&1\\-1&0\end{pmatrix}\right]
=\begin{pmatrix}\alpha&\beta\\-\beta&\delta\end{pmatrix}
=e^{-it}\begin{pmatrix}1-it&-it\\it&1+it\end{pmatrix},
```

since subtracting the identity from the generator inside the matrix gives a square-zero matrix. On $`(\bar u,v)`$ use the conjugate matrix.

## Schur reduction with the reference column retained

Take initial variations $`w=\delta\bar z_2(0)`$, $`r=\delta\bar z_1(0)`$ and $`\theta=\delta\theta_3(0)`$. The corresponding unbarred initial coordinates for the first two columns are fixed. For the last column $`\delta z_3=i\theta,\ \delta\bar z_3=-i\theta`$. Conservation of total action and zero endpoint field at orbital 2 imply

```math
\delta J_1(T)+\delta J_3(T)=r .
```

Adding the last action row to the reference row is unchanged by eliminating the last action using the phase column. Consequently the reference row in the Schur complement is exactly $`(0,1)`$ in order $`(w,r)`$. For its determinant it suffices to set $`r=0`$. Then the symmetric mode contributes no action variation and $`\delta J_3=-(u+\bar u)/\sqrt2`$. From $`u(0)=-i\theta/\sqrt2`$, $`\bar u(0)=i\theta/\sqrt2`$, $`v(0)=0`$,

```math
\binom{\delta\bar z_2(T)}{\delta J_3(T)}
=\begin{pmatrix}
\delta&i\beta/\sqrt2\\
-\beta/\sqrt2&-\Im\alpha
\end{pmatrix}\binom{w}{\theta}.
```

In particular the reference coordinate was not dropped by treating its initial conjugate as constrained. Up to row ordering the desired determinant is

```math
S=\delta-\frac{i\beta^2}{2\Im\alpha}.
```

At $`T=\pi/2`$, $`\Im\alpha=-1`$, $`\beta=-T`$, $`\delta=T-i`$. Thus $`C=1`$ and

```math
S=T+i(T^2/2-1),\qquad |S|^2=1+T^4/4.
```

There is no endpoint caustic. The nonzero derivative $`C`$ isolates the real orbit after the common phase is fixed, and the full complex endpoint matrix has nonzero determinant. Even along $`0<t\le\pi/2`$, $`C=\sin t+t\cos t>0`$ and $`|\beta^2/(2\Im\alpha)|\le\pi t/4<|\delta|`$. The modulus tends to one as $`t`$ decreases to zero, so this is not a fixed normalization.

## Consequence for Eq. (64)

Rephasing a vacuum coordinate only multiplies its tangent row or column by a unit complex scalar. The extra phase from the mixed Hessian trace is of unit modulus on this real orbit. The determinant factor in the amplitude changes the diagonal probability by $`1/|S|`$ relative to setting it to one, with the occupied determinant held fixed. In fact setting the two short hoppings to zero keeps this orbit and its occupied phase derivative nonzero at generic times, but at this particular time the resulting occupied derivative would vanish. The comparison here is made on the original orbit, with no such change of Hamiltonian.

## Independent check

The program differentiates the original real symbol by centered second differences in six Cartesian variables, exponentiates the linearized Hamiltonian by a Taylor series, and forms all three rows and columns before eliminating the phase. It uses neither the reduced quadratic Hamiltonian nor the symmetry decomposition in this computation.

## Context and sources

Engl, Plößl, Urbina and Richter retain this factor in Eq. (64) and discuss the phase conjecture following Eq. (69). The example below uses a stationary dark orbit with an anomalous tangent coupling. I found no earlier Commons submission or resolution of this identity.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8813) · [arXiv 1409.4196](https://arxiv.org/abs/1409.4196)
