# A global solvability class for the particle's own tangent plane

## Statement

Take any finite $`N\ge2`$, positive masses and positive packet parameters as below. There exists $`\eta>0`$ such that for **every** unit tensor of input spins, including maximally entangled pairs, and every choice $`|x_k^0|<\eta`$, the model has unique global future timelike worldlines $`X_k(t)=(t,x_k(t))`$ through $`(0,x_k^0)`$. They are $`C^1`$ and uniformly subluminal, with the law imposed at **every** time, using each particle's own tangent plane. Uniqueness is among solutions defined over the whole coordinate time axis. The theorem does not claim that isolated finite segments without prescribed continuations determine their crossings.

The initial positions range independently in an open set, so they may all be different. The states have Schwartz initial data and positive energy. There is no smallness assumption on spin entanglement. The construction singles out a packet frame for the proof, not a foliation in the law.

## 1. A positive-energy spin frame

Use units $`c=\hbar=1`$ and the Dirac representation. For one particle with mass $`m>0`$ and $`b>0`$, let $`E=\sqrt{m^2+|p|^2}`$ and use the two-column solution

```math
S(t,x)=\int_{\mathbb R^3} e^{ip\cdot x-itE}
 \frac{e^{-b(E-m)}}{E\sqrt{E+m}}
 \begin{pmatrix}I_2\\ \boldsymbol\sigma\cdot p/(E+m)\end{pmatrix}d^3p
 =\begin{pmatrix}A I_2\\ \boldsymbol\sigma\cdot B\end{pmatrix}.
```

An overall normalization is implicit. The displayed spinor is in the positive eigenspace of the free Dirac symbol. Both columns are Schwartz in space at each finite time. By radial symmetry the complex three-vector $`B`$ is a complex multiple of a real radial vector, vanishing at $`x=0`$. In particular

```math
S^\dagger S=(|A|^2+|B|^2)I_2 .
```

The two columns are isometric as a map into the spatial one-particle Hilbert space after the common normalization. The required state is $`\psi=(\bigotimes_j S_j(t_j,x_j))\xi`$ for any normalized spin tensor $`\xi`$. Separate free equations hold and input entanglement is preserved by the local isometries.

Write $`R(t)=\sqrt{1+t^2}`$ and $`y=x/R(t)`$. At a nonzero frame set

```math
D^a(t,y)=\frac{S^\dagger\alpha^a S}{|A|^2+|B|^2}
 \bigg|_{x=R(t)y},\qquad
 L^a(t,y)=D^a(t,y)-R'(t)y^a I_2 .
```

The next bounds hold on a fixed small ball $`|y|\le r_0`$ for all times. Constants can be chosen common to the finitely many particles. Matrix vector norms below are any fixed product of operator norms, with constants enlarged as necessary.

```math
A\ne0,\quad D(t,0)=0,\qquad
 \|L\|\le C|y|/R,\quad
 \|\partial_y L\|\le C/R,\quad
 \|\partial_t D\|\le C/R .                                      \tag{1}
```

The time derivative here is at fixed $`y`$. In particular $`\|D\|\le C|y|`$.

### Verification of (1)

Changing variables $`s=E-m`$ in the radial integral gives

```math
A(t,0)=\mathrm{const}\ e^{-imt}\int_0^\infty s^{1/2}e^{-(b+it)s}\,ds
 =\mathrm{const}\ e^{-imt}\Gamma(3/2)(b+it)^{-3/2}.
```

The constant is nonzero. This handles any compact time interval by continuity and shrinking $`r_0`$.

For $`|t|`$ large put $`z=x/t`$, including for negative times. Uniformly for $`|z|\le1/2`$ the phase $`p\cdot z-E`$ has sole critical point $`p_z=m z/\sqrt{1-|z|^2}`$ and negative definite Hessian there. The leading term of the upper amplitude after removing its stationary phase and $`|t|^{-3/2}`$ is bounded away from zero. The ratio of lower vector to upper scalar satisfies

```math
B/A=p_z/(E_z+m)+O(|t|^{-1}),\qquad E_z=E(p_z),
```

with the error also in the first $`z`$ derivatives. At fixed $`z`$ the time derivative of the ratio is $`O(|t|^{-2})`$.

For clarity, cut off near $`p_z`$. On the complement the gradient is bounded away from zero uniformly, including at infinity, and repeated integration by parts absorbs finite parameter derivatives by Schwartz decay. Near the critical point Taylor's formula writes the phase difference as $`-(p-p_z)^T H(p,z)(p-p_z)/2`$ with smooth positive definite $`H`$. The local change $`u=H^{1/2}(p,z)(p-p_z)`$ is uniformly invertible in a small neighborhood. Fourier inversion of the compact smooth transformed amplitude gives, after the common oscillation and scale, a constant times its Fourier integral with multiplier $`\exp(i|\zeta|^2/(2t))`$. Replacing the multiplier by one costs $`O(|t|^{-1})`$ even after one $`z`$ derivative, and differentiating it in $`t`$ costs $`O(|t|^{-2})`$. This proves the stated estimates, using the same leading Jacobian and scalar weight in numerator and denominator.

For real $`a=p_z/(E_z+m)`$ the normalized current matrices are $`2a^j I_2/(1+|a|^2)=z^j I_2`$ by the Pauli anticommutator. Substitution of $`z=R(t)y/t`$ therefore gives the derivative estimates in (1), since $`R/t-R'=1/(tR)`$ and $`\partial_t(R/t)=O(|t|^{-3})`$. The bound proportional to $`|y|`$ follows by integration of the $`y`$ derivative from zero. This completes (1).

## 2. Conditioning on an unknown plane

At $`(t,Ry)`$ of particle $`k`$ let $`v`$ be a trial three-velocity. Its orthogonal hyperplane meets a trial history $`Y_j(s)=x_j(s)/R(s)`$ at the solution of

```math
s=t+v\cdot(x_j(s)-R(t)y).                                       \tag{2}
```

Here $`Y_j`$ denotes a rescaled trial path, not a velocity. With signature $`(+---)`$, contraction at a crossing uses $`I-v\cdot\alpha`$ up to a scalar normalizing factor. The other scalar frame norms also cancel. Set

```math
M_j=I_2-v\cdot D_j(s_j,Y_j(s_j)),\qquad
 {\cal E}(H)=
 \frac{\langle\xi|H_k\otimes\bigotimes_{j\ne k}M_j|\xi\rangle}
 {\langle\xi|I_k\otimes\bigotimes_{j\ne k}M_j|\xi\rangle},
```

placing factors in their particle slots. This is a positive normalized linear functional on the $`k`$ spin. The guidance equation in coordinate time is

```math
v={\cal E}(D_k(t,y))=R'(t)y+{\cal E}(L_k(t,y)).                   \tag{3}
```

The normal in every other slot is determined by this same $`v`$. None of the velocities of the other particles is substituted as a normal.

## 3. Solve (2) and (3) for trial histories

Fix a small $`r\le r_0`$. Use the complete space of continuous rescaled histories on the real line with $`\sup_{j,s}|Y_j(s)|\le r`$, given values at zero, and with each physical $`x_j=RY_j`$ Lipschitz of constant at most $`1/2`$. Use the sup distance in $`Y`$. Completeness follows by taking limits on compact intervals in physical coordinates. The space contains the constant physical paths for initial positions in the ball.

For $`|v|\le1/2`$, (2) is a contraction on the whole real line with constant at most $`1/4`$. Its solution has $`|s-t|\le C r R(t)`$, by $`R(s)\le R(t)+|s-t|`$. In particular $`R(s)`$ and $`R(t)`$ are comparable uniformly. Comparing two solutions at the same $`t`$ and absorbing the contraction term yields

```math
|s-\tilde s|\le C R(t)\left(r|v-\tilde v|+|y-\tilde y|+
             \|Y-\tilde Y\|_\infty\right).
```

On this crossing interval the rescaled histories have Lipschitz bound $`C/R(t)`$, by the physical Lipschitz bound and $`|R'|\le1`$. Equation (1) thus bounds the difference of the two crossed current matrices by $`C(r|\Delta v|+|\Delta y|+\|\Delta Y\|_\infty)`$.

By decreasing $`r`$ all $`M_j`$ lie between $`I/2`$ and $`3I/2`$. The denominator in $`\mathcal E`$ is at least $`2^{1-N}`$, and telescoping products gives a Lipschitz bound on the functional in operator dual norm by $`C(|\Delta v|+|\Delta y|+\|\Delta Y\|_\infty)`$. All constants here and below may depend on the packets and $`N`$ but are independent of $`\xi`$ and of further decreases of $`r`$.

The right side of (3) maps the velocity ball into itself by $`\|D_k\|\le Cr`$. For fixed $`(t,y,Y)`$ its Lipschitz constant in $`v`$ is at most $`Cr/R(t)`$, since the scalar leading term does not feel a change in the conditioning functional. Choose $`r`$ so this is at most $`1/2`$. The unique velocity $`V_k(t,y;Y)`$ is continuous by the uniform contractions. Subtracting two fixed point equations gives $`|\Delta V|\le C(|\Delta y|+r\|\Delta Y\|_\infty)`$. In particular the residual $`G_k=V_k-R'y`$ satisfies

```math
|G_k|\le C|y|/R,\qquad
 |\Delta G_k|\le(C/R)(|\Delta y|+r\|\Delta Y\|_\infty).            \tag{4}
```

For the second inequality use (1) on the change of $`L_k`$ and its $`Cr/R`$ bound on the change of the functional, then insert the velocity estimate.

## 4. Close the histories globally

With the trial histories held fixed, solve the ordinary equations

```math
y_k'(t)=G_k(t,y_k(t);Y)/R(t),\qquad y_k(0)=x_k^0 .
```

These are locally well posed by (4). The time weight $`R^{-2}`$ has integral $`\pi`$ on the whole real line. Gronwall forward and backward gives $`|y_k(t)|\le e^{C\pi}|x_k^0|`$. Taking $`\eta<r e^{-C\pi}/2`$ keeps all solutions inside the ball, hence global. Their physical derivatives are $`V_k`$ of norm at most $`1/2`$. Thus this defines a self-map of the complete history space.

For equal initial data and two inputs, (4) and Gronwall give

```math
\|y-\tilde y\|_\infty\le C\pi e^{C\pi} r\|Y-\tilde Y\|_\infty .
```

Choose $`r`$ small enough first, then $`\eta`$, to make this a strict contraction. Its fixed point satisfies (2) and (3) on the actual worldlines. All time components of the contracted current are positive in the sense that the contracted vector for each particle has positive zeroth component. The speed bound gives strict timelikeness. Proper-time parametrization consequently exists globally. The same estimates with an initial difference term give continuous, in fact locally Lipschitz, dependence in the rescaled norm.

## 5. Why uniqueness is not just an ansatz

Consider any global future timelike solution with the stated data and well-defined guidance. As long as the point of particle $`k`$ remains in the small cone, contracting against the other spin slots still gives a positive normalized functional on its spin. This holds **even if the other crossing points are outside their cones**: the matrices $`S_j^\dagger(I-v\cdot\alpha)S_j`$ are positive for $`|v|<1`$, and a zero denominator would make the law undefined. Thus the first bound of (4) holds for this solution without any trial-space hypothesis. The same Gronwall argument forbids a first exit in either direction for each particle separately. Then all physical velocities are bounded by $`Cr\le1/2`$. The solution belongs to the contraction space and must coincide with the constructed one.

The theorem concerns a class, not arbitrary entangled Dirac data. Its use of spin entanglement need not eliminate the implicit coupling: when the lower-to-upper radial ratio has imaginary part, the Pauli product contributes a spin-dependent current. The optional symbolic check illustrates the conditioning algebra on two such frames and checks the large-time leading velocity. It is not a numerical integration of the functional equations.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
