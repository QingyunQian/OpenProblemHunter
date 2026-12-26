# Dense orbits by prescribing a vector displacement at a near return

The answer is **yes**. For each fixed potential as in the question there is a dense $`G_\delta`$ of nonresonant frequencies on which every energy surface has a residual set of forward-dense initial points. The same frequency set works for all nonzero couplings.

The idea is to build each open condition using a frequency with **exactly one independent integer resonance**. The large return time multiplies the resonant drift, but the initial phase can be chosen to make that drift arbitrarily small. All remaining harmonics contribute a uniformly small error at the return, even though the time is large.

## 1. A local return condition

Work in $`\Omega=\mathbb R^n\setminus\{0\}`$ and absorb the coupling for now. Define

```math
A_\omega(x,t)=-\int_0^t \nabla V(x+\omega s)\,ds,
 \qquad P_\omega=I-\frac{\omega\omega^T}{|\omega|^2}.
```

The actual momentum change is $`\varepsilon A_\omega(x,t)`$. Fix an open angle ball $`U`$, a vector $`b\in\mathbb R^n`$, $`\delta>0`$, and $`T>0`$. Consider frequencies for which there exist $`x\in U`$ and $`t>T`$ satisfying

```math
\operatorname{dist}_{\mathbb T^n}(t\omega,0)<\delta,\qquad
 |A_\omega(x,t)-P_\omega b|<\delta .
 \tag{1}
```

This is open by continuity at the finite witness $`x,t`$. I claim it is dense.

Take any open frequency ball inside $`\Omega`$, with center $`\omega_0`$. If $`P_{\omega_0} b`$ is nonzero choose a unit vector $`d`$ in its direction, otherwise any unit vector perpendicular to $`\omega_0`$. There are primitive integer vectors $`k`$ of unbounded length whose directions tend to $`d`$. Indeed every open cone contains infinitely many distinct rational directions, and bounded lengths give only finitely many primitive representatives. Thus the nearest point to $`\omega_0`$ in $`k^\perp`$ tends to $`\omega_0`$ along this sequence. Choose $`k`$ sufficiently far out that:

* $`k\cdot x`$ modulo $`2\pi`$ covers the circle as $`x`$ varies in $`U`$ (use a smaller lifted Euclidean ball).
* There is a nonempty relatively open bounded patch in $`k^\perp`$ inside the given frequency ball on which

```math
\left|P_\omega b-|P_{\omega_0}b|\, k/|k|\right|<\delta/3 .
```


Choose $`\omega_*`$ on this patch with

```math
|m\cdot\omega_*|\ge c_k |m|^{-\tau}\quad (m\notin\mathbb Z k)
 \tag{2}
```

for some $`c_k>0`$ and fixed $`\tau>n`$. Indeed the projection of such an $`m`$ to $`k^\perp`$ has length $`|k\wedge m|/|k|\ge1/|k|`$, since one integer minor is nonzero and $`k`$ is primitive. In a smaller relative ball the excluded strip for $`m`$ has relative Lebesgue volume at most $`C|k|c_k|m|^{-\tau}`$ by integration across the strip. Sum and take $`c_k`$ small. No uniformity in $`k`$ is required.

Write the resonant part of $`V`$ as $`W(k\cdot x)`$, where

```math
W(s)=\sum_{j\in\mathbb Z} \widehat V(jk)e^{ijs}.
```

It is nonconstant because $`\widehat V(k)\ne0`$. The range of $`-W'`$ contains an open interval around zero by periodicity, continuity and nonconstancy. All the nonresonant force terms have a continuous vector primitive along the flow,

```math
G(x)=-\sum_{m\notin\mathbb Z k}\frac{m\,\widehat V(m)}{m\cdot\omega_*}e^{im\cdot x}.
```

Equation (2) and analyticity give absolute uniform convergence, also after differentiation. Consequently

```math
A_{\omega_*}(x,t)=-tk W'(k\cdot x)+G(x+t\omega_*)-G(x).
 \tag{3}
```

Choose an arbitrarily large positive return time of $`t\omega_*`$ to zero on the torus so the first inequality of (1) holds and the last difference of (3) is smaller than $`\delta/3`$ **uniformly in $`x`$**. Such times follow by taking widely separated elements of a converging subsequence of the integer translates modulo the lattice and using uniform continuity. Ensure $`t>T`$ and $`|P_{\omega_0}b|/(t|k|)`$ is in the range of $`-W'`$. Now choose $`x`$ in $`U`$ realizing just this value. The first term of (3) is exactly the desired multiple of $`k`$. This proves (1), hence density. There is no lower bound on the size of the Fourier coefficients in this argument.

## 2. From return vectors to dense orbits

Intersect (1) over an angle ball basis, rational $`b`$, $`\delta=1/j`$ and positive integers $`T,j`$. Intersect also with the complements of the countably many integer resonance hyperplanes. Baire gives a dense $`G_\delta`$ set of frequencies. It has cardinality continuum, including in each open ball, for example by the usual nested binary tree of disjoint closed subballs successively inside the dense open sets, with diameters tending to zero.

Fix any frequency in this set. It has the following property for every $`x_0`$ and every $`v\perp\omega`$: there exist $`x_j\to x_0`$ and $`t_j\to+\infty`$ with

```math
x_j+t_j\omega\longrightarrow x_0\ \bmod 2\pi,\qquad
 A_\omega(x_j,t_j)\longrightarrow v.
```

Use shrinking basis balls at $`x_0`$ and rational approximants to $`v`$. In particular the start angles may be chosen in any prescribed neighborhood. This is enough for transitivity.

On the energy level $`E`$, take coordinates $`x,y=P_\omega p`$ with inverse

```math
p=y+\omega\,\frac{E-\varepsilon V(x)}{|\omega|^2}.
```

For two nonempty open boxes $`U_1\times B_1,U_2\times B_2`$ pick $`x_0\in U_1`$ and $`y_i\in B_i`$. Choose a positive time $`s`$ with $`x_0+s\omega\in U_2`$. Nonresonance gives this by density of the linear flow, or directly by time averaging each Fourier character and then approximating continuous functions by trigonometric polynomials. Use the return property for

```math
v=\frac{y_2-y_1}{\varepsilon}-P_\omega A_\omega(x_0,s).
```

Start at $`(x_j,y_1)`$ and flow for $`t_j+s`$. By the cocycle identity the final transverse momentum is

```math
y_1+\varepsilon P_\omega\big[A_\omega(x_j,t_j)+
 A_\omega(x_j+t_j\omega,s)\big]\longrightarrow y_2 .
```

The final angle tends to $`x_0+s\omega`$. This connects the boxes in positive time, with no splicing of different trajectories. For each target in a countable basis the union of its inverse images under positive times is therefore open dense. Their intersection is residual in the energy surface and every point of it has dense forward orbit. The transverse equations do not involve $`E`$, and the frequency conditions never involved $`\varepsilon`$.

## 3. Check and scope

[Kozlov's article](https://doi.org/10.4213/rm10261e) discusses the scalar skew-product problem in the context of reduced Hamiltonians. The step here is the simultaneous prescription of the whole transverse displacement, by varying the **direction** of the single resonance.

The [diagnostic](check.py) takes $`k=(7,-4,2)`$ and $`\omega_*=(4,7,0)+\sqrt2(0,1,2)`$. It uses two resonant cosines and a finite box of other harmonics. Integer approximants to $`\sqrt2`$ provide four near returns. The computed errors in targeting a displacement of length 1.7 decrease from about $`0.0021`$ to below $`4\cdot10^{-8}`$. This tests (3) for one return construction. Neither the auxiliary resonant frequency nor the finite polynomial is claimed to satisfy the final generic conclusion. The proof uses the full analytic potential.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
