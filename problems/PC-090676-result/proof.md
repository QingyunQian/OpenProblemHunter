# A uniform stability constant of 1.19 Hartree and strict hydrogen bounds for every one-minority sector

The all-particle constant before milestone 2, plus part of the small-system milestone including the molecular ion.

For $`n`$ electrons and $`p`$ protons I get $`H\ge -1.19(n+p-1)`$ in Hartree for all nonempty systems. In fact $`H\ge -1.055(n+p)`$. For $`\min(n,p)=1`$ outside the atom and $`n+p\ge3`$, the target strict inequality holds, including $`E_{1,2}\ge-0.999`$. The bounds allow clamped protons.

## Screened potential comparison

Write $`\rho`$ for the electron number density and $`D`$ for Coulomb self-energy including $`1/2`$. The kinetic estimate [Theorem 1](https://arxiv.org/abs/1808.09017) and the [improved Lieb–Oxford inequality](https://arxiv.org/abs/2203.12473) yield for kinetic plus electron repulsion

```math
\int(K\rho^{5/3}-C\rho^{4/3})+D(\rho),\qquad K=2.235,\quad C=1.58
```

as a lower bound. Indeed with spin degeneracy two and kinetic operator $`-\Delta/2`$, the kinetic coefficient is at least $`(3/10)(3\pi^2/1.456)^{2/3}`$ by the kinetic form of the Lieb–Thirring inequality.

Let $`R=h^2`$ and $`0<m<1`$. Use the radial potential $`v(r)=1/r-w(r)`$ with

```math
w(r)=\begin{cases}(m/R)(3-2\sqrt{r/R})&r\le R,\\m/r&r>R.\end{cases}
```

Its subtracted charge inside radius $`r`$ is $`m\min((r/R)^{3/2},1)`$. In particular $`v`$ is positive decreasing and

```math
\frac1{8\pi}\int|\nabla w|^2=\frac{3m^2}{4R}.
```


Put $`\Phi(x)=\max_j v(|x-y_j|)`$. With the nuclear attraction and mutual repulsion included, the classical electrostatic part is bounded below by

```math
-\int\rho\Phi-p\,3m^2/(4R).
```

For detail, replace each nuclear point by a uniform surface charge of radius $`\epsilon`$ smaller than half the minimum separation, and replace $`1/r`$ in the definition of $`v`$ by $`1/\max(r,\epsilon)`$. For small $`\epsilon`$ the maximum on each shell is the corresponding term. The Dirichlet integral of the maximum is bounded by the sum of the individual integrals by partition into maximizing regions. Apply the electrostatic dual inequality $`D(\nu-\rho)\ge\int(\nu-\rho)\Phi-\|\nabla\Phi\|_2^2/(8\pi)`$ to the regularized quantities, subtracting the shell self-energies. For a single potential the nuclear evaluation is $`1/\epsilon-w(\epsilon)`$, the field cost is $`1/(2\epsilon)-w(\epsilon)+3m^2/(4R)`$ by integration against the shell, and the subtracted self-energy is $`1/(2\epsilon)`$. The mutual repulsions are unchanged. Pass to the limit by Coulomb integrability. Coincident protons need no bound.

For $`\mu>C^2/(4K)`$ define

```math
J(\mu,h,m)=3m^2/(4R)+4\pi\int_0^\infty r^2\sup_{t\ge0}\{(v(r)-\mu)t^3+Ct^4-Kt^5\}\,dr.
```

Setting $`t=\rho^{1/3}`$ pointwise and bounding the nonnegative cost of the maximum by the sum of the costs gives $`H\ge-\mu n-Jp`$. The following are upper bounds, rounded outward.

| $`\mu`$ | $`h`$ | $`m`$ | $`J`$ below |
|---:|---:|---:|---:|
|1.055|0.75|0.45|1.055|
|0.8|0.8|0.55|1.181|
|0.55|0.9|0.72|1.345|

To check them set $`r=u^2,z=ut`$. The integral becomes $`8\pi`$ times the integral of the maximum of $`Az^3+Bz^4-Kz^5`$ with $`A=u^2(v(u^2)-\mu)`$ decreasing, $`B=Cu`$ increasing. Beyond $`u=4`$ the maximum vanishes by $`v\le1/r`$. On each cell of width $`1/4096`$ use the left value of $`A`$ and right value of $`B`$. The maximum vanishes if $`A+B^2/(4K)\le0`$. Otherwise it is $`z^4(2Kz-B)/3`$ at $`z=(4B+\sqrt{16B^2+60KA})/(10K)`$. The final expression is increasing there and above. The checker rounds the root up using an integer square root.

The first row suffices for $`n+p\ge9`$. The other rows together with it cover $`n+p\le8`$ with $`n\ge3,p\ge2`$ by direct substitution. These conclusions concern the coefficient $`1.19`$ with the subtraction of one particle.

## A pointwise certificate for one or two electrons

Drop the electron repulsion and share the nuclear repulsion equally among the $`n`$ electrons. For one electron set

```math
F(x)=\sum_j a(r_j)\widehat{x-y_j},\qquad a(r)=\frac1{1+(r/U)^2},\quad f(r)=a(r)^2/2+r(a(r)+a(r)^2)/U^2.
```

Completing the square gives $`-\Delta/2\ge (\mathrm{div}F-|F|^2)/2`$. Integration by parts is valid off the points and boundary terms vanish because the field is bounded. Thus the one-electron binding cost is at most

```math
\sum_j f(r_j)+\sum_{j<k}\left(a(r_j)a(r_k)c_{jk}-\frac1{n|y_j-y_k|}\right),
```

where $`c`$ is the cosine between radial unit vectors. It suffices to bound, for every pair of radii $`r,s`$ and cosine $`c`$,

```math
\frac{pn}{2(n+p-1)}
\left[f(r)+f(s)+(p-1)\left(a(r)a(s)c-\frac1{n\sqrt{r^2+s^2-2rsc}}\right)\right]\le B.
```

Indeed average over all proton pairs and sum over electrons. The verified rows are

| $`n`$ | $`p`$ | $`U`$ | $`B`$ |
|---:|---:|---:|---:|
|1|2|1.32|0.4995|
|1|3|1.4|0.45|
|2|2|1.4|1.12|
|2|3 to 6|0.85|1.12|

The second row extends to every $`p\ge3`$. For $`0\le r\le s`$ and $`0\le c\le1`$ the distance times $`c`$ is at most $`s`$: maximize the squared distance at the endpoints in $`r`$, using $`2c^2(1-c)\le1`$. Also $`sa(s)\le U/2`$. Thus the cross term is nonpositive for that row, including negative cosines, and $`pn/(n+p-1)=1`$.

For reproducibility the checker sets $`r=Ux/(1-x)`$ and similarly for $`s`$. With $`D=x^2+(1-x)^2`$, $`a=(1-x)^2/D`$ decreases, and $`f=a^2/2+x(1-x)(1+a)/(UD)`$. Each rational box bounds these factors separately. The maximum squared distance uses the least cosine and one of four radius corners by separate convexity. Boxes reaching infinity can omit the negative repulsion term. The test squares only a positive excess, subdividing until certified. These are exhaustive inequalities, not grid samples.

## One proton and closing the cases

Two electrons around one proton have one-body sum at least $`-1+(3/8)(I-P)`$ by the hydrogen spectrum, with $`P`$ projection onto the spatial ground product (all spin labels allowed). By weighted Cauchy, $`1/r_{12}\ge P/3`$ since the product mean distance is at most the sum of the two mean radii, three. This yields $`-2/3`$. For $`n\ge3`$, Pauli filling and positivity of repulsion give $`-1-(n-2)/8`$. The one-particle species-free cases have no negative energy, as do all systems with only one species. The atom is elementary. All the fixed-nuclei bounds extend by integration over proton coordinates and dropping their nonnegative kinetic energy.

Finally $`0.4995<1836.15/(2(1837.15))`$. This proves the strict target throughout the stated minority sectors.

## Context and sources

The baseline in the proposal is about $`2.53|E_a|`$ uniformly. I obtain less than $`2.382|E_a|`$ with a screened dual field, direct local minimization and a finite-sector vector-field certificate. I use the kinetic constant of Frank, Hundertmark, Jex and Nam and the indirect-energy constant of Lewin, Lieb and Seiringer. Brydges and Martin give the thermodynamic motivation.

[Proposal #5287](https://github.com/OpenRSI-Foundation/physics-commons/issues/5287) · [arXiv 1808.09017](https://arxiv.org/abs/1808.09017) · [arXiv 2203.12473](https://arxiv.org/abs/2203.12473) · [arXiv cond-mat/9904122](https://arxiv.org/abs/cond-mat/9904122)
