# A positive displacement completion and a quadratic Hausdorff law for the unrestricted moment problem

Continuum moment interpretation of the written constraints, with no uniform bound on the displacement as the spin marginal approaches rank one. I distinguish it from a stronger uniform perturbation problem.

On the time-smeared thermal field algebra the forbidden set is exactly the pure sphere for nonzero coupling. The closed trial region has Hausdorff distance $`c\lambda^2+o(\lambda^2)`$ from it. I give an explicit convergent scalar formula for $`0<c<\infty`$ using the Drude poles. The trial region is not an inner bound for the literal unrestricted fixed-coupling completion problem.

## What the two constraints see

Write $`S(t)=e^{itS_z}S_xe^{-itS_z}`$, $`S_j=\sigma_j/2`$, and $`H_I(t)=S(t)B_R(t)`$. Use $`F(t)=\langle B_R(t)B_R(0)\rangle`$ in the convention of the question, with positive-frequency weight $`J(\omega)(1+n_B)`$ and negative-frequency weight $`J(\omega)n_B`$. For $`t>0`$,

```math
F(t)=\tfrac\pi2(\cot(1/2)-i)e^{-t}+\sum_{j\ge1}\frac{2\pi\nu_j}{\nu_j^2-1}e^{-\nu_j t},\qquad \nu_j=2\pi j.
```

Indeed expand $`\coth(\omega/2)=2/\omega+4\omega\sum_{j\ge1}(\omega^2+\nu_j^2)^{-1}`$ in the cosine transform and use partial fractions. The sine transform gives the imaginary part. The contact logarithm is locally integrable and $`F(-t)=\overline{F(t)}`$.

Use the polynomial CCR algebra of real compact smooth time smearings of the bath field, with point equalities interpreted by distributional limits. The prescribed $`C`$ acts by the integrated commutator on this algebra: Wick contraction of its single bath field with any smeared factor gives an integrable past tail. The bath first moment of $`C`$ is the Hermitian spin matrix

```math
M(t)=i\int_0^\infty[F(t+s)S(-s)\rho-\overline{F(t+s)}\rho S(-s)]ds.
```

To enforce the constraints it suffices to realize marginal $`\rho`$ and first-moment matrix $`\lambda M(t)`$, since the traced commutator only uses the commutator of $`S(t)`$ with that matrix.

For any strictly positive $`\rho`$, choose four affinely independent spin densities $`\rho_j`$ with mean $`\rho`$, by a small regular tetrahedron inside the Bloch ball. Solve $`\sum_j m_j(t)\rho_j/4=M(t)`$ over the reals. Shift the thermal bath separately for each $`j`$ by the scalar field mean $`\lambda m_j(t)`$, and mix the four products with equal weights. These are positive states: adding a real linear functional times the identity to smeared fields preserves the CCR and the involution. There are no linear smearing relations beyond equality of test functions, because $`J>0`$ on the positive axis and real smears have conjugate frequencies. This argument permits all real times. The shifted states tend to the original thermal state at fixed full-rank marginal as $`\lambda\to0`$.

For the paper's future-time condition the means even admit finite one-particle shifts. They decay exponentially on the positive half-line, with at worst logarithmic derivative singularity at zero by the displayed series. Extend continuously to the negative side with compact left tail and adjust its integral to zero by a smooth bump. The extension is in $`H^1`$ and has Fourier transform $`O(\omega)`$ at zero. Thus $`\int_0^\infty|\widehat m|^2/J`$ is finite, which is the squared displacement norm up to transform constants. For the all-real-time version the algebraic construction avoids assuming such behavior in the distant past.

For the resulting joint state $`W`$, set $`D=(W-P)/\lambda-C`$. This is Hermitian and obeys both equalities exactly. In particular one must not impose the trial inequality as an additional constraint. The tetrahedron becomes ill-conditioned at the boundary. Terms of higher nominal order involving bath second moments need not be negligible on a marginal sequence approaching a pure state.

## Pure states

Let $`\psi`$ be the occupied vector, $`\phi`$ its orthogonal complement and $`b(u)=\langle\phi|S(u)|\psi\rangle`$. Every joint positive state with this pure marginal factors: the orthogonal projection has zero expectation and Cauchy-Schwarz eliminates its rows and columns. The diagonal $`\phi`$ matrix element of its traced interaction commutator vanishes. But the required value, integrated over $`0<u<t`$ up to a nonzero sign and scale, is

```math
B_*(t)=-2\operatorname{Re}\int_0^t du\int_0^\infty ds\, b(u)\overline{b(-s)}\overline{F(u+s)}.
```

It cannot vanish identically. Write $`b(u)=b_c\cos u+b_s\sin u`$. In the derivative, each real Matsubara pole would separately require

```math
\operatorname{Re}\{b(u)(\nu_j\bar b_c-\bar b_s)\}=0
```

for every $`u`$. To separate poles, take $`u`$ to infinity along a fixed phase modulo $`2\pi`$, strip the slowest exponential successively, and use absolute convergence on positive half-lines away from zero. Two such equations at phases zero and $`\pi/2`$ for distinct poles force both coefficients to vanish. This is impossible for two Pauli components. Thus every pure state is forbidden and also lies in the strict trial region.

## Leading coefficient with no unknown bath operators

Use $`b(u)=\sum_{a=\pm1} b_a e^{iau}`$. Up to a common phase all possibilities have $`b_+=x/2`$, $`b_-=(1-x)e^{i\eta}/2`$ with $`0\le x\le1`$. This follows by writing the two orthogonal spinors explicitly. Put $`L(q)=(e^{qt}-1)/q`$, $`L(0)=t`$. For every pole $`(\nu,c_\nu)`$ of **the conjugate** correlation form the two sums

```math
A_*=2\operatorname{Re}\sum_{\nu,a,h} b_a\bar b_h c_\nu
 \frac{L(i(a-h))-L(-\nu+ia)}{\nu-ih},\qquad
 B_*=-2\operatorname{Re}\sum_{\nu,a,h} b_a\bar b_h c_\nu
 \frac{L(-\nu+ia)}{\nu-ih}.
```

These follow by integrating the two time triangles for $`A`$ and the rectangle for $`B`$. The coefficient is

```math
c=\sup_{t>0,\,x\in[0,1],\,\eta\in[0,2\pi]} B_*^2/(2A_*).
```

Equivalently take increasing maxima on nested dyadic meshes truncated at $`t\le 2^k`$ and excluding zero, evaluating the convergent pole sums first. This is an exact scalar limit. The code gives finite evaluations only. For example $`t=0.2,x=9/32,\eta=49\pi/32`$ gives about 0.57 with the indicated normalization.

Here are the uniformity details. $`A_*>0`$ by the positive spectral integral of the squared finite-time transform of $`b`$. For small $`t`$, restrict that integral to frequencies $`[1/t,2/t]`$ where $`J`$ is bounded below by a constant times $`t`$. Scaling time to $`[0,1]`$ shows

```math
A_*\gtrsim t^2(|b_c|^2+t^2|b_s|^2).
```

Indeed the Gram matrix of transforms of $`\cos(tv),\sin(tv)/t`$ on the scaled frequency band tends to a positive definite matrix by independence of $`1,v`$. For large $`t`$, windows of width $`1/t`$ around the two resonances give $`A_*\gtrsim t`$ since the other frequency has bounded integral and both thermal weights are positive. For intermediate times use compactness. Replacing the conjugated correlation by either ordering in $`B_*`$ gives an absolute bound $`O(t|b_c|+t^2|b_s|)`$ at small times and $`O(1)`$ at large times by integrability of $`(1+s)|F(s)|`$. Both ratios to $`\sqrt{A_*}`$ are uniformly bounded.

For lowest population $`p`$, the trial $`A\ge(1-p)A_*`$ by positivity and $`B=B_*+O(p\sqrt{A_*})`$ by linearity and the two ordering bounds. Minimizing over the real trial parameter forces $`p=O(\lambda^2)`$ and then $`2p\le\lambda^2(c+O(\lambda^2))`$. Conversely at any fixed triple with positive ratio, take $`2p/\lambda^2`$ strictly below it and use continuity as $`p\to0`$. The distance to the unit sphere is $`2p`$ and the reverse directed distance is zero. This proves the stated Hausdorff asymptotic without assuming a maximizing time exists.

## Context and sources

I use Mori's natural-state constraints and trial calculation in arXiv:1310.5453. The added steps are a positive spin-ensemble construction, the all-direction boundary obstruction, and uniform short-time control including the vanishing instantaneous transition. No prior Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7038) · [arXiv 1310.5453](https://arxiv.org/abs/1310.5453)
