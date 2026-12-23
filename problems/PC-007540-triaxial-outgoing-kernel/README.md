# PC-7540 | Keeping both exponential walls and both shape variables

There are two distinct issues: constructing the outgoing subspace, and feeding it from zero volume. I give an energy construction at the expanding end **without** a shape cutoff and a Lorentzian source-to-state formula **with** a shape regulator. The latter shows exactly which extra datum survives at zero size in that approximation.

Use logarithmic scale $x=\log a$ and $b=(\beta_+,\beta_-)$ with $\beta_i=(\beta_++\sqrt3\beta_-,\beta_+-\sqrt3\beta_-,-2\beta_+)$. Choose the volume-rescaled constraint with flat Misner ordering and constant positive factors absorbed:

$$
 H=\partial_x^2-\Delta_b+F,\qquad F=\lambda e^{6x}+e^{4x}V(b),\qquad
 V=\sum_i z_i^2-2\sum_{i<j} z_i z_j,\quad z_i=e^{2\beta_i}.
$$

Here $\lambda>0$. The $z_i$ have product one. Taking $z_1$ largest gives $V=(z_1-z_2-z_3)^2-4/z_1\ge-4$. The sign convention is that negative $x$ momentum is expanding, with current $-\operatorname{Im}(\psi^*\partial_x\psi)$. One can use permutation-invariant data throughout.

## An exact expanding-end solution

For any smooth compactly supported shape amplitude $f$, with no smallness requirement on its support radius, set $l=\sqrt\lambda$,

$$
 S=\frac l3 e^{3x}+\frac{V}{2l}e^x+
       \frac{V^2-|\nabla V|^2}{8l^3}e^{-x},\qquad
 u=l^{-1/2}e^{-3x/2-iS}f.
$$

The last term is needed for a direct integrable-error proof. In $F-S_x^2+|\nabla S|^2$ the $e^{6x}$ and $e^{4x}$ terms cancel, and the $e^{2x}$ coefficient is

$$
 -V^2/(4l^2)+(V^2-|\nabla V|^2)/(4l^2)+|\nabla V|^2/(4l^2)=0.
$$

In the imaginary transport term $3S_x-S_{xx}$ the $e^{3x}$ contribution cancels; spatial derivatives of the phase in transport cost at most $O_f(e^x)$ on the support. Consequently $\|Hu\|_2\le C_f e^{-x/2}$.

Take $X$ so large that $F\ge\lambda e^{6x}/2$ and $F_x\ge0$ globally for $x\ge X$. Solve $Hw_T=-Hu$ backwards with zero data at $T$. On a finite interval this is the ordinary hyperbolic problem with compact forcing and finite propagation, so the unbounded walls at infinity cause no boundary term. For

$$
 E(w)=\|w_x\|_2^2+\|\nabla w\|_2^2+\int F|w|^2\,d^2b
$$

differentiation gives $E'\ge-2\sqrt E\|Hu\|_2$. Hence $\sqrt{E(w_T)(x)}\le2C_f e^{-x/2}$. For $T'>T$ the difference solves the homogeneous equation below $T$ and its energy norm there is at most $2C_f e^{-T/2}$. The limit $w$ exists in energy, and $\psi=u+w$ solves the exact constraint, with $\|w\|_2=O(e^{-7x/2})$. The current density tends to $|f|^2$ in $L^1$ by Cauchy–Schwarz. A homogeneous difference tending to zero in this energy is zero by monotonicity. This fixes a unique solution for each specified asymptotic packet in that error class. Finite-interval continuation to smaller $x$ follows by adding a constant to the energy potential there and using Gronwall (the negative part of $V$ is bounded). None of this yet controls the past end uniformly.

## Regulated initial data and lapse integral

Choose a bounded two-dimensional shape domain with Dirichlet boundary, and project onto finitely many Dirichlet Laplacian eigenfunctions. Let $K>0$ be the diagonal square root of the projected kinetic operator and $D$ the Hermitian matrix of the **full** potential $V$. No Taylor expansion in shape and no assumption $[K,D]=0$ is made. The operator becomes

$$
 H_d=\partial_x^2+K^2+\lambda e^{6x}I+e^{4x}D.
$$

At the past end $e^{4x}D+\lambda e^{6x}I$ is integrable. The free waves $e^{\mp iKx}$ therefore give asymptotic bases with derivative errors tending to zero, by iteration of the bounded free sine kernel.

At the future end diagonalize $D$, with eigenvalues $d_j$. Use outgoing comparison columns
$\omega_j^{-1/2}\exp(-i\int^x\omega_j)$,
$\omega_j=(\lambda e^{6x}+d_j e^{4x})^{1/2}$, starting far enough to make each root real. Include conjugate columns. The scalar WKB residual divided by the column is bounded since $\omega'_j/\omega_j$ and $\omega''_j/\omega_j$ are bounded. The omitted $K^2$ matrix is bounded too. In variation of constants the inverse fundamental matrix on a derivative source supplies a second factor $O(e^{-3x/2})$ by the constant comparison Wronskians. Thus the coefficient equation has integrable norm $O(e^{-3x})$, giving exact Jost columns with the prescribed limits by terminal Volterra iteration. Let $Y$ denote the outgoing columns, normalized to unit current. In the past kinetic basis,

$$
 Y=e^{-iKx}A+e^{iKx}B+o(1),\qquad
 A^\dagger K A-B^\dagger K B=I .
$$

The identity follows by conservation of the matrix current. In particular $A$ is invertible. A canonical outgoing solution with initial expanding coefficient $h$ is uniquely $YA^{-1}h$; the reflected coefficient is fixed. These waves are bounded in $x$ for fixed resolution. The outgoing condition alone leaves the vector $h$ free.

Here is a positive real lapse prescription that needs neither $A$ nor $B$ as input. First use a finite $x$ interval $[-L,T]$ and apply the source

$$
 J_R(x)=\delta(x+R)(-2iK)e^{iKR}h,\qquad 0<R<L .
$$

Impose $\psi'=iK\psi$ at $-L$ and the outgoing comparison logarithmic derivative $-\omega_j'/(2\omega_j)-i\omega_j$ in the $D$ basis at $T$. Use

$$
 i\lim_{\eta\downarrow0}\int_0^\infty dN\,e^{-\eta N}e^{-iNH_d} J_R .
$$

This is the inverse at zero with absorbing endpoint conditions. Indeed integration by parts gives nonpositive imaginary form by the endpoint currents. The regular interval operator is maximally dissipative: for spectral parameter in the upper half-plane the homogeneous boundary problem has no kernel by the sign, and the square finite boundary system then solves every inhomogeneous problem. At zero the strict flux signs again exclude a kernel. The Laplace integral gives $(H_d-i\eta)^{-1}$, with a delta source obtained by smoothing and using the continuous Green kernel. Equivalently time-slice the fixed-lapse kernel into the kinetic evolution with those endpoint conditions and the bounded Hermitian matrix potential evolution, inserting shape resolutions between factors. This defines a projected Lorentzian history sum in the chosen lapse gauge. The outgoing end condition is explicit; Abel damping alone would not specify the oscillatory limit-circle end.

Send $T,L$ to infinity at fixed $R$ after the Abel limit. The two basis constructions prove convergence on compact sets by matching, since the outgoing subspaces at opposite ends have zero intersection by flux. Finally send $R$ to infinity. To the right of the source write the solution as $YA^{-1}h_R$. To the left the outgoing-to-left matrix has logarithmic derivative $iK+o(1)$ at $-R$. Continuity and the derivative jump give

$$
 [-2iK e^{iKR}+o(1)]h_R=-2iK e^{iKR}h .
$$

The leading inverse is uniformly bounded, so $h_R\to h$. This proves the comparison and fixes the source phase and magnitude.

The unresolved step is removal of the shape box and mode cutoff in the **past** construction. The constants involving $\|D\|$ are not uniform and large anisotropies can follow a receding wall as $x\to-\infty$. Thus the exact expanding packets do not imply a global bounded zero-size state or a unique choice of $h$ in the continuum. For context see [the tunneling prescription](https://arxiv.org/abs/1808.02032) and [the biaxial saddle analysis](https://arxiv.org/abs/2402.10501).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
