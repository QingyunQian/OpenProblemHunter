# A sharp finite-horizon comparison with a fixed plant interface

## Physically realizable class

Let the plant $`a` and one-mode controller $`b` start in vacuum. In a rotating frame take independent circular additive Gaussian diffusion on each mode with heating rates $`D_a,D_b\ge0`. For example each mode $`z` has the two vacuum Lindblad couplings $`\sqrt{D_z}\,z,\sqrt{D_z}\,z^\dagger`. Their amplitude drifts cancel and number grows at rate $`D_z`. These are fixed noise ports in both optimizations.

Use one further vacuum field, with unity scattering and four sequential encounters in the zero-delay Markov limit. For $`G>0` their coupling operators are

```math
\sqrt G\,a,\quad c b,\quad -\sqrt G\,a,\quad -c b.
```

The two plant couplings are fixed. The controller can choose $`|c|\le\sqrt G` and a local detuning $`|\Delta|\le\Delta_{\max}` including zero. The two controller encounters use the same setting with opposite signs. There is no direct intermode Hamiltonian. By the field series product the summed coupling vanishes and the induced Hamiltonian is

```math
\sum_{j>i}\operatorname{Im}(L_j^\dagger L_i)
=2\operatorname{Im}(\sqrt G\,\bar c\, b^\dagger a),
\qquad \operatorname{Im}X=(X-X^\dagger)/(2i).
```

Thus including detuning this is a passive two-mode evolution with off-diagonal single-particle entry of arbitrary phase and modulus $`g=\sqrt G|c|\le G` and controller diagonal $`\Delta`. The field returns from the controller to the plant before final cancellation. This realizes a Hamiltonian interaction through a field. The allowed network class is precisely this lossless multipass topology, not all linear controllers. Both optimizations have these same resources. Time dependence is prescribed piecewise continuous control with instantaneous switching allowed and no slew cost. In fact a single switch suffices.

## Time-varying optimum

Minimize $`J=\langle a^\dagger a\rangle_T` at fixed $`T>0`. Write $`U(T,t)` for the passive single-particle propagator. The normally ordered covariance evolves by the Hamiltonian commutator plus $`\operatorname{diag}(D_a,D_b)`, giving

```math
J=D_bT+(D_a-D_b)\int_0^T |U_{aa}(T,T-s)|^2\,ds.
```

For $`D_a\le D_b` unconnected evolution minimizes this, giving $`D_aT` for both classes. For $`D_a>D_b` put $`D=D_a-D_b`. Propagate the final plant basis vector backwards. If the controller-component modulus is $`r`, then $`|r'|\le G\sqrt{1-r^2}` wherever differentiable, since the diagonal produces phase alone. Integrate up to the first hitting of one, with $`r(0)=0`. Thus plant survival is at least $`\cos^2(Gs)` up to $`s_*=\pi/(2G)` and at least zero afterwards. This lower envelope is simultaneously attained for all injection times. Turn on a resonant constant exchange $`G` only for the **last** $`\min(T,s_*)` of the run. Consequently

```math
J_{\rm tv}=D_bT+D\,f(T),\qquad
f(T)=
\begin{cases}
T/2+\sin(2GT)/(4G)&T\le s_* ,\\
\pi/(4G)&T>s_* .
\end{cases}
```

An initially common thermal occupation on both oscillators would add that same occupation to both costs.

## Static optimum, including detunings

For constant coefficients put $`\nu=\sqrt{g^2+(\Delta/2)^2}`. The transition probability is $`(g/\nu)^2\sin^2(\nu s)` with its continuous zero case. If $`\nu\le G` a resonant controller of strength $`\nu` dominates. For $`T\le s_*` the dynamic envelope is already realized statically, so suppose $`T>s_*`. If $`\nu>G` the time-averaged transition probability is bounded by

```math
\frac{(2GT)^2}{2}\,\frac{1-\sin x/x}{x^2},\qquad x=2\nu T>2GT>\pi.
```

The last fraction is decreasing on $`[\pi,\infty)`, since its derivative has the sign of $`3\sin x/x-2-\cos x\le 3/\pi-1<0`. So resonance at $`G` dominates even this bound. It remains to minimize $`\sin x/x` on $`[0,2GT]`.

Let $`x_*` be the unique root of $`\tan x=x` in $`(\pi,3\pi/2)`. The sinc decreases until that minimum, as seen by differentiating with numerator $`x\cos x-\sin x` whose derivative is $`-x\sin x`. It increases from there through $`2\pi`. Later negative lobes have magnitude at most $`1/(2\pi)`, less than the magnitude already attained at $`3\pi/2`. Thus with $`x_0=\min(2GT,x_*)` the optimum uses $`g=x_0/(2T)` and zero detuning.

## Sharp gain

For $`D_a>D_b` the exact difference is

```math
J_{\rm stat}-J_{\rm tv}
=D\left[\frac T2(1+\sin x_0/x_0)-f(T)\right].
```

It vanishes through the swap time. Afterwards strict positivity follows because equality would require zero plant survival on an interval of positive length, impossible for a constant finite Hamiltonian whose survival amplitude is analytic and equals one at zero. The sharp upper bound relative to $`DT` is $`(1+\cos x_*)/2`, approached as $`GT\to\infty`. Indeed after $`2GT\ge x_*` the ratio equals this constant minus $`\pi/(4GT)`. In the intervening range with $`x=2GT` it is $`(1+\sin x/x-\pi/x)/2` with derivative $`(x\cos x-\sin x+\pi)/(2x^2)\ge0` by monotonicity of the numerator on $`[\pi,x_*]`.

The gain here comes from continuously injected asymmetric noise. For a further zero-gain class take equal diffusion and any phase-insensitive, uncorrelated initial occupations. If the plant starts hotter, a constant resonant exchange with $`g=\min(G,\pi/(2T))` minimizes its initial contribution by the same speed bound at the single terminal time. If the controller starts hotter choose zero. Neither case gains from scheduling. No general bound over unbounded-energy resources or other topologies is inferred.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
