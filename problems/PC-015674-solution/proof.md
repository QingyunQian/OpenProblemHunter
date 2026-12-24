# A force from an unoccupied alternative can be read as a phase

The answer to complete masking is **no**, within the dynamics of Eq. (16) and ordinary pure-state preparation and final Born readout. A differential phase across two nearby arms measures a finite difference of the gravitational potential of the distant alternative. No displacement larger than a wavepacket width is needed. I give a nonasymptotic bound at an appreciable fraction of the collapse time, including the stochastic back action.

## The experiment

Use a rigid homogeneous sphere of mass $`M`$ and radius $`R`$. Confine the **centre of mass** to three identical translated wells, with centres at $`0,uR,(u+v)R`$ on a line, labelled L, N, S. The first two form the interferometer. Each well is a ball of radius $`wR`$ with Dirichlet kinetic energy and identical reflection-symmetric internal potential, for example zero. Take $`u,v>2w`$. The wells constrain the centre, so overlap of the mass profiles of two alternatives is allowed. There is only one body. Start in translates of one normalized radial mode. Use the notation

```math
|D\rangle=(|L\rangle+|N\rangle)/\sqrt2.
```

Compare the following independent preparations with $`0<q<1`$.

* In A choose either sign fairly in $`\sqrt{1-q}|D\rangle\pm\sqrt q |S\rangle`$.
* In B choose $`|D\rangle`$ with probability $`1-q`$ and $`|S\rangle`$ with probability $`q`$.

The random choices are classical instructions for preparing a pure input in each run. Both preparations give the same initial density operator. We need no prescription for evolving an improper mixture. There is no material source left at S on the D runs of B.

Identify translated coordinates in the wells. With wave functions $`\psi_i`$ in those coordinates let

```math
p_i=\|\psi_i\|^2,\qquad z=\langle\psi_N|\psi_L\rangle,\qquad Q=(1-p_S)/2.
```

Measure $`Y=-i(|L\rangle\langle N|-|N\rangle\langle L|)\otimes I`$ on path times intrawell coordinates, with zero on S. Its mean is $`-2\,{\rm Im}\,\mathbb E z`$. This is a quadrature recombination of the two arms, counting opposite ports with signs and counting S as zero. No trajectory selection is used. In B this mean is exactly zero. The S-only run stays there, and the D-only law is invariant under spatial reflection interchanging L and N, which conjugates $`z`$. The empty S sector stays empty, so its well can be ignored in that reflection.

## The full kernel and the trajectory estimates

Use dimensionless time $`\tau=\kappa t`$, where $`\kappa=6GM^2/(5R\hbar)`$. The normalized Newtonian kernel between two body positions at distance $`xR`$ is

```math
C(x)=
 \begin{cases}
 1-5x^2/12+5x^3/32-x^5/192,&0\le x\le2,\\
 5/(6x),&x\ge2 .
 \end{cases}
```

Indeed in unit coordinates the convolution of two density profiles of unit mass is $`3(1-3x/4+x^3/16)/(4\pi)`$ for $`x\le2`$, from the volume of two spherical caps, and zero beyond. Integrating its enclosed mass divided by $`x^2`$ from $`x`$ to infinity gives the potential. Its value at zero is $`6/5`$. Thus $`0<C\le1`$ and $`|C'|\le1`$, also clear from averaging the field of a unit ball.

The kernel is a real Gram kernel by positivity of the Coulomb form (Fourier weight proportional to $`1/|k|^2`$). Write its unit feature vectors as $`\ell(X)`$ at positions $`X`$ in units of $`R`$, with real multiplication coordinates $`L_j`$. Set $`P=|\psi\rangle\langle\psi|`$ on a trajectory, $`m_j=\langle L_j\rangle`$, $`h=\sum_j m_j L_j`$. In scaled time the stochastic terms on the ket are

```math
-\tfrac12\sum_j(L_j-m_j)^2\psi\,d\tau
 +e^{-i\pi/4}\sum_j(L_j-m_j)\psi\,dW_j ,
```

where the $`W_j`$ are independent standard real Brownian motions. The attractive potential contributes $`+ih\psi\,d\tau`$. Itô multiplication gives, besides the ordinary Hamiltonian commutator, the conditional drift of $`P`$

```math
i[h,P]+\sum_j L_j P L_j-P.
```

In particular the phase on the noise does not change this linear dissipator. We retain the **random** $`h`$ inside the expectation. All sums can be taken in a separable real representation. The noise coefficient has squared Hilbert–Schmidt norm $`\sum_j\|(L_j-m_j)\psi\|^2=1-|m|^2`$ on unit vectors. These bounded coefficients are Lipschitz there by $`\sum L_j^2=I`$ and the Cauchy inequality. One can work in the interaction picture for the kinetic energy, with local cutoff of the coefficients outside a ball and norm conservation by Itô's formula. The observables used below commute with that free evolution. Thus there is no assumed three-mode closure or differentiated unbounded kinetic term.

Each $`p_i`$ is a martingale, with noise vector $`\sqrt2 p_i(\ell_i-m)`$ where $`\ell_i`$ is the probability-weighted average feature in arm $`i`$ conditional on that arm. Use arbitrary unit-ball averages on empty arms. For $`p=p_S`$ the quadratic variation rate is at most

```math
2p^2(1-p)^2|\ell_S-\ell_{\rm rest}|^2
 \le 4p^2(1-p)^2\le p(1-p),
```

since pairs of feature vectors have nonnegative inner product. Hence in A

```math
\mathbb E Q=Q_0=(1-q)/2,\qquad
 \mathbb E[p(1-p)]\ge q(1-q)e^{-\tau}.
```


## A finite-time bound on the measured effect

Put

```math
a=1-C(u),\quad b=C(v)-C(v+u)>0,\quad
 \epsilon=4w,\qquad B=a+\max(a,b)+\epsilon.
```

The conditional drift of $`z`$ is

```math
-az+i[a(p_L-p_N)-bp]z+e,\qquad |e|\le\epsilon Q.
```

In fact the dissipator samples the kernel on **matched** translated coordinates whose separation is exactly $`u`$. For the mean field, replacing each of the two evaluation positions and the source position by their respective centres costs at most $`2w`$ for each kernel. Integrating against the matched off-diagonal amplitude costs at most $`\sqrt{p_Lp_N}\le Q`$. The centre values give the formula. In particular $`-bp`$ is precisely the potential difference due to S, with the nearer arm N receiving the larger phase. For $`v>2+2w`$ this is the field of a completely disjoint mass profile.

Initially $`z=Q_0`$ in A. Since $`|z|\le Q`$ and $`|a(p_L-p_N)-bp|\le\max(a,b)`$, integration yields

```math
0\le\mathbb E[Q-{\rm Re}\,z]\le Q_0 B\tau .
```

Two consequences control contrast loss and the random self-imbalance separately:

```math
\mathbb E[p\,{\rm Re}\,z]\ge Q_0(qe^{-\tau}-B\tau),\qquad
 \mathbb E[|p_L-p_N|\,|{\rm Re}\,z|]\le Q_0\sqrt{2B\tau}.
```

The first uses $`0\le p\le1`$. For the second,
$`|p_L-p_N|\le2\sqrt{Q^2-|z|^2}\le2\sqrt{2Q(Q-{\rm Re}\,z)}`$.
Multiply by $`|{\rm Re}\,z|\le1/2`$ and apply Cauchy–Schwarz in expectation.

Take minus twice the imaginary part of the drift. Integrate with factor $`e^{-a(\tau-s)}`$, bounding this factor below by $`e^{-a\tau}`$ for the positive source and above by one for the errors. This proves

```math
\boxed{\langle Y\rangle_A-\langle Y\rangle_B\ \ge\
 (1-q)\left[bq e^{-a\tau}(1-e^{-\tau})
 -\epsilon\tau-\tfrac23 a\tau\sqrt{2B\tau}
 -\tfrac12 bB\tau^2\right].}
```

This is a sufficient region in mass, geometry and time wherever the right side is positive. For any fixed finite $`v>2`$ and $`u>0`$ one can take $`w`$ small enough that $`4w<bq`$ and obtain an interval of positive times. The positive term is entirely from the distant potential gradient. Without the mean field both preparations have identical statistics by linearity, even with the collapse term. No extra source or probe mass interacts with the sphere.

## Scale and operational meaning

For $`q=1/2`$, $`u=1/5`$, $`v=21/10`$, $`w=10^{-4}`$ and $`\tau=4/5`$, the lower bound exceeds **0.003**. The attached rational check uses alternating exponential bounds and an upward integer square root. At $`M=10^{-15}`$ kg and $`R=0.5`$ micrometres the spacings are 100 nm and 1.05 micrometres, the localization radius is 50 pm, and the time is about 0.527 s. At $`10^{-14}`$ kg and $`1`$ micrometre the time is about 10.5 ms with the same dimensionless geometry. These are model parameters, not claims about existing preparation technology.

Even a bounded single-shot measurement suffices with repetition. For independent runs with $`n`$ per preparation, a threshold of 0.0015 on the difference of sample means has each one-sided error at most $`\exp(-n\,0.003^2/16)`$ against the equal-means null or the displayed alternative, by Hoeffding's inequality. This conservative bound is below 1 percent at 8.19 million runs per arm of the comparison. An additive bias in the difference smaller than half the gap leaves a strictly positive testing margin.

Ideal confinement can be approached at fixed time. For example increase a finite nonnegative step potential outside the three balls to infinity. Monotone convergence of the kinetic plus barrier forms gives the Dirichlet resolvent on the confined subspace and zero resolvent on its orthogonal complement. The unitary groups converge strongly on confined inputs at each fixed time by energy cutoff (first use finite form-energy inputs supported in the balls, then density). This suffices in the mild stochastic equation. In the difference of the two solutions, terms with a difference of free propagators on the limiting drift and noise go to zero by dominated convergence and the Itô isometry, since both limiting coefficients stay in the balls. The remaining squared errors are bounded by a constant times the integral of the mean-square state difference by the Lipschitz bounds above. Gronwall, or iteration of this integral bound, gives convergence at the readout time. The bounded observable extended by zero then retains a gap for sufficiently large finite barriers. Similarly a sufficiently fast finite path rotation approximates the ideal readout under the usual coherent-control assumption, since the scaled drift and noise over its duration vanish in mean square in the control interaction picture.

This is an in-principle survival result for the branch-attraction anomaly. It presumes controllable external traps, preparation, isolation and readout in the rigid-body model. It establishes neither a practical present-day sensitivity nor an unconditional spacelike signalling protocol. Neither is necessary to disprove complete masking.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
