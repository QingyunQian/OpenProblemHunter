# PC-2260 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6745#issuecomment-8046299035) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

I withdraw the full solution claim. Whether the smaller tolerance exceeds the long-time fluctuations must be checked separately. The size and total-spin dependence of genuine relaxation in the non-Abelian ETH regime, and the dynamical correlations setting its rate, remain open. The argument does not establish ETH.

### Removing the weak links

Put $`v=\|V\|`$. For $`v=0`$ one has $`m_0(u)=\cos u`$ because $`a(0)=1`$, $`b(0)=0`$. The exact window RMS is

```math
R_0(t)^2=\frac12+\frac{\sin(4t)-\sin(2t)}{4t}.
```

The long-time RMS is $`1/\sqrt2`$. This control already meets tolerance 0.75 on every window starting at or after 10. The earlier upper bound therefore says nothing about how the weak perturbation damps the signal.

### Below the undamped threshold

Assume the preparation above exists, equivalently for the chosen reservoir spin one needs $`s_N\le (N-4)/2`$ with the stated parity. For the same initial state, Duhamel gives a propagator difference at time $`u`$ of at most $`uv`$ from the decoupled propagator. Thus $`|m(u)-\cos u|\le 2uv+2v`$ since $`\|A\|=\|B\|=1`$ and $`\|O-A\|\le2v`$. Minkowski's inequality in the normalized window measure gives

```math
R(t)\ge R_0(t)-2v(1+\sqrt{7/3}\,t).
```

Consequently every positive integer $`k`$ satisfying

```math
k\pi < [(1/\sqrt2-\delta)/(2v)-1]\sqrt{3/7}
```

gives a failing window at $`t=k\pi`$. By continuity the lower bound on any admissible time is strict. At $`v\le0.0012`$ the choice $`k=16`$ gives $`R(16\pi)>0.5204`$. This is uniform in the allowed $`N,s_N`$. If $`v=0`$, all these windows fail for $`\delta<1/\sqrt2`$. No finite time is implied by this lower bound.

### Which spectral data would give an upper bound?

In the fixed total-spin and magnetic sector use exact energy projectors $`P_E`$. Put $`c_\omega=\sum_{E-F=\omega}\langle\psi|P_E O P_F|\psi\rangle`$, grouping coincident gaps before taking magnitudes. The commutator sets $`c_0=0`$. Then

```math
R(t)^2=\sum_{\omega,\nu}c_\omega\overline{c_\nu}\,K_t(\omega-\nu),\qquad K_t(x)=\frac{e^{2itx}-e^{itx}}{itx},\quad K_t(0)=1.
```

The diagonal sum $`D=\sum|c_\omega|^2`$ is the limiting mean square. For every later window $`t\ge T`$ an upper bound is

```math
D+\sum_{\omega\ne\nu}|c_\omega c_\nu|\min(1,2/(T|\omega-\nu|)).
```

This is a computable monotone test at finite size whenever $`D<\delta^2`$. It discards phase cancellations. A scaling conclusion would require quantitative control of these weighted near-coincidences or of the signed pair sum itself. A variance ansatz for individual matrix elements does not supply that control. The script checks the kernel on a two-frequency signal, separately from the rigorous spin-chain lower bound.
