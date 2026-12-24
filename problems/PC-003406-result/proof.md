# Volterra reduction and error bounds for ground-state decay stable without control

A reduced observer and a uniform error estimate for a passive single-excitation model. The target is stable without control.

The ground state is exponentially stable with control identically zero under the kernel margin, as well as under any bounded real detuning. Kernel reduction has an explicit time-uniform physical-law error bound.

## Physical system and elimination

Let the target be the ground state of a qubit initially $`\alpha|e\rangle+\beta|g\rangle`$. Monitor $`\sqrt\gamma\,\sigma_-`$ by unit-efficiency homodyne. Couple to hidden vacuum modes by

```math
H=u_t|e\rangle\langle e|+\sum_j[\omega_j b_j^\dagger b_j+g_j b_j^\dagger\sigma_-+\bar g_j b_j\sigma_+] ,
```

with unobserved jumps $`\sqrt{2r_j} b_j`$, $`r_j>0`$. One may use a finite sum, or a bounded multiplication operator on a one-particle mode space with square-integrable coupling and vacuum loss. The sector of at most one excitation is invariant. Use a bounded causal real control, for example a saturated gain times the estimated real coherence at the last sampling time, held between samples.

Under reference Wiener observation $`Y`$, use the linear unnormalized filter. Its no-hidden-jump vector has amplitudes $`a`$ for excited qubit, $`b_j^{(1)}`$ for one reservoir excitation and $`c`$ for total vacuum. The unobserved recycling adds only a scalar vacuum population. Indeed the linear vector drift is $`-iH-\gamma |e\rangle\langle e|/2-\sum r_j b_j^\dagger b_j`$ and the noise is $`\sqrt\gamma\,\sigma_- dY`$. The Itô square supplies the observed recycling. Hidden recycling deposits $`2\sum r_j|b_j^{(1)}|^2dt`$ in vacuum and that component remains there. Thus

```math
\dot b_j^{(1)}=-(r_j+i\omega_j)b_j^{(1)}-ig_j a,\qquad
 \dot a=-(\gamma/2+iu_t)a-K*a,\quad
 K(t)=\sum |g_j|^2e^{-(r_j+i\omega_j)t},
```

where $`*`$ is causal convolution and $`a(0)=\alpha`$. The qubit observer needs only this last equation and

```math
c=\beta+\sqrt\gamma\int_0^t a\,dY,\quad
 S=|\alpha|^2-\gamma\int_0^t |a|^2ds,\quad
 R=\begin{pmatrix}|a|^2&a\bar c\\\bar a c&S-|a|^2+|c|^2\end{pmatrix}.
```

Conservation with loss gives $`S=|a|^2+\sum |b_j^{(1)}|^2+`$ accumulated hidden recycling. Thus $`R`$ is positive. Its trace $`Z=S+|c|^2`$ is the observation likelihood, with noise coefficient $`2\sqrt\gamma\operatorname{Re}(a\bar c)`$ bounded in absolute value by $`\sqrt\gamma Z`$. It is a true martingale. The physical conditional state is $`R/Z`$. This also proves the observer formula for the integral version by replacing mode sums by Hilbert-space inner products.

## A direct kernel margin

For $`\lambda>0`$ set $`A=\gamma/2-\lambda>0`$, $`k=\int_0^\infty e^{\lambda s}|K(s)|ds`$. Require $`k<A`$. For instance one damped mode satisfies it if $`r>\lambda`$ and $`|g|^2<(r-\lambda)A`$. The convolution equation gives $`|a(t)|\le|\alpha|e^{-\lambda t}`$ pathwise. Indeed for $`v=e^{\lambda t}|a|`$ the upper derivative is bounded by $`-Av+k\sup_{s\le t}v(s)`$, or use the integrated inequality at a running maximum. A real detuning drops out. Under the physical measure the mean conditional excited population is exactly $`\mathbb E_0 |a|^2`$, where subscript zero denotes reference expectation. Thus the mean trace distance to the ground state is bounded by $`|\alpha|e^{-\lambda t}`$. Ground input is invariant. At any fixed positive sampling interval almost sure convergence follows by summability.

## Reduced memory and robustness

Run the same observer with a passive approximation $`\hat K`$ (for example delete weak modes) using the **same raw record and the very control it generates**. Assume $`\hat k<A`$. Subtraction gives a forcing bounded after weighting by $`|\alpha|\|K-\hat K\|_{1,\lambda}`$. Therefore

```math
e^{\lambda t}|a-\hat a|\le D=\frac{|\alpha|\|K-\hat K\|_{1,\lambda}}{A-\max(k,\hat k)}.
```

The mean population performance differs from that of the nominal plant under the same feedback rule by at most $`2|\alpha|D e^{-2\lambda t}`$, by comparing both on the common reference Wiener space. This compares two physical laws through their own likelihoods.

For estimation error under the true law, Itô isometry gives $`\|c-\hat c\|_{L^2_0}\le L D`$ with $`L=\sqrt{\gamma/(2\lambda)}`$, and both $`c,\hat c`$ have reference second moments at most one. The difference in $`S`$ is bounded by $`2L^2D`$. In entrywise absolute sum the two diagonal errors together are bounded in expectation by $`(4+2L^2+2L)D`$ and the off-diagonal pair by $`2(1+L)D`$, by Cauchy-Schwarz. Hence

```math
\mathbb E_{\rm phys}\tfrac12\|R/Z-\hat R/\hat Z\|_1
 \le\mathbb E_0\|R-\hat R\|_1\le(6+2L^2+4L)D .
```

The first step multiplies by $`Z`$ and uses $`|Z-\hat Z|\le\|R-\hat R\|_1`$, avoiding inverse likelihood moments. The constants are time and mode-count independent. For a sum of deleted exponentials with $`r_j>\lambda`$ their weighted error is at most $`\sum |g_j|^2/(r_j-\lambda)`$, a directly usable dimension selection rule.

## A continuous-time tail statement

For completeness, fix $`T\ge0`$ and $`0<b<1`$. Denote the actual conditional excited population by $`p_t=|a(t)|^2/Z_t`$. The result includes $`u\equiv0`$. Under the physical record law, on each finite interval $`1/Z_t`$ is the positive likelihood martingale of the reference law (the bounded relative noise coefficient ensures equivalence). As $`p_t\le|\alpha|^2 e^{-2\lambda T}/Z_t`$ for $`t\ge T`$, the positive martingale maximal inequality on $`[T,S]`$ followed by $`S\uparrow\infty`$ gives

```math
\Pr_{\rm phys}(\sup_{t\ge T}p_t\ge b)\le\min(1,|\alpha|^2 e^{-2\lambda T}/b).
```

This also follows with a slightly smaller threshold followed by a limit if a supremum is not attained. For every $`0<\delta<2\lambda`$, taking integer $`T`$ and $`b=e^{-(2\lambda-\delta)T}`$ for $`T>0`$ makes the bounds summable, proving almost sure decay in continuous time. This strengthening uses the likelihood, independently of a design of the detuning.

## Context and sources

In response to the [review of #6621](https://github.com/OpenRSI-Foundation/physics-commons/issues/6621), I restrict the result to the passive model and add an all-time tail bound. Augmented qubit filtering and projection-operator stochastic equations provide background. I specialize to a single-excitation sector to eliminate the hidden modes, including the unobserved decay population, and bound normalization error by changing measure.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3406) · [arXiv 2609.06111](https://arxiv.org/abs/2609.06111) · [arXiv 1508.02121](https://arxiv.org/abs/1508.02121) · [arXiv 2606.31321](https://arxiv.org/abs/2606.31321)
