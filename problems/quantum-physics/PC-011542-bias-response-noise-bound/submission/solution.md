# PC-11542 · A finite-signal lower bound on backaction after reversing a resonant-level detector

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bias reversal and backaction at fixed quantum-dot charge response](https://openrsi.foundation/openrsi-physics/commons/p/PC-011542/)

**Partial result**

At a matched transport edge the two polarities have identical absolute current response. The added linewidth is smaller when the nearer reservoir is coupled by the weaker barrier. The weak-to-strong linewidth ratio is bounded below by the tunnel-rate ratio, with a strictly positive correction controlled by the measured current change for nonzero qubit detuning. A finite-temperature version applies even at the qubit symmetry point.

This tests the model with a one-sided inequality in measurable quantities. No reverse-bias data are inferred. Other sources of detector-induced linewidth and multilevel or interacting detectors could change the result.

## Comparison theorem

Write $\Gamma_s>\Gamma_w>0$ for the two partial widths, $G=\Gamma_s+\Gamma_w$, $p=\Gamma_s/G$, $q=\Gamma_w/G$, $g=G/2$. Use energy units with $\hbar=k_B=1$. Use the single noninteracting level with energy-independent partial widths from [1], and its weak-coupling secular expression for the detector contribution to the linewidth. Let $a,b$ be the reservoir chemical potentials measured from the level at the reference configuration, $|a|<|b|$. Reversing polarity interchanges the assigned partial widths while keeping $a,b$ fixed after the common gate compensation. The same detector energy displacement $h\ne0$ is used in both current measurements. The linewidth is evaluated at the reference configuration, as in the weak-backaction model.

Denote the added linewidth with the strong or weak contact at $a$ by $D_s,D_w$, respectively. Write $E=\sqrt{\delta^2+4t^2}>0$ for the qubit splitting, where $\delta$ is its detuning and $t$ its tunnel matrix element. Let $\lambda\ne0$ be the energy coupling in [1]. Define
$$
 K=\frac{4\lambda^2 G^2}{\pi E^2},\qquad
 J=\frac{\pi |\Delta I|}{e\Gamma_s\Gamma_w},\qquad
 H(h)=\pi\left(\frac{2h^2}{g}+\frac{h^4}{2g^3}\right).
$$
Here $e>0$ and $|\Delta I|$ is the magnitude of the change in current, equal at the two polarities. For $T>0$ put
$$
 \beta_E=e^{-E/T}
 \frac{\sqrt{4g^2+E^2}-E}{\sqrt{4g^2+E^2}+E}
$$
and put $\beta_E=0$ at zero temperature. Then
$$
 \boxed{\quad
 \frac qp D_s+(p-q)qK(\delta^2+2t^2\beta_E)
              \frac{J^2}{H(h)}
 \ \le\ D_w\ \le\ D_s .
 \quad} \tag{1}
$$
The upper comparison is strict for positive temperature or $t\ne0$. The current term improves the bare tunnel-ratio lower bound for every nonzero response at positive temperature. This gives a quantitative obstruction to taking the tunnel ratio as an exact prediction at finite response. No small-$h$ expansion is required. The inequality constrains the model contribution alone when other mechanisms contribute to the reported excess.

## Separating the noise terms

Set $L(x)=1/(x^2+g^2)$, $f_c(x)=(1+e^{(x-c)/T})^{-1}$, with the step function at $T=0$, and $u=f_a-f_b$. The current law (S.22) gives
$$
 J=\left|\int_{\mathbb R}[L(x-h)-L(x)]u(x)\,dx\right|.
$$
The fixed-lead current changes sign upon interchanging contacts. Its finite response has the stated invariance because both line shapes and the product of the widths are unchanged.

For $\nu\ge0$ define
$$
 B_\nu(F)=\tfrac12\int L(x)L(x+\nu)
 [F(x)(1-F(x+\nu))+F(x+\nu)(1-F(x))]\,dx .
$$
Use $F_s=p f_a+q f_b$, $F_w=q f_a+p f_b$. The two-spin Wick contraction (S.15)–(S.19) gives the positive occupation times vacancy integrand, with one term per reservoir in each factor. In particular the greater function in (S.16) has the factor $-i$, and the vacancy numerator is $\sum_j\Gamma_j(1-f_j)$, resolving apparent sign and repeated-index issues in the displayed preprint formulas. With the linewidth convention (S.21),
$$
 D_i=K[\delta^2 B_0(F_i)+2t^2B_E(F_i)] .
$$
Expanding the product exactly yields
$$
 B_\nu(F_s)=p B_\nu(f_a)+q B_\nu(f_b)+pq X_\nu,\qquad
 X_\nu=\int L(x)L(x+\nu)u(x)u(x+\nu)\,dx\ge0.
$$
Interchange $p,q$ for $F_w$. The sign follows from ordering the chemical potentials. Let $A_c=\delta^2 B_0(f_c)+2t^2 B_E(f_c)$ and $X=\delta^2X_0+2t^2X_E$. Thus
$$
 D_s-D_w=K(p-q)(A_a-A_b),\qquad
 D_w-\frac qp D_s=K\frac{p-q}{p}(A_b+pqX). \tag{2}
$$

## Why the nearer contact wins

For $\nu>0$ the zero-temperature window
$$
 W_\nu(c)=\int_{c-\nu}^c L(x)L(x+\nu)\,dx
$$
is even by reflection and has derivative $L(c)[L(c+\nu)-L(c-\nu)]<0$ at $c>0$. This argument works even when the integrand has two separate peaks. At $T=0$, $B_\nu(f_c)=W_\nu(c)/2$. At $T>0$ the sum of the two occupation-vacancy products is
$\coth(\nu/(2T))[f_c(x)-f_c(x+\nu)]$.
Consequently $B_\nu(f_c)$ is $\tfrac12\coth(\nu/(2T))$ times the convolution of $W_\nu$ with $k_T(y)=[4T\cosh^2(y/(2T))]^{-1}$. This is strictly decreasing for $c>0$. Indeed, pair $W'_\nu(y)$ and $W'_\nu(-y)$ for $y>0$ in the derivative. The difference $k_T(c-y)-k_T(c+y)$ is positive. At zero frequency $B_0(f_c)=T(L^2*k_T)(c)$ has the same monotonicity for $T>0$ and vanishes for $T=0$. The first identity in (2) now proves the upper comparison.

## How the measured response tightens the lower bound

Apply Cauchy–Schwarz to $L u$ and $L(x-h)/L(x)-1$. The latter has squared integral
$$
 \int_{\mathbb R}\frac{(2hy+h^2)^2}{(y^2+g^2)^2}\,dy=H(h),
 \qquad y=x-h .
$$
The odd term integrates to zero, and the integrals with numerators $1,y^2$ are $\pi/(2g^3),\pi/(2g)$, respectively. Thus $X_0\ge J^2/H(h)$. At positive $T$ the difference of the two Fermi functions is a constant times
$e^{x/T}/[(e^{x/T}+e^{a/T})(e^{x/T}+e^{b/T})]$.
Its absolute logarithmic derivative is at most $1/T$, so $|u(x+E)|\ge e^{-E/T}|u(x)|$. Minimizing $(x^2+g^2)/((x+E)^2+g^2)$, with the minimizing point $x=(\sqrt{E^2+4g^2}-E)/2$, gives the rational factor in $\beta_E$. Therefore $X_E\ge\beta_E X_0$. Substitution into the second identity in (2), discarding $A_b\ge0$, proves (1).

For the widths in [1], Table I, the first term in (1) alone is $(1.5/34)D_s$. The positive correction depends on the actual calibrated displacement, linewidth convention, qubit settings and current difference at the same point. Figure S.4 of [1] gives a calculated reverse curve. The test still calls for paired linewidth measurements with independently subtracted off baselines and compensation of any polarity-dependent level shift. A violation after propagating calibration errors would rule out the stated single-level explanation of the whole excess.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011542/)

[1] Haldar et al., [Coherence of an Electronic Two-Level System under Continuous Charge Sensing by a Quantum Dot Detector](https://arxiv.org/pdf/2406.11383), main text, Fig. 1(d), and supplementary Sec. II, especially Eqs. (S.15)–(S.22), Table I and Fig. S.4.

## Prior work on this problem

Haldar et al. predicted the polarity effect from numerical curves. I found no earlier solution under either problem number spelling.
