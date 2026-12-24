# Exact herald versus negative-parity boundary for a tapped squeezed libration

Thermal input, multiphonon heralds and the raw parity threshold after loss in a proposed libration experiment.

For squeezed thermal input the exact threshold follows by a two-variance generating function. At occupation .04 the illustrative first-excitation fidelity is .518, parity −.298 and dark-click ceiling .01483. Squeezing and 90 percent parity readout are hypothetical.

## Protocol and boundary

Use one small-angle harmonic libration, prepared in a squeezed vacuum of parameter $q=\tanh s\in(0,1)$. Its number generating function is $G(x)=\sqrt{(1-q^2)/(1-q^2 x^2)}$ by the even-number squeezed coefficients. Couple to a vacuum optical mode through a red-sideband beam splitter with transferred fraction $r$ and retained fraction $t=1-r$. Accept a click with detection efficiency $e$ and independent dark probability $d$. Conditional on input number, the splitter partitions quanta binomially. Subtract the zero-count contribution to obtain the unnormalized retained generating function

$$H(x)=G(tx+r)-(1-d)G(tx+r(1-e)).$$

Input number coherences do not enter this diagonal measurement. Thus success is $H(1)$ and first-excitation fidelity $H'(0)/H(1)$. The subtraction retains every multiple-transfer event.

Suppose subsequent number tomography has pure-loss transmission $l$. Its observed parity is $H(1-2l)/H(1)$. This is negative exactly when

$$d<1-\frac{G(t(1-2l)+r)}{G(t(1-2l)+r(1-e))}.$$

A positive tolerance exists precisely when $2t(2l-1)>r(2-e)$ for $re>0$, by comparing squared arguments. Negativity after loss excludes every Gaussian mixture before loss since a Gaussian loss channel preserves Wigner positivity. The criterion uses a raw sign, avoiding unstable inverse tomography.

For $q=.5,r=.15,e=.8,d=10^{-4},l=.9$ the check compares the generating functions with a finite sum of exact multinomial probabilities. The uncounted input probability bounds the unnormalized parity error by the same amount. In a real test assign all unresolved high-number outcomes plus one for a conservative upper estimate. For $N$ independent heralds the one-sided bounded-variable margin at error probability $\alpha$ is $\sqrt{2\log(1/\alpha)/N}$. Calibrate dark clicks on pump-off trials and exclude optical false coincidences correlated with the retained mode. The oscillator description also requires angular spreads small compared with the trapping basin.

## Sources

[Physics Commons PC-6635](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6635) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/331.json)

Background abstract — High-purity quantum optomechanics at room temperature (https://arxiv.org/abs/2412.14117)

## Finite initial occupation

[Wenger, Tualle-Brouri and Grangier, PRL 92, 153601 (2004)](https://arxiv.org/abs/quant-ph/0402192) already consider a tapped squeezed mode, inefficient clicks and dark events. [Hong et al.](https://arxiv.org/abs/1706.03777) demonstrate optomechanical heralding and phonon antibunching. The contribution here is the explicit allowable dark probability for a negative **post-loss parity** with all input number sectors, evaluated for a thermal libration benchmark. The example assumes a hypothetical squeezing operation and a hypothetical 90 percent number-resolved parity channel. Neither is implied by sideband cooling.

Use $s=\operatorname{arctanh}q$ and thermal occupation $n$ before squeezing. For vacuum variance one half the principal variances are $V_\pm=(n+1/2)e^{\pm2s}$. Put $b_\pm=V_\pm-1/2$. Replace the vacuum generating function everywhere by

$$G(x)=\prod_{\pm}[1+b_\pm(1-x)]^{-1/2},\qquad
G'(x)=\frac{G(x)}2\sum_\pm\frac{b_\pm}{1+b_\pm(1-x)}.$$

For $0\le x<1$, $(1-x)x^{\hat n}$ is a normalized thermal state of variance $(1+x)/(2(1-x))$. Integrating its Gaussian Wigner function against that of the squeezed state gives the reciprocal square root of the determinant of the summed covariances. Dividing by $1-x$ gives the displayed product. Analyticity gives negative arguments inside the unit disk. The ratio threshold above remains exact with this replacement. The simpler squared-argument sign test is specific to a pure squeezed vacuum.

At the [reported librational occupation](https://arxiv.org/abs/2412.14117) $n=.04$ and the same illustrative settings as above, the herald probability is .042638, conditional one-phonon fidelity .51753, measured parity −.29789 and critical dark probability .014826 per trial. At $n=.03,.05$ the thresholds are .015886 and .013791 respectively. Cooling and squeezing must be characterized separately. Excess heating, correlated dark clicks and misclassification beyond independent loss would invalidate this evaluation.

[Analytic and truncated Fock check](thermal.py) · [Output](../thermal.txt).
