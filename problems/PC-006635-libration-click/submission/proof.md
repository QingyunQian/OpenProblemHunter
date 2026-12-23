# Exact herald versus negative-parity boundary for a tapped squeezed libration

Non-Gaussian state preparation by a finite tap with inefficient click heralding and lossy tomography.

For an initially squeezed vacuum I derive the exact dark-click tolerance for negative observed parity, accounting for all multiphonon sectors. The example gives approximately .625 first-excitation fidelity and observed parity below -.49 at a herald probability above .035. Implementation on a confined rotational mode remains open.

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
