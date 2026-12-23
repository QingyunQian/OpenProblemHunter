# PC-15018 | A bounded witness using only threshold readouts

This is a conditional detection protocol and sensitivity theorem. All numbers below are design examples. There is no observation of a nonclassical gravitational signal here.

## Same receiver under both hypotheses

Use a cooled harmonic quadrupole mode $b$. Linear tidal coupling in the detector frame is proportional to $R_{0i0j}(t)Q^{ij}$ with the responsive quadrupole linear in $b+b^\dagger$. In the resonant passive regime the quantized coupling to a matched wave packet $a$ is a passive two-mode transfer, e.g. $H_I/\hbar=g(t)(a b^\dagger+a^\dagger b)$ in a rotating frame for real $g$. Then $b_{\rm out}=b_{\rm in}\cos\theta-i a_{\rm in}\sin\theta$ with $\theta=\int g\,dt$. An orthogonal vacuum port models further passive loss. With a prescribed classical wave the receiver undergoes a displacement, since the commutator of linear classical drives is a scalar. A ground state becomes coherent, even for a complicated waveform. Thermal background expressible as a random displacement can be absorbed into the classical mixture.

After disconnecting the wave, **split the receiver excitation**, not the wave in space, between two modes using a calibrated passive mixer with vacuum ancilla. Read each with a threshold counter. This enforces a common input for both arms. Balance effective efficiencies by attenuating the stronger arm. Include inefficiency before ideal thresholding. At fixed classical displacement the two output states are product coherent states. The no-dark click probability $p=1-\exp(-\lambda)$ is common, with $\lambda$ the mean detected excitation per arm. Arbitrary pulse-to-pulse fluctuations, nonstationary intensity and phase, and classical memory are allowed.

Let $X,Y$ be the raw binary clicks. For independent false-positive probabilities $d_i$ and true-click reporting probabilities $s_i>d_i$, set

$$
U=(X-d_1)/(s_1-d_1),\qquad V=(Y-d_2)/(s_2-d_2).
$$

Then conditionally $E U=E V=p$ and $E UV=p^2$. The threshold response already includes saturation at one click. This avoids treating the discrete detector itself as a source of sub-Poisson evidence.

## A test valid without identically distributed pulses

Fix $a_0$ in $[0,1]$ before taking the test data, and score **every** window including the double blanks by

$$
W=a_0(U+V)-UV-a_0^2.
$$

At each fixed classical drive the expected score is $-(p-a_0)^2\le0$. Thus all classical mixtures satisfy the same bound conditional on past records. If ideal arms have $|p_1-p_2|\le b$, the expectation is $-((p_1+p_2)/2-a_0)^2+(p_1-p_2)^2/4\le b^2/4$. This gives a direct tolerance for imbalance. A relative mean mismatch $\lambda_2=(1+\delta)\lambda_1$, $|\delta|\le r<1$, for instance gives $b\le r/[e(1-r)]$ by maximizing $\lambda e^{-(1-r)\lambda}$.

Let $R$ be the range of the four possible scores. Allow total variation error at most $\epsilon$ **per conditional joint readout law** from the calibrated model. This includes residual crosstalk, miscalibration and bounded nonlinearity. The score shift is at most $\epsilon R$. For a fixed number $N$ of windows reject when

$$
\overline W>b^2/4+\epsilon R+R\sqrt{\log(1/\alpha)/(2N)}.
$$

Indeed the centered conditional log moment generating function is at most $t^2R^2/8$ by the bounded-variable Hoeffding lemma. Iteration and optimization over $t$ give type-I probability at most $\alpha$. If calibration itself fails with probability $\gamma$, the total guarantee is $\alpha+\gamma$. Optimizing $a_0$ on these same data without a trials penalty would invalidate the test.

## A signal and a quantitative budget

A single incident graviton in the matched mode with vacuum elsewhere produces one recorded excitation before reporting noise with total probability $\eta$, including transfer, mode matching and losses. In a balanced receiver the ideal click probabilities are $\eta/2,\eta/2$ and the joint probability is zero. This follows by applying the passive transformation to one creation operator. Independent reporting errors cancel in the first and mixed moments of $U,V$. Consequently $E W=a_0\eta-a_0^2$ and the choice $a_0=\eta/2$ gives $\eta^2/4$. For an imperfect source vacuum admixture can be included in $\eta$. More generally the test needs $a_0(p_1+p_2)-p_{12}-a_0^2$ to exceed the error floor. Multiparticle contamination enters directly through $p_{12}$.

If the balanced single-quantum alternative has up to the same TV error, define $G=\eta^2/4-b^2/4-2\epsilon R$. For $G>0$, applying the same tail estimate in the other direction gives miss probability at most $\beta$ whenever

$$
N\ \ge\ \frac{R^2}{2G^2}
(\sqrt{\log(1/\alpha)}+\sqrt{\log(1/\beta)})^2 .
$$

For the illustrative $\eta=1/5$, $s_i=1$, $d_i=1/100$, $\epsilon=10^{-4}$, $b=0$, the range is $10/11$ and $G=27/2750$. For both errors $0.01$, [check.py](check.py) gives 78,964 windows. This chosen transfer efficiency is **not** a sensitivity estimate for a present gravitational antenna. At small $\eta$ even fixed calibration error can make the guarantee vacuous. With negligible slack the conservative budget scales as $\eta^{-4}$ at fixed readout contrast.

## Attribution conditions

Preselect windows from an independent timing channel, reset and verify the two input modes, randomize blind sham and off-resonance controls, inject calibrated classical forces through the same quadrupole response, and bound false coincidences, anticorrelated readout vetoes and leakage from other quantized drives. A calibrated upper bound must cover the full accepted drive range. Out-of-range probability must be charged to the error budget, not discarded based on clicks. A finite collection of calibration pulses alone cannot prove a uniform error bound without a validated response model. For attribution one needs independent exclusion or a quantitative budget for nongravitational nonclassical inputs and detector-generated squeezing or blockade. If these controls fail, a positive score rejects the combined null only. No classical waveform data establish availability of the proposed nonclassical source.

See [graviton detection](https://arxiv.org/abs/2308.12988), [classical drive caveat](https://arxiv.org/abs/2408.00094) and [number-resolving detector proposals](https://arxiv.org/abs/2611.40959). The addition here is a bounded conditional test with explicit imbalance, reporting, calibration and finite-window allowances.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
