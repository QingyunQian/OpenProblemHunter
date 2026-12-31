# PC-3993 · A conditional timing bound for a memoryless two-span frequency-bin relay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preserving broadband timing correlations through a quantum repeater](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

**Partial result**

Under the stated source, propagation, detector and calibration assumptions a postselected two-colour Bell projection relays the phase of the sum of two segment delays. For two 1 km spans the conditional 99% two-way offset error bound is below 0.744 ps for 400,000 accepted events in each of four settings. The nominal total rate is 2,955 fourfold events/s. This is a memoryless benchmark only.

I withdraw the previous full-solution claim. Fixed spools give no heralded release or timing advantage in this postselection protocol and have been removed. The conditional bias and drift bounds are hardware requirements. No device performance, storage capability or repeater gain is established.

## 1. Partial result and open interface question

I give a **conditional, memoryless benchmark** for the end-to-end timing observable in PC-3993. A Bell projection produces an interference term in the endpoint records. A coarse envelope and two beat frequencies resolve its wraps. Under the explicit tolerances below the two-way offset error is below 0.744 ps with at least 99 percent probability for the stated sample size.

A fixed delay merely translates the time tags in this model. Once its known phase and group delay are subtracted, it provides no heralded or on-demand release advantage. Removing it reduces loss. I therefore remove every spool. Optical storage time is zero. Demonstrating a memory or conversion interface with the necessary acceptance, survival, delay stability and release after heralding remains open. The numerical values below are assumptions and model outputs.

Use independent sources at the sending terminal $A$ and the relay $R$. In each successful trial they emit the states
$$
 \frac{|0,1\rangle+|1,0\rangle}{\sqrt2}
$$
on $(A,R_1)$ and $(R_2,B)$, respectively. Here 0 and 1 are the lower and upper frequency packets centered on either side of the same telecom carrier. Use interleaved trials with centre separations $f=8$ and $40$ GHz. In either packet the normalized amplitude at offset $\nu$ from its centre is
$$
 g(\nu)=B^{-1/2}\cos(\pi\nu/(2B))\,\mathbf1_{|\nu|\le B},
 \qquad B=1\ {\rm GHz}.
$$
The occupied width per bin is 2 GHz and the required outer span is 42 GHz. The two wave packets are orthogonal. Both colours propagate through each link. A single 2 GHz passband would destroy the signal. The mechanism is beating, with a coarse envelope and auxiliary separation to resolve ambiguity.

## 2. Relay schedule and phase transport

For the forward direction take two consecutive 1 km segments, each with 5 microseconds propagation time and 0.2 dB loss. Nominal times in microseconds from launch are used for routing and slot association.

| Channel | Schedule | Fibre |
|---|---|---|
| Local $A$ | detect at 0 | 0 km |
| $A$ to $R_1$ | arrive at 5 | 1 km |
| $R_2$ | emit at 5 and interfere locally | 0 km |
| $R$ to $B$ | emit at 5, detect at 10 | 1 km |

A 50:50 beamsplitter with colour-resolved detection, keeping opposite colours at opposite outputs, implements the projection onto $(|1,0\rangle-|0,1\rangle)/\sqrt2$ [2] for matched packets. The two accepted output patterns give the same projector. With 1 microsecond processing, the success flag is available locally at 6 and at both ends at 11. Both endpoint detections precede the remote flag. Only digital tags must be retained through notification with an appropriate margin. The flag selects records by slot. Measurements on separate arms commute, so the conditional joint probabilities can be calculated with the relay projection first even when the local detection precedes it.

The reverse direction exchanges $A$ and $B$, using the same segments in reverse. Relabel the sending end as the local arm and the other as the receiving arm for each direction. Trials are pipelined, with direction isolation, known nominal propagation and slot labels. The assumed clock range, source synchronization, slot leakage and residual errors are specified below.

Let each arm $j=A,1,2,B$ have conditional one-photon transfer $e^{i\omega\tau_j}$ up to a common phase and scalar attenuation. This is a specified dispersion-equalized transfer over the two windows. It can be realized in the model by compensating the measured nonlinear part of spectral phase with a fixed spectral mask. Its extra loss is included below. The two surviving strings on $(A,1,2,B)$ are $0101$ and $1010$. Their relative phase is
$$
 2\pi f D,\qquad D=\tau_1+\tau_B-\tau_A-\tau_2.
$$
Indeed high minus low contributes $2\pi f$ on each changed arm with its corresponding sign. Each history has amplitude magnitude $1/(2\sqrt2)$, so the clean conditional probability before losses is $1/4$. Both source launch times cancel in the phase because each alternative at each source has the same total centre frequency. The endpoint vector is proportional to
$$
 e^{2\pi i f D}|0,1\rangle-|1,0\rangle .
$$
The two fibre segments have **the same sign** in $D$, giving a nominal value of $+10$ microseconds. Relay time stamps can now be discarded. Without the coherent middle projection the two end marginals are independent and the fine timing harmonics below vanish.

We use the following residual model. Balance the two amplitudes, and let the off-diagonal visibility after propagation, interference and tracing hidden modes be $V\ge0.94$ with a calibrated phase. For instance a relative delay $a$ of the two idler envelopes multiplies coherence by the squared overlap $|\int |g(\nu)|^2e^{2\pi i\nu a}\,d\nu|^2\ge\cos^2(2\pi B|a|)$ for small $a$. A 5 ps mismatch is therefore within the visibility allowance. Relay synchronization can use a coarse arrival pilot. It need not be known by the endpoint estimator. Phase errors in the *centres* count as delays below. The model requires matched residual packet shapes after equalization. Uncontrolled dispersion across the bins or loss of relative phase is not harmless.

## 3. Endpoint time tags and the phase estimator

For direction $\sigma=\pm1$, let $d$ be the receiving minus local time tag after subtracting the nominal $+10$ microseconds and calibrated instrumental delays. Write
$$
 x_\sigma=x_{\rm common}+\sigma\theta+c_\sigma ,
 \qquad |c_+-c_-|\le 0.20\ {\rm ps}.
$$
Here $\theta$ is the offset of clock $B$ from $A$ at the reference epoch. The common residual delay cancels. The fixed differential allowance comprises at most 0.10 ps of residual directional link asymmetry and 0.10 ps of differential local, relay-port and detector delay after calibration. These are bounds on the combined directional differences. They are not per-component allowances. The corresponding contribution to the two-way bias is at most 0.10 ps.

For each clean accepted event allow a further error $h$ with $|h|\le0.10$ ps on the entire path and relative timebase over acquisition. This includes uncorrected propagation changes between interleaved slots and clock drift relative to the reference epoch. Let $s$ be the envelope arrival mismatch with $|s|\le5$ ps and let $\xi_f$ be the residual phase error expressed as delay, with $|\xi_f|\le0.10$ ps at each separation. These errors may vary from event to event. All bounds are **conditional specifications**, including the assumed stability through the last accepted record. A common-clock characterization of ports, an independent bound on link asymmetry and an over-run bound on drift would be needed to certify them. Link reciprocity cannot calibrate unequal local optical paths [1]. In particular the forward and reverse 3 km local spools in the earlier design could drift separately. I withdraw the tolerance for that design. Neither local spool is present here.

Suppress the direction subscript on $x$. Conditional on true events, before detector jitter the joint distribution for the endpoint envelope coordinates $a,b$ is
$$
 q(a)q(b)\,[1-V\cos(2\pi f(b-a+s-\xi_f))],\qquad
 d=x+h+s+b-a,
$$
where $q=|\widehat g|^2$ uses frequency in cycles per second. This follows by squaring the two amplitudes. The relative sign gives the dip. The characteristic function of $q$ is the real autocorrelation
$$
 C(y)=(1-u)\cos(\pi u)+\sin(\pi u)/\pi,
 \quad u=|y|/(2B)\le1 ,
$$
and is zero for $u>1$. This follows by integrating the overlapping cosines. In particular the joint distribution is normalized exactly.

Assume independent zero-mean Gaussian jitter of 4 ps rms on each end including time tagging. With $J(y)=\exp[-(2\pi y\,4\,{\rm ps})^2]$ the exact characteristic functions conditional on the residual errors are
$$
 \begin{aligned}
 \mathbb E e^{2\pi i y d}&= C(y)^2 J(y)\,e^{2\pi i y(x+h+s)}
       &&(y=0.1\ {\rm GHz}),\\
 -\mathbb E e^{2\pi i f d}&=(V/2)J(f)\,e^{2\pi i f(x+h+\xi_f)}
       &&(f=8,40\ {\rm GHz}).
 \end{aligned}
$$
All unshown sidebands vanish by support. Thus launch mismatch affects only the coarse observable. The fine signal tracks $x+h+\xi_f$ when no information from the pair-production trigger times is used. This two-way scheme does require reciprocal propagation and stable calibrated apparatus delays [1].

Take the argument of the sample mean of each indicated signed phasor, divide by $2\pi$ times its frequency, and use the lift nearest the preceding estimate. Start at zero with a coarse range $|x|\le3$ ns after conventional slot assignment and nominal path subtraction. The 0.1 GHz estimate uses the 8 GHz data. The two directions give $x_+,x_-$. The clock offset is estimated as half the difference of their final lifts. Under the specified fixed differential bound, half the difference of the true targets differs from the clock offset by at most 0.10 ps. Drift and phase errors enter the lifting budget separately.

## 4. Rate and finite-sample confidence

Take a total 10 MHz trial rate divided equally among directions and separations. Require an independent single-pair probability $p=0.10$ per source per trial and net transmission times detection $a=0.60$ **per photon before the explicit fibre loss**, including spectral equalization, coupling and readout. The nominal fourfold probability in the clean model is
$$
 P_{\rm good}=p^2 a^4\,10^{-0.2(2)/10}/4 .
$$
Only the two 1 km links contribute. The rate is 2954.92 fourfolds/s or 738.73/s per setting. Removing the original 4.6 km of aggregate delay fibre multiplies the rate by $10^{0.2(4.6)/10}=1.23595$ with all other efficiencies held fixed. The nominal time for $400000$ records per setting is about 541.5 s. Acquisition proceeds until the required counts are reached, with no claim of a time deadline. The 100 ns spacing assumes adequate pipelining and digital tag storage.

A sufficient error budget is probability at most $10^{-6}$ of multiple pairs at each triggered source and independent spurious-click probability at most $10^{-6}$ in each of six gated detectors. The absolute probability of a spoiled slot is bounded by
$$
 2\cdot10^{-6}+6\cdot10^{-6}p^2+15\cdot10^{-12}
$$
for multipairs, any spurious event with two single pairs, and two or more spurious events when there are fewer than four real photons. This is conservative since many such events are rejected. Writing $F$ for this upper bound gives $F/P_{\rm good}<0.0070$. If only spoiled slots can change acceptance or contaminate the clean model, even $F/(P_{\rm good}-F)$ is below one percent. This calculation illustrates the scale of the source requirements. The timing theorem directly assumes an independent mixture per accepted record with at most one percent arbitrary contamination, including leakage, misassigned slots and any residual selection effects. In particular the clean component must have the distribution in §3. A raw bright down-converter cannot be assumed to meet this specification. The clean Bell fidelity relative to its actual phased target before jitter is $(1+V)/2\ge0.97$.

Use $N=400000$ accepted records for each of the four direction and separation combinations. Condition on the accepted slot indices and on fixed profiles of the residual errors. Assume independent records within each setting, possibly with different individual means. For each of six complex means the real and imaginary parts are in $[-1,1]$. Hoeffding's inequality and a union bound give simultaneous complex error at most
$$
 r=\sqrt{4\ln(24/0.01)/N}
$$
with probability at least 99 percent. The means need not be independent of each other. For the coarse observable put $e_y=5.10$ ps and for the two fine observables put $e_y=0.20$ ps. Each signed clean mean lies within angle $2\pi y e_y<\pi/2$ of $e^{2\pi i y x}$. Thus their positively weighted sum stays in that sector. Its projection on the target direction gives a magnitude lower bound even with varying errors. Define
$$
 m_y =
 \begin{cases}
 C(y)^2J(y)\cos(2\pi y e_y), & y=0.1\ {\rm GHz},\\
 (0.94/2)J(y)\cos(2\pi y e_y), & y=8,40\ {\rm GHz}.
 \end{cases}
$$
The clean contribution to the mean has magnitude at least $(1-\epsilon)m_y$ for $\epsilon=0.01$. The contamination adds a vector of length at most $\epsilon$. Adding the sampling radius gives a disk of radius $r+\epsilon$ around the clean contribution. Its tangent from zero bounds the additional time error, on the correct lift, by
$$
 b_y=\frac{1}{2\pi y}\arcsin\frac{r+\epsilon}{(1-\epsilon)m_y}.
$$
The total distance from $x$ is at most $b_y+e_y$. In ps the three $b_y$ are approximately 30.99478, 0.83825 and 0.44368. The sufficient lift tests are
$$
 3000+b_{0.1}+10<5000,\qquad
 b_{0.1}+b_8+10<62.5,\qquad
 b_8+b_{40}+1<12.5 .
$$
Each right side is half the new period. The left sides round the deterministic allowances upward. Hence at each step the nearest lift is correct. In the half-difference the two simultaneous statistical errors cost at most $b_{40}$, the fixed differential bias costs 0.10 ps, drift costs 0.10 ps and the residual spectral phase costs 0.10 ps. Thus the conditional 99 percent bound is $b_{40}+0.30$ ps, below 0.744 ps.

## 5. End-to-end synthetic experiment and limitations

The verification code first projects the two independent pairs in complex amplitudes, including four unequal delays, and checks the phase and success probability. It then samples the postselected endpoint times. In $u=2Bt$ coordinates their single-packet density is $\tfrac12[\cos(\pi u)/(\pi(1/4-u^2))]^2$. The sampler uses a Cauchy proposal of scale one with envelope factor six. For $|u|\le1$ the Fourier integral is bounded by its value $4/\pi$ at zero, and outside that interval the rational envelope suffices. Accepting with probability $(1-V\cos(2\pi f(b-a)))/2$ implements the relay interference for matched arrival. The simulation uses $s=\xi_f=0$, independent jitter, 0.9 percent outlier probability, a common path residual of 873.7 ps, $c_\sigma=\sigma\,0.08$ ps and $h=\sigma\,0.09$ ps. The code estimates the unknown offset using only the time differences. The true offset is used for generation and final scoring. The synthetic run illustrates one case. The confidence bound in §4 covers the stated ranges.

The simulated offset is 1618.36712 ps for a true offset of 1618.2 ps. This tests the estimator for one specified distribution. None of these checks demonstrates preservation or reconstruction across storage. To address the full problem one must supply a physical memory or conversion model, quantify bandwidth, loss, admissible storage time and delay uncertainty through heralded retrieval, and repeat the end-to-end budget with those effects included.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243), on timing bandwidth, repeater bottlenecks and detector requirements. [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) on reciprocal delay cancellation.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485). These establish the two-colour relay primitive, not this timing budget.
