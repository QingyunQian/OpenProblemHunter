# PC-3993 · A heralded two-span frequency-bin relay with an explicit timing budget

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preserving broadband timing correlations through a quantum repeater](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

**Full solution**

A two-colour Bell projection at the relay transmits the sum of the segment delays to a coherence between the endpoint photons. Two frequency separations and a coarse envelope resolve phase wraps. For two 1 km segments and the specified buffer, source, detection and reciprocity tolerances, the joint finite-sample 99% bound on clock offset is 0.744 ps rounded up, including 0.30 ps of residual delay and phase allowance. No classical message time or source trigger time enters the fine estimate.

This is a theoretical construction with simulated quantum detection records and explicit hardware tolerances. It is not an experimental report. The delay memory is fixed-time and lossy. No repeater rate advantage, asynchronous queue or uncalibrated absolute time transfer is claimed.

## 1. Scope of the construction

Here is an existence result under an explicit optical channel model. The memory is a pair of matched optical delay lines with herald-controlled routing. The point is to preserve the **separation** of two narrow colour modes rather than store every frequency in a continuous broadband pair. Detection is local at the endpoints and only events selected by the middle station enter the clock estimate. This is a short-link design, not a long-distance rate comparison or a report of an experiment. The numbers below are component specifications, not performance inferred by combining published best records.

Use independent sources at the sending terminal $A$ and the relay $R$. In each successful trial they emit the states
$$
 \frac{|0,1\rangle+|1,0\rangle}{\sqrt2}
$$
on $(A,R_1)$ and $(R_2,B)$, respectively. Here 0 and 1 are the lower and upper frequency packets centered on either side of the same telecom carrier. Use interleaved trials with centre separations $f=8$ and $40$ GHz. In either packet the normalized amplitude at offset $\nu$ from its centre is
$$
 g(\nu)=B^{-1/2}\cos(\pi\nu/(2B))\,\mathbf1_{|\nu|\le B},
 \qquad B=1\ {\rm GHz}.
$$
The occupied width per bin is 2 GHz and the required outer span is 42 GHz. The two wave packets are orthogonal. A matched buffer can also be implemented as two narrow paths with calibrated relative phase. In the design here a single low-loss fibre carries both. A single 2 GHz passband would destroy the signal. The mechanism is beating, with a coarse envelope and auxiliary separation to resolve ambiguity.

## 2. Relay, storage and phase transport

For the forward direction take two consecutive 1 km segments, each with 5 microseconds propagation time and 0.2 dB loss. Delay spools have the same nominal characteristics. The following timing is in microseconds from a sending launch, **used for operation only**.

| Channel | Schedule | Total fibre |
|---|---|---|
| Local $A$ | store to 15 | 3 km |
| $A$ to $R_1$ | arrive 5, store to 7 | 1.4 km |
| $R_2$ | emit near 5, store to 7 | 0.4 km |
| $R$ to $B$ | emit near 5, store to 9, arrive 14 | 1.8 km |

Use a 50:50 beamsplitter at the relay with colour-resolved detection, keeping opposite colours at opposite outputs. This projects onto $(|1,0\rangle-|0,1\rangle)/\sqrt2$ [2]. With 1 microsecond processing the herald is available locally at 8 and at both ends by 13. Thus the outbound memory can switch on that result and the local photon is held through the round trip. This is a single-swap, pipelined, fixed-time repeater using both generated pairs in the same slot. There is no waiting for an arbitrarily late link. The reverse trial exchanges the end roles and traverses the same two fibre segments in reverse. Trials in distinct time slots may use separate calibrated ports and directional separation.

Let each arm $j=A,1,2,B$ have conditional one-photon transfer $e^{i\omega\tau_j}$ up to a common phase and scalar attenuation. This is a specified dispersion-equalized transfer over the two windows. It can be realized in the model by compensating the measured nonlinear part of spectral phase with a fixed spectral mask. Its extra loss is included below. The two surviving strings on $(A,1,2,B)$ are $0101$ and $1010$. Their relative phase is
$$
 2\pi f D,\qquad D=\tau_1+\tau_B-\tau_A-\tau_2.
$$
Indeed high minus low contributes $2\pi f$ on each changed arm with its corresponding sign. Each history has amplitude magnitude $1/(2\sqrt2)$, so the clean conditional probability before losses is $1/4$. Both source launch times cancel in the phase because each alternative at each source has the same total centre frequency. The endpoint vector is proportional to
$$
 e^{2\pi i f D}|0,1\rangle-|1,0\rangle .
$$
The two fibre segments have **the same sign** in $D$. Relay time stamps can now be discarded. Without the coherent middle projection the two end marginals are independent and the fine timing harmonics below vanish.

We use the following residual model. Balance the two amplitudes, and let the off-diagonal visibility after storage, interference and tracing hidden modes be $V\ge0.94$ with a calibrated phase. For instance a relative delay $a$ of the two idler envelopes multiplies coherence by the squared overlap $|\int |g(\nu)|^2e^{2\pi i\nu a}\,d\nu|^2\ge\cos^2(2\pi B|a|)$ for small $a$. A 5 ps mismatch is therefore within the visibility allowance. Relay synchronization can use a coarse arrival pilot. It need not be known by the endpoint estimator. Phase errors in the *centres* count as delays below. The model requires matched residual packet shapes after equalization. Uncontrolled dispersion across the bins or loss of relative phase is not harmless.

## 3. Endpoint time tags and the phase estimator

For one direction let $d$ be the receiving minus local time tag with the nominal $-1$ microsecond path combination subtracted. Write $x$ for the residual group-delay combination plus the signed clock offset, including calibrated fixed delays. Write $s$ for the envelope arrival mismatch, $|s|\le5$ ps. Let $\xi_f$ denote residual timing-equivalent phase error at each separation with $|\xi_f|\le0.10$ ps. Conditional on true events, before detector jitter the joint distribution for the endpoint envelope coordinates $a,b$ is
$$
 q(a)q(b)\,[1-V\cos(2\pi f(b-a+s-\xi_f))],\qquad
 d=x+s+b-a,
$$
where $q=|\widehat g|^2$ uses frequency in cycles per second. This follows by squaring the two amplitudes. The relative sign gives the dip. The characteristic function of $q$ is the real autocorrelation
$$
 C(y)=(1-u)\cos(\pi u)+\sin(\pi u)/\pi,
 \quad u=|y|/(2B)\le1 ,
$$
and is zero for $u>1$. This follows by integrating the overlapping cosines. In particular the joint distribution is normalized exactly.

Assume independent zero-mean Gaussian jitter of 4 ps rms on each end including time tagging. With $J(y)=\exp[-(2\pi y\,4\,{\rm ps})^2]$ the exact characteristic functions are
$$
 \begin{aligned}
 \mathbb E e^{2\pi i y d}&= C(y)^2 J(y)\,e^{2\pi i y(x+s)}
       &&(y=0.1\ {\rm GHz}),\\
 -\mathbb E e^{2\pi i f d}&=(V/2)J(f)\,e^{2\pi i f(x+\xi_f)}
       &&(f=8,40\ {\rm GHz}).
 \end{aligned}
$$
All unshown sidebands vanish by support. Thus launch mismatch affects only the coarse observable. The fine signal still gives $x$ when no information from the pair-production trigger times is used. This two-way scheme does require reciprocal propagation and stable calibrated apparatus delays [1].

Take the argument of the sample mean of each indicated signed phasor, divide by $2\pi$ times its frequency, and use the lift nearest the preceding estimate. Start at zero with a coarse range $|x|\le3$ ns after conventional slot assignment and nominal path subtraction. The 0.1 GHz estimate uses the 8 GHz data. The two directions give $x_+,x_-$. The clock offset is estimated as half the difference of their final lifts. If the residual directional path delays differ by at most 0.40 ps, the residual offset due to nonreciprocity is at most 0.20 ps. Reserve another 0.10 ps for the high-frequency phase terms. These are actual stability requirements over acquisition, including port asymmetry, drift, calibration and timebase error. One can use interleaving, thermally controlled reciprocal spools and independent calibration of directional delays. A relay unable to meet these tolerances does not have this guarantee.

## 4. Rate and finite-sample confidence

Take a total 10 MHz trial rate divided equally among directions and separations. Require an independent single-pair probability $p=0.10$ per source per trial and net transmission times detection $a=0.60$ **per photon before the explicit fibre loss**, including memory insertion and readout optics. The clean coincidence probability is
$$
 P_{\rm good}=p^2 a^4\,10^{-0.2(6.6)/10}/4 .
$$
This is the four-detection rate including the herald, not the two-fold rate at the beamsplitter. The buffer loss over its whole residence time is charged as propagation. Take independent trials with slot sorting. A sufficient error budget is probability at most $10^{-6}$ of multiple pairs at each triggered source and independent spurious-click probability at most $10^{-6}$ in each of six gated detectors. The absolute probability of a spoiled slot is bounded by
$$
 2\cdot10^{-6}+6\cdot10^{-6}p^2+15\cdot10^{-12}
$$
for multipairs, any spurious event with two single pairs, and two or more spurious events when there are fewer than four real photons. This is conservative since many such events are rejected. The resulting allowance is under one percent of the clean coincidences. More generally the specification used below is at most one percent arbitrary contamination among accepted records, including slot leakage and nonideal routing. This is a demanding source specification and it must be checked independently. A raw bright down-converter cannot be assumed to meet it. In the model the uncontaminated component has Bell overlap $(1+V)/2$ before endpoint jitter. Even assigning zero overlap to all the contamination gives a lower bound $(1-0.01)(1+0.94)/2$ on the overlap for a two-qubit mixture, above the separability threshold $1/2$.

For the probability statement use independent accepted trials in each stream, sampled from a fixed mixture of the clean law with a contaminant of any distribution of mixture weight at most one percent. This bound is on the conditional probability of contamination. It does not require an empirical cap in every sample. The powered gates, timing window and photon statistics must realize this conditional law. An adversarial replacement selected after inspecting all the clean data would be a different model.

Use $N=400000$ accepted records for each of the four direction and separation combinations. For each of six complex means the real and imaginary parts are in $[-1,1]$. Hoeffding's inequality and a union bound give simultaneous complex error at most
$$
 r=\sqrt{4\ln(24/0.01)/N}
$$
with probability at least 99 percent. The means need not be independent of each other. For contamination at most $\epsilon=0.01$, the ideal phasor of magnitude $m$ contributes at least $(1-\epsilon)m$, and the remainder shifts its complex value by at most $\epsilon$. The time error relative to the appropriate uncontaminated phase, after taking the correct lift, is at most
$$
 b_y=\frac{1}{2\pi y}
 \arcsin\frac{r+\epsilon}{(1-\epsilon)m_y},
 \qquad m_{0.1}=C(y)^2J(y),\qquad m_f=(0.94/2)J(f).
$$
The verifier checks the successive margins against half-periods of 5000, 62.5 and 12.5 ps. In the middle comparison it reserves 10 ps for the envelope and phase shifts combined, and 1 ps between the two fine measurements. The final bound for half the difference is $b_{40}+0.30$ ps since the two statistical errors are bounded simultaneously, with no square-root improvement assumed. The output gives 2,390.81 clean coincidences per second in total, 597.70 per stream and 669.23 seconds nominal acquisition. The three error bounds are 30.995, 0.839 and 0.444 ps rounded upward. Thus the two-way 99% bound is **0.744 ps** including the 0.30 ps systematic allowance.

## 5. End-to-end synthetic experiment and limitations

The verification code first projects the two independent pairs in complex amplitudes, including four unequal delays, and checks the phase and success probability. It then samples the postselected endpoint times. In $u=2Bt$ coordinates their single-packet density is $\tfrac12[\cos(\pi u)/(\pi(1/4-u^2))]^2$. The sampler uses a Cauchy proposal of scale one with envelope factor six. For $|u|\le1$ the Fourier integral is bounded by its value $4/\pi$ at zero, and outside that interval the rational envelope suffices. Accepting with probability $(1-V\cos(2\pi f(b-a)))/2$ implements the relay interference for matched arrival. Independent jitter, tagged outliers, a common path residual, and opposite calibration shifts are added. The code estimates the unknown offset using only the time differences. The true offset is used for generation and final scoring. The seeded synthetic run recovers 1618.367 ps for an imposed 1618.200 ps offset, with 0.167 ps absolute error to the displayed precision. The run illustrates one case. The confidence bound in §4 covers the stated ranges.

The apparatus is a finite-delay repeater and does not claim asynchronous long-haul operation. High visibility, equalization, clock rate alignment, a coarse acquisition window, and sub-picosecond reciprocity are substantive requirements. The result shows how a spectrally sparse interface can transmit the timing observable and exactly how much imperfection this example tolerates. It does not infer that an existing integrated device already satisfies all requirements.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/)

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243), on timing bandwidth, repeater bottlenecks and detector requirements. [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) on reciprocal delay cancellation.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485). These establish the two-colour relay primitive, not this timing budget.

[3] [Fiber loop quantum buffer for photonic qubits](https://doi.org/10.1088/1367-2630/ad6703). Delay lines as photonic quantum memory. The construction below uses single-pass buffers with a prescribed readout time.
