# PC-2149 · A topology-dependent loading bound for rectified canal induction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can inner-ear induction explain the frequency and threshold of RF disorientation in songbirds?](https://openrsi.foundation/openrsi-physics/commons/p/PC-002149/)

**Partial result**

With the specified source impedance directly driving a parallel membrane G,C and a frequency-independent quadratic rectifier, the field threshold decreases with frequency (104, 99, 90 nT rms). A passive shunt and series access resistance reverse this ordering, giving 2.621, 4.526, 6.763 µT at the same bands.

The absolute comparison assumes a six-loop one-hour ideal readout and avian proxy parameters. The ordering theorem is confined to the direct-load circuit with a frequency-independent rectifier and a common decision rule.

## A paired test

Use the Eurasian blackcap experiments, which show disruption at 75–85 MHz but retained orientation at 140–150 and 235–245 MHz. Use a uniform linearly polarized magnetic field and, favorably, full normal flux per loop. The comparison assumes unchanged geometry and posture statistics. Use stationary band-limited Gaussian noise, flat one-sided magnetic amplitude density in each 10 MHz band, with the reported levels 2.53, 2.813 and 3.601 pT per square-root Hz as *input scenarios*. This converts to about 8.00, 8.90 and 11.39 nT rms. In particular, treating a max-hold level as a continuous density can overstate the drive. There is no claim of access to a time trace. For a different field orientation replace the density by its projected component. Direct electric pickup is excluded.

The induction estimates of the cited ring study motivate testing what survives the load and DC readout. Model a loop of radius $a$, lumen radius $r$, fluid conductivity $\sigma$, permittivity $\epsilon$. Use a Thevenin source $\mathcal E=i\omega A B$, $A=\pi a^2$, and fluid impedance $R/(1+i\omega d)$ with $R=2a/(\sigma r^2)$ and $d=\epsilon/\sigma$. Give the full gap voltage to $N$ parallel cells with $Y=N(g+i\omega c)=G+i\omega C$. This favorable coupling omits shunt leakage and additional tissue impedances. Thus
$$
 H(\omega)=V/B=\frac{i\omega A(1+i\omega d)}
 {1+RG+i\omega(d+RC)},\qquad I=YV.
$$
The rms operation on any transfer function $h$ is $b\sqrt{\int_{f_1}^{f_2}|h(2\pi f)|^2df}$ for density $b$. The fluid displacement term matters above tens of MHz. The model uses a lumped, quasistatic loop and frequency-independent constitutive constants over this range.

## A detector that can use the RF power

To second order take an asymmetric open-pore current $G(V+V^2/V_*)$ with $V_*=10$ mV (strong rectification on a subthermal voltage scale). For the signal use the change in mean short-circuit current $G V_{\rm rms}^2/V_*$. An ideal low-frequency current readout holds the DC voltage fixed while leaving the RF load unchanged. Treat the load as a passive noisy conductance with one-sided current noise $4 k_B T G$, white over the baseband. Ignore other noise. Averaging for $t$ seconds gives variance $2k_BT G/t$ per loop. Give six independent readouts the same maximal induction signal and independent internal noise. As a disruption proxy require a one-standard-deviation shift,
$$
 D=\sqrt{6tG/(2k_BT)}\,V_{\rm rms}^2/V_*\ge1.
$$
This is generous. The readout can integrate a signal of known sign through an hour, it need not track the carrier and the current baseline is known. The voltage and its square in the signal formula refer to the RF drive alone, after subtraction of the no-field baseline. The threshold field is the applied rms field divided by $\sqrt D$. A different common criterion just rescales all three thresholds.

**Ordering obstruction for the direct parallel membrane load only.** Assume frequency-independent rectification and the source impedance above. For $x=\omega^2$, the power transfer divided by $A^2$ is $x(1+d^2x)/(p+qx)$, where $p=(1+RG)^2$ and $q=(d+RC)^2$. Its derivative has positive numerator $p+2pd^2x+qd^2x^2$. Every equal-width translation of the band upward therefore increases response at the same amplitude. This holds even for zero displacement current, and for any mixture of these direct-load loops with nonnegative power weights. A gain calibrated to the low band cannot spare either higher band. Even if the absolute behavioral conversion is unknown, this discrepancy persists for a common monotone mapping from rectified power.

## Loading and size

Use $T=310$ K, $t=3600$ s, $a=2$ mm, $r=0.2$ mm, $\sigma=1.67$ S/m and $\epsilon=80\epsilon_0$ as an aqueous-electrolyte benchmark. The resulting 59.9 kΩ is comparable in scale to the 78 kΩ in the cited ring analysis. Set $c=5$ pF and $g=100$ nS, motivated by pigeon canal capacitances and peak conductances (using a large peak value as continuously available). These are explicit tissue proxies, not measurements of the blackcap at RF. For $N=1$ the remote calculation gives

| MHz | emf, µV | load current, nA | cell µV | D | unit threshold nT |
|---|---:|---:|---:|---:|---:|
|75–85|50.57|0.862|0.343|0.00591|104.1|
|140–150|101.86|1.821|0.400|0.00803|99.3|
|235–245|215.80|4.272|0.567|0.01612|89.7|

A quadrature-independent upper bound follows on dropping all but $\omega RC$ in the modulus of the denominator,
$$
 D\le\frac{\sqrt{6tg/(2k_BT)}}{V_*}
 \left(\frac{A B_{\rm rms}}{Rc}\right)^2
 (1+\omega_2^2d^2)\, N^{-3/2}.
$$
It gives 0.00596 or less in the first band for every positive integer $N$. The simulated 100-cell threshold there is 3.29 µT. Even taking $a=3$ mm, $r=0.25$ mm, $c=3$ pF and $g=1$ µS gives $D<0.288$ for any $N$. Membrane loading reverses the apparent benefit of adding cells across the same source. A different detector with frequency-dependent pore response, a distributed antenna, or another field interaction needs a new transfer function. In particular, this calculation does not identify the competing sensor.

## Additional checks and scope

The reviewer supplied a passive counterexample. Let $Z=R/(1+i\omega d)$ and $Y=G+i\omega C$. Place a shunt $C_s$ at the gap and $r_s$ in series with the membrane. If $V$ is the membrane voltage, the gap voltage is $(1+r_sY)V$ and the source supplies current $[Y+i\omega C_s(1+r_sY)]V$. Hence
$$
V/B={i\omega A\over(1+Zi\omega C_s)(1+r_sY)+ZY}.
$$
This reduces to the original transfer function when both additions vanish. For $r_s=10$ kΩ and $C_s=5$ pF, integration of squared gain with 10,000 trapezoids per band gives the rising thresholds above. We retain exactly the same ideal baseband noise to isolate the transfer effect. A real access resistance could add noise. This control refutes the universal ordering claim without demonstrating successful behavioral transduction.



## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002149/)

[Blackcap upper bands](https://pmc.ncbi.nlm.nih.gov/articles/PMC10334787/), [75–85 MHz exposure summary](https://www.stralsakerhetsmyndigheten.se/contentassets/ae4a86baad6d4237a76194ac842520cb/202412-recent-research-on-emf-and-health-risk.pdf), [ring model and RF rectification discussion](https://arxiv.org/pdf/2602.23485), [avian vestibular cell measurements](https://pubmed.ncbi.nlm.nih.gov/9325360/), [model endolymph conductivity](https://www.nature.com/articles/s43856-024-00667-9.pdf).


For the extra tests run python3 control.py at the root of this problem directory. Compare control.txt. Parameters and column order are explicit in the script.
