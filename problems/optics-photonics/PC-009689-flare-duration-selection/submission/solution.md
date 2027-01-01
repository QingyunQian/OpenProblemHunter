# PC-9689 · A kinetic ladder and an exact exposure-selection test for gold nanogap flares

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Kinetic model for the sub-millisecond to multi-second lifetimes of flare defects in gold nanogaps](https://openrsi.foundation/openrsi-physics/commons/p/PC-009689/)

**Partial result**

A reversible precursor ladder can multiply a formation slope at low occupancy. To accommodate Lin et al. Fig. 3D and 3G a shared saturated initiation step or exhaustion of available sites is needed if the elementary activation law keeps rising. Strong unsaturated light stabilization at fixed temperature would predict a decrease in decay rate contrary to their trend. I derive the conditions for distinct formation and escape responses.

The reported time scales come from different acquisitions. The proposed state rates are conditional estimates and falsifiable scales, not fitted microscopic barriers. I do not infer a unique material mechanism or a common lifetime distribution across the experiments.

## Formation and optical stabilization are different rates

Let a local patch have precursor states $0,\ldots,m$ with $m$ the first emissive configuration. Before hitting $m$ use forward rate $u(P)$, backward rate $v(P)$ for $j>0$, reflecting at zero. In the dilute event limit start each cycle at zero. The mean formation time is
$$
T_0=\frac1u\sum_{j=0}^{m-1}(m-j)(v/u)^j .
$$
Indeed the successive differences of the backward hitting-time equation satisfy $u(T_j-T_{j+1})=1+v(T_{j-1}-T_j)$ with first difference $1/u$. For $u\ll v$ the rate is $u^m/v^{m-1}$. If the illuminated forward barrier is $E_f-\xi P$, temperature is nearly constant and the reverse rate power insensitive, the log slope approaches $m\xi/(k_BT)$. Thus five precursor steps can give a fivefold slope under equal single-step optical work. This does not measure the sum of five binding energies. In the opposite regime $u\gg v$ the rate approaches $u/m$. Heating and a power-dependent reverse rate can both change these slope ratios.

As a scale check, a literal single 4 eV thermal crossing at 300 K and attempt frequency $10^{12}$ per second has rate $10^{12}\exp[-4/(k_BT)]$ per second, below $10^{-54}$ per second. The ladder itself also needs a sufficiently favorable illuminated $u/v$ and enough independent sites. A slope match alone is insufficient. If a patch cannot nucleate again while occupied, the steady per-patch start rate is $1/(T_0+E T_{\rm on})$, not $1/T_0$.

For an emissive patch with structural escape barrier $E$ take an optically bound substate populated at rate $\sigma P$ and released at rate $\gamma$. Fast exchange gives fraction $f=P/(P+P_s)$ with $P_s=\gamma/\sigma$. If optical binding raises the escape barrier by $B$, the effective decay rate is
$$
k(E,P)=\nu_0 e^{-E/(k_BT(P))}
[1-f+f e^{-B/(k_BT(P))}].
$$
This is averaging of **rates** in the fast-exchange limit. At constant temperature the mean rises and saturates by a factor $e^{B/(k_BT)}$. If heating continues indefinitely no such saturation follows. A power interruption should remove the stabilization on the exchange time and then expose the bare decay. The optical intensity can have its own first-order response to switching. For instance a 10–90 percent edge of 70 microseconds would correspond to a response time $70/\log 9$ microseconds under that convention. The published rise statistic need not use that convention. Do not assign that edge directly to the escape barrier.

## Which power range can support these rates?

Lin et al., Fig. 3D and 3G, show flare formation tracking the saturating picocavity rate, with decay roughly flat or rising weakly. The unsaturated exponential ladder with power-independent reverse rate cannot have a high-power plateau: it crosses over to $u/m$. One consistent limit uses a shared fluctuating site that creates candidates at a saturating rate $J(P)$. A power-independent fraction $f_0$ of completed attempts become flares and the rest picocavities. Then the measured start rates are $f_0 J$ and $(1-f_0)J$ after a common dead-time correction, with fixed ratio $f_0/(1-f_0)$. For instance a ladder followed by an unavailable time with approximately constant mean $\tau$ gives $J=(T_0+\tau)^{-1}$. A distinct bottleneck is not identified by proportionality alone. The multiplied apparent slope proposed for the Carnegie regime requires $u/v\ll1$ and $T_0\gg\tau$ within its fit range. That slope cannot be extrapolated across the Lin plateau.

For escape write $A=e^{-B/(k_BT)}$, $H=1-f+fA$. The derivative is
$$
 \partial_P\log k=\frac{T'}{k_BT^2}\left(E+\frac{fAB}{H}\right)-\frac{f'(1-A)}{H}.
$$
The negative term must be unresolved or offset by the first term in Lin's regime. This permits weak binding, saturation well beyond the binding crossover with $1-f\ll A$, or independently measurable heating. A large decrease of decay rate at constant temperature requires an appreciable change in $H$ over the observation range. Hence a strong stabilization interpretation of longer events elsewhere requires a different parameter window and cannot be read from the Lin data.

For illustration at 300 K, $\nu_0=10^{12}$ per second, the effective barrier $k_BT\log(\nu_0\tau)$ at mean times 0.2 ms, 50 ms and 5 s is approximately 0.49, 0.64 and 0.76 eV respectively. These are inverse rate scales. Treating a single observed span as a population mean would be unjustified. A 250-fold stabilization at fixed temperature would require $B=k_BT\log250$, about 0.14 eV. At a common rate of 20 per second a duration above 5 s has probability $e^{-100}$. Even a million independent starts would give probability at most $10^6 e^{-100}$ of one such event. Different optical conditions or heterogeneous rates matter.

One testable heterogeneous law is a truncated exponential density in $E-E_{\min}$ of scale $E_s$ up to $E_{\max}$. At fixed power this produces density proportional to $k^{\alpha-1}$ between $k_{\min},k_{\max}$, $\alpha=k_BT/E_s$. Hence survival is proportional to
$$
t^{-\alpha}\int_{k_{\min}t}^{k_{\max}t} z^{\alpha-1}e^{-z}\,dz .
$$
The proportionality is set by unit survival at zero. There is an intermediate power law and an exponential far cutoff. If only stabilization changes with power, all true duration quantiles rescale by the same factor. Varying tail slopes or quantile ratios at controlled temperature would reject the one-binding-energy model. For a lateral random walk of step $a_0=0.25$ nm, rms displacement 1 nm in 1 ms would require total hop rate $1.6\times10^4$ per second by $\langle r^2\rangle=a_0^2 k_h t$. This corresponds to a separate barrier near 0.46 eV at the stated prefactor. Directed motion instead needs about $4\times10^3$ net steps per second. Tracking displacement versus lag distinguishes those mechanisms.

## Frame integration is a selection experiment

Assume isolated rectangular events of exponential duration conditional on $k$, uniform start phase, integration time $\Delta$ without dead time, and a threshold requiring overlap $h\Delta$, $0<h\le1$. Let $U$ be the residual time in the first frame, uniform on $[0,\Delta]$. If $U\ge h\Delta$, the first frame qualifies for duration at least $h\Delta$. If $U<h\Delta$, the earliest qualifying frame needs duration $U+h\Delta$. Thus
$$
P(N\ge1\mid k)=e^{-kh\Delta}
\left[1-h+\frac{1-e^{-kh\Delta}}{k\Delta}\right].
$$
For $n\ge2$ the required duration is $U+(n-2+h)\Delta$ in the first case and $U+(n-1+h)\Delta$ in the second. Integrating both pieces gives
$$
P(N\ge n\mid k)=
e^{-k(n-2+2h)\Delta}\frac{1-e^{-k\Delta}}{k\Delta}.
$$
For a rate mixture integrate these tails **before** dividing by detection probability. The mean detected frame duration is $\Delta\sum_{n\ge1}P(N\ge n)/P(N\ge1)$. For a 0.2 ms mean, 10 ms frames and half-frame threshold, detection is below $e^{-25}$. A fast survey can therefore see an entire class absent from slow-frame statistics. For nonrectangular events the threshold must be applied to the measured response convolution.

A direct test is to infer parameters from fast data at several powers, then rebin those same photon streams to 10 ms using the measured threshold and predict both missing starts and the full run-length histogram. Compare with independent cavities, separating within-cavity rate mixtures from between-cavity variation. The 50 ms trend in [Carnegie et al., Fig. 4](https://doi.org/10.1038/s41467-019-14150-w) and the [fast observations](https://doi.org/10.1073/pnas.1920091117) motivate the different scales. They are not matched rebinning data.

## Sources

- [Lin et al., Science Advances 8, eabp9285 (2022), Fig. 3D and 3G](https://doi.org/10.1126/sciadv.abp9285)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009689/)

- [Formation and persistence statistics](https://doi.org/10.1038/s41467-019-14150-w)
- [Microsecond measurements](https://doi.org/10.1073/pnas.1920091117)
- [Longer-lived optical phenomena](https://cfm.ehu.es/nanophotonics/wp-content/uploads/2023/12/baumberg-et-al-2023-quantum-plasmonics-in-sub-atom-thick-optical-slots_compressed.pdf)
