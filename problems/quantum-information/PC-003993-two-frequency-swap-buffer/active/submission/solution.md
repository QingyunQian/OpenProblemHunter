# PC-3993 · A herald-selected four-turn memory and a two-way clock observable

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003993/) · [Memoryless benchmark](https://github.com/QingyunQian/OpenProblemHunter/tree/40301f4a9e384fa246c44e001de56182592ba4fe/problems/quantum-information/PC-003993-two-frequency-swap-buffer) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15703#issuecomment-8246984586)

## Result and scope

I give a **theoretical construction** for two 1 km spans. An incoming relay photon circulates until the other source announces success. The successful attempt selects a storage time of 2, 4, 6 or 8 µs. Matching opposite directions by the number of turns cancels an unknown branch delay, even if it drifts by many fringe periods between data blocks. Under the tolerances below, the two-way clock error is below **0.584 ps with probability at least 0.99**. The nominal rates are 439.76 accepted fourfolds/s and 74.38 matched record pairs/s per frequency. The demonstration uses a simulated optical channel. Hardware validation remains open.

The [earlier benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/15703) and this calculation share the two-colour projection. Here varying optical storage determines whether the idlers can interfere at all. The estimates use products of phasors from opposite directions, so a phase must be lifted for **twice** the offset. No 3 km endpoint delay is used. The rate comparison in §3 fixes all component and source specifications within the new model.

## 1. States, switch and causal schedule

In each 25 µs frame send one of two directions and one of two centre separations $f=8,40$ GHz, cycling over the four settings. Call the sender A, the receiver B and the relay R in either direction. The independent sources, when successful, produce
$$
 (|0,1\rangle+|1,0\rangle)/\sqrt2
$$
on $(A,1)$ and $(2,B)$ respectively, with 1 and 2 the two inputs to the relay Bell measurement. Labels 0 and 1 denote orthogonal frequency packets on either side of one carrier. Each has real spectral amplitude
$$
 g(\nu)=B_0^{-1/2}\cos(\pi\nu/(2B_0))\,{\bf1}_{|\nu|\le B_0},\qquad B_0=1\ {\rm GHz}
$$
in frequency offset measured in cycles/s. The normalization is $\int |g|^2=1$. Carry both 2 GHz bands with an outer span of 42 GHz. A single narrow filter selecting just one band erases the observable.

The first source makes one attempt per frame, with pair probability $p=.30$. On the second side use up to four independent **event-ready** attempts of probability $q=.25$. An explicit ideal source model has orthogonal ancillary flags multiplying vacuum and the entire pair state, with amplitudes $\sqrt{1-q},\sqrt q$. Measure the flag in this basis. It gives no colour information. Such an isometry on a prepared input extends to a unitary with an energy supply. This is a demanding input resource. Detecting one member of the useful pair to supply this flag would invalidate the design.

The 1 km spans take 5 µs each. The relay routes both directions through the same write and read ports. The following times are in µs relative to launch.

* Record the sender photon locally and write photon 1 into a switched 400 m loop at time 5. Its round trip is 2 µs.
* At $4+2n$ for $n=1,\ldots,4$, try source two if all previous flags failed. Photon 2 takes a fixed 200 m lead of 1 µs to the beamsplitter. The other member enters the outgoing link. The flag is available within 0.5 µs, leaving at least 0.5 µs before the corresponding pass. Require switching completed within 0.25 µs after the flag. Use a flat switching interval around the packet.
* On a failure retain photon 1 for one further turn, dumping it on final failure. On success read it at $5+2n$ to interfere with 2. The B photon arrives at $9+2n$. Allow 1 µs for Bell processing and 5 µs for notification, arriving by $11+2n\le19$. Endpoints keep time tags. The **source flag** controls physical retrieval before interference. The later Bell flag selects endpoint records. It does not control the previous switch.

The ideal switch acts identically on both colours. In the one-photon sector each loop pass is a pure-loss channel taking a spectral amplitude to a surviving amplitude $\sqrt{\eta}\exp(i\omega T)g$ in the selected path, with the complementary amplitude going to an orthogonal loss port. This follows by composing a path permutation, a delay and a beamsplitter coupling to vacuum. Conditioned on retrieval, multiply transfers for all passes, including injection and extraction. In particular a failed attempt stores the same superposition with one additional transfer. Equalize spectral phase on the occupied windows. Count compensator loss in the efficiencies. Assume common packet shape at the outputs and bounded visibility and phase errors as specified below. Unmonitored which-colour information, nonlinear spectral phase within a bin and switch transients outside these allowances invalidate the guarantee. Finite gating of time tails must be covered by the conditional error model in §5.

## 2. Relayed timing information

Apply an antisymmetric colour projection at R by accepting opposite colours in opposite outputs of a balanced beamsplitter [2]. In arm order $(A,1,2,B)$ only 0101 and 1010 survive, with opposite signs and amplitudes of modulus $1/(2\sqrt2)$ before loss. Their probability is $1/4$. Each source has equal total centre frequency in both alternatives, so its launch phase cancels. Write $\tau_j$ for arm delays including storage. Up to a common phase the endpoint state is
$$
 (e^{2\pi i f D_n}|0,1\rangle-|1,0\rangle)/\sqrt2,\qquad
 D_n=\tau_1+\tau_B-\tau_A-\tau_2 .
$$
The nominal $D_n$ is $(9+2n)$ µs. Both spans have positive sign. Delaying photon 1 instead of delaying the local endpoint changes the sign of the memory contribution. The two idler arrivals must still coincide in envelope time. Use an arrival pilot to control the relative launch time with residual mismatch $|s|\le5$ ps. The squared envelope overlap is at least $\cos^2(2\pi B_0|s|)>0.999$ by the support bound. Require net coherence $V\ge .94$ after all optical imperfections, including this overlap, with balanced populations. The clean phase-referenced Bell overlap is then at least .97. End measurements commute with the Bell projection even for a previously recorded time tag.

Let $d$ be receiver time minus sender time, including signed clock offset $\sigma\theta$, $\sigma=\pm1$. Put $x=D_n+\sigma\theta$ including ordinary port and timebase corrections, with residual differential errors budgeted below. If the two endpoint envelope coordinates are $a,b$ and the residual centre-phase error is $2\pi f\xi$, squaring the two amplitudes gives
$$
 d=x+s+b-a,\qquad
 Q(a)Q(b)[1-V\cos(2\pi f(b-a+s-\xi))],\qquad Q=|\widehat g|^2 .
$$
The launch mismatch shifts the envelope while the beat retains the propagation phase. The autocorrelation of $g$, obtained by integrating the product of the two overlapping cosines, is
$$
 C(y)=(1-u)\cos(\pi u)+\sin(\pi u)/\pi,\quad u=|y|/(2B_0)\le1 ,
$$
zero otherwise. Thus the density integrates to one. Independent Gaussian detector jitter of 2 ps rms per endpoint multiplies a time-difference characteristic function by $J(y)=\exp[-(2\pi y\,2\,{\rm ps})^2]$. All displaced bands except the indicated one vanish by support, giving
$$
 E e^{2\pi i y d}=C(y)^2 J(y)e^{2\pi i y(x+s)}\quad(y=0.1\ {\rm GHz}),\qquad
 E e^{2\pi i f d}=-(V/2)J(f)e^{2\pi i f(x+\xi)} .
$$
Complete colour dephasing or tracing over the relay without its Bell result sets the fine means to zero. The estimator below uses no fine phase from a pilot, source clock, herald timestamp or shared time reference.

## 3. What the memory contributes

Use 0.2 dB/km in every fibre, 0.35 dB per switch traversal (one injection and $n$ returns), and net probability $a=.75$ per photon for all other throughput and detection. Then the joint path survival and the clean fourfold probability in branch $n$ per frame are
$$
 S_n=10^{-[0.2(2+0.2+0.4n)+0.35(n+1)]/10},
 \qquad P_n=p(1-q)^{n-1}q\,a^4 S_n/4 .
$$
This charges losses on every pass as well as the fixed lead. The four $S_n$ are 0.7551, 0.6839, 0.6194 and 0.5610. The total rate is $40000\sum P_n=439.76$/s. A preset single retrieval with the same switch, one first-source attempt and a second-source trial aligned to that single time can use at most $40000\,pqa^4 S_1/4=179.19$/s. Earlier or later emissions miss by at least 2 µs. The active gain is $\sum_{k=0}^3[(1-q)10^{-0.43/10}]^k=2.4542$. Even giving one synchronized opportunity lossless storage and zero link loss yields only $40000\,pqa^4/4$. This is a gain at fixed frame rate and first-source use. Extra attempts of source two are a resource. It establishes no advantage over unrestricted parallel sources or direct transmission. In particular, storing electronic tags alone cannot make temporally separated idlers interfere.

In each 100 ms block, for each frequency and turn number, pair the first forward record with the first reverse record, and so on, ignoring unmatched records. Use only frame, branch and detection flags for ordering. No selection by the measured delay is allowed. There are 1000 trials per setting. For each $n$, the two clean counts are independent $\mathrm{Bin}(1000,P_n)$ variables $X,Y$. Thus
$$
 E\min(X,Y)=\sum_{k=1}^{1000}\Pr[X\ge k]^2 .
$$
Summing the four expectations gives 74.375 paired observations/s per frequency, already including unmatched records. For 160000 pairs per frequency the nominal time is 2151.26 s. This is the ratio of sample size to mean throughput. Acquisition runs to counts. Quoted rates apply to active acquisition time and passed calibration blocks.

## 4. Local delay calibration and pair cancellation

For each pair form $Z_y=\exp[2\pi i y(d_+-d_-)]$. Use 8 GHz records also for 0.1 GHz. Each product has clean mean equal to the forward mean times the conjugate reverse mean, by conditional independence. Both minus signs cancel. In particular a common delay $D_{n,k}$ for branch $n$ in block $k$ disappears **before** averaging, even if it is unknown and varies arbitrarily across blocks. Using different turn counts, subtracting averages after phase wrapping, or applying this argument to independent sender spools would lose that cancellation.

Here is a sufficient differential calibration specification in ps. All entries bound the difference within a pair.

| Contribution | Bound | How it enters |
|---|---:|---|
| Common relay, including switched path relative to the fixed lead | 0.15 | same port and same turn count, checked below |
| Two links combined | 0.10 | residual nonreciprocity and propagation change |
| Unequal input/output ports and detector offsets | 0.10 | residual after common-clock port calibration |
| Timebase | 0.15 | sum of the signed clock errors relative to the reference epoch, including rate transfer |
| Additional fine phase | 0.20 | at most 0.10 per record, including source and equalization residuals outside the calibrated delay |
| Coarse envelope instead of fine phase | 10 | two mismatches of magnitude at most 5 |

For the relay use a local two-tone test through the actual $n$-pass switch sequence and the reference lead, with the same frequencies, direction routing and timing as the photons. Measure the differential beat phase against the input beat. A local time origin cancels. For a linear time delay this phase is $2\pi f(\tau_{\rm loop}-\tau_{\rm lead})$ modulo $2\pi$. Check both beat separations and the group delay by a modulation pilot inside a bin. Compare readings through the same paths at intervals at most 100 ms. Use a continuous phase tracker with slip veto, or independently fix the delay branch by pulse ranging within a half-cycle. The reading error includes pilot versus photon path differences, switching repeatability and reference phase. Allocate 0.020 ps per reading, corresponding to 0.0010053 and 0.0050265 radians at 8 and 40 GHz (display rounded). For example a normalized complex beat measurement with total error disk of radius $\sin(2\pi f\,0.020\,{\rm ps})$ suffices by the tangent bound. At 0.1 GHz the analogous requirement is $1.257\times10^{-5}$ radians if this modulation is used. Require measured change at most 0.10 ps and a certified between-sample slew bound 0.10 ps/s on the residual matched transfer. Each event is within 0.05 s of its nearer bracketing pilot. Two reading errors and two interpolation errors give $0.10+2(0.020)+2(0.05)(0.10)=0.15$ ps. Include any pilot dead time separately or use isolated interleaved pilot slots with leakage charged to the noise budget. Failed blocks are vetoed independent of endpoint time values. The slew bound requires independent characterization. Endpoint samples alone cannot exclude fast fluctuations.

These are sufficient metrology tolerances in an optical model. Exact common linear delays satisfy them with zero change. The specifications do not assume that reciprocity calibrates two different memories. They also do not infer a field link's asymmetry or the timebase stability from a relay pilot. Absolute two-way clock offset is unidentifiable with unconstrained nonreciprocity. In particular a constant timebase frequency error over a 2152 s run with a central epoch would have to be below about $7\times10^{-17}$ if it used the entire 0.15 ps pair allocation. This is a stringent clock comparison.

## 5. Confidence and controls

Conditional on accepted indices, external calibration and error profiles, assume independent records, with each accepted record in each branch drawn from the indicated clean timing law except for at most 0.001 arbitrary mixture weight. The pair weight is at most $\epsilon=.002$ by a union bound. For scale, allowing $10^{-8}$ probability per multipair opportunity (five), flag fault (four) or spurious detection (six gates on each of four tries) costs at most $F=33\times10^{-8}$ per frame. Even charging every such fault to the rarest branch gives $F/(P_4-F)<0.000236$. Any other contamination, including mis-sorting or finite gate effects, must fit in the remaining allowance. The model requires event-ready pair sources and independent gates. Unheralded bright downconversion alone does not justify these assumptions.

For $y=0.1,8,40$ GHz respectively the phase of each clean pair mean is within $2\pi y w_y$ of the phase for $2\theta$, with $w=(11,.70,.70)$ ps by §4. All three angles are smaller than $\pi/2$. Projecting onto the target direction lower bounds the magnitude of the weighted clean average by
$$
 m_y=(1-\epsilon) J(y)^2\cos(2\pi y w_y)
 \begin{cases} C(y)^4 & y=0.1\ {\rm GHz},\\
 (.94/2)^2 & y=8,40\ {\rm GHz}.
 \end{cases}
$$
Its phase remains in the sector. For $N=160000$ pairs at each separation, Hoeffding on the six real coordinates in $[-1,1]$ and a union bound give a simultaneous complex radius $r=\sqrt{4\log(12/.01)/N}$ with probability at least .99. Cross-frequency independence is unnecessary. The contaminants add a disk of radius $\epsilon$. Hence the time errors for twice the offset on correct lifts are at most
$$
 e_y=w_y+\frac{\arcsin[(r+\epsilon)/m_y]}{2\pi y}.
$$
They are below 36.622, 2.113 and 1.167 ps. Start at zero after coarse slot association with $|2\theta|\le3000$ ps. At each frequency take the phase of the sample mean divided by $2\pi y$ and add the whole periods that place it nearest the previous value. The sufficient inequalities are $3000+e_{.1}<5000$, $e_{.1}+e_8<62.5$, $e_8+e_{40}<12.5$ in ps. They ensure all lifts are correct. Divide the last lift by two. The simultaneous bound is 0.58318 ps to the displayed precision. It is conditional on the stated error budgets through acquisition.

## 6. Synthetic demonstration

Run `python3 -B verify.py` in this folder. The [program](verify.py) checks all flag histories, optical amplitudes including unequal launch times, success probabilities and matched rates. It samples branch counts by their multinomial law, pairs only within one block and turn count, then draws endpoint tags. In $u=2B_0t$ the density is $\tfrac12[\cos(\pi u)/(\pi(1/4-u^2))]^2$. A unit Cauchy proposal times six dominates it by the Fourier integral bound for $|u|\le1$ and the rational tail bound outside. Accept a pair of envelope samples with probability $(1-V\cos(2\pi f(b-a+s-\xi)))/2$ to produce the relayed correlation. The sampled hidden common delay includes a 201.6 ps increment per turn and a 50 ps oscillation with slew at most 0.08 ps/s. Residual path terms are $\sigma\,0.21$ ps, $s=\sigma\,3$ ps and $\xi=\sigma\,0.08$ ps. The simulation adds the specified jitter and 0.0009 outlier probability. The loop can track this common motion using its coarse arrival servo. The estimator sees only the paired time differences and settings. The [seeded output](../check_output.txt) gives 1218.4884 ps for 1218.2000 ps, absolute error 0.2884 ps. This single trial illustrates the protocol. The bound comes from §5.

## Sources

[1] [Quantum Protocols for Time Synchronisation and Distribution](https://arxiv.org/abs/2604.10243) and [Fiber-optic two-way quantum time transfer](https://doi.org/10.1103/PhysRevA.100.023849) for background on timing and reciprocity.

[2] [Two-color Bell states heralded via entanglement swapping](https://arxiv.org/abs/1910.06506) and [frequency-resolved swapping of pulsed pairs](https://arxiv.org/abs/2102.03485) for the relay primitive.

[3] [Fibre-loop quantum buffer](https://doi.org/10.1088/1367-2630/ad6703) and [temporal multiplexing with heralded photons](https://doi.org/10.1088/2040-8986/aa979e) for physical precedents. All parameters above are model specifications. No cited experiment is asserted to meet them in combination.
