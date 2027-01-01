# PC-5643 · A sharp bin-dependent loss test for switched three-outcome time-bin CGLMP

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[CGLMP Bell violation with time-bin qudits free of temporal postselection](https://openrsi.foundation/openrsi-physics/commons/p/PC-005643/)

**Partial result**

An explicit three-edge inequality decides whether source shaping permits CGLMP violation for a switched qutrit receiver with unequal bin losses and real dephasing. An asymmetric-loss example gives advantage above $1/60$ where the equal-amplitude source fails. Every frame contributes, with a memory-robust local tail bound.

Optical performance is a model prediction. The test keeps every clock frame without fair sampling and requires independent settings and locality. No measured p-value is reported.

## Scope

I give a switched time-bin design and a sharp condition for when shaping the three source amplitudes permits an all-trial CGLMP violation in a bin-dependent attenuation and dephasing model. The phase settings and advantage of nonmaximal qutrit entanglement are standard [1]. Active qubit time-bin reception and high-dimensional spectral reception are precedents [2–4]. The calculation below includes every clock frame and treats unequal losses before mode mixing. A laboratory violation remains to be measured.

## Trial and receiver

Use nonoverlapping clock frames separated by more than the maximum receiver latency, with a predeclared local assignment of arrivals to frames. A three-pulse coherent source prepares $\sum_{j=0}^2 c_j |j,j\rangle$ when exactly one pair is emitted. On each side a clocked switch routes slots $j$ into three rails delayed by $(2-j)$ slot periods. The synchronized rails meet a phase bank and a lossless Fourier tritter. Thus **every** bin goes to the same analysis time, with three distinguishable port outputs. Stabilize relative phases and overlap. Do not discard wrong-time arrivals, vacuum, multiple clicks or losses. Use port label $0,1,2$ on a valid single click in the analysis window and zero on all other patterns. Use all clock frames in order, including those with no pair. The windows are fixed before settings and no station consults the other station's time tags to determine eligibility.

Choose independent uniform bits $x,y$ every trial. The amplitudes to labels $a,b$ from rail $j$ are $3^{-1/2}\exp[2\pi i j(a+\alpha_x)/3]$ and $3^{-1/2}\exp[2\pi i j(-b+\beta_y)/3]$ with
$$
(\alpha_0,\alpha_1)=(0,1/2),\qquad(\beta_0,\beta_1)=(1/4,-1/4).
$$
Let $D$ in setting order $00,10,11,01$ be $A_0-B_0,B_0-A_1-1,A_1-B_1,B_1-A_0$ respectively modulo three. Score $Z=4$ for $D=0$, $-4$ for $D=-1$, zero otherwise. The expected score is $I_3$. Any deterministic local table has sum of the four $D$ values $-1$ modulo three. Four zeros are impossible and three zeros force one negative score, hence the local mean bound two.

## Unequal bin transmissions

Assume just for prediction that the single-pair transmission probabilities for bin $j$ are $a_j,b_j$ independently on the two sides, all downstream components ideal. Define
$$
 h_j=\sqrt{a_j b_j},\qquad q_j=a_j+b_j-a_j b_j.
$$
Assume dephasing of the transmitted pair multiplies each off-diagonal by real $v_{ij}\in[0,1]$ from a valid correlation matrix. A single surviving photon after loss gives uniform output, hence zero mean score. This follows from orthogonal environment labels for lost bins. Both lost gives mean two. For both transmitted, each favorable term has total phase argument $\pm1/4$ and each unfavorable one $\pm3/4$ in units of $2\pi j/3$, with both signs equally represented. Summing gives a zero-diagonal matrix $B$ with
$$
 B_{01}=B_{12}=2/\sqrt3,\quad B_{02}=2,\qquad B=B^t ,
$$
since $B_{ij}=(4/3)[\cos((i-j)\pi/6)-\cos((i-j)\pi/2)]$. Thus per emitted single pair
$$
 I_3-2=c^\dagger M c,\qquad
 M_{jj}=-2q_j,\qquad M_{ij}=h_i h_j v_{ij} B_{ij}\quad(i\ne j).
$$
A principal eigenvector maximizes the advantage. Nonnegative amplitudes suffice by the sign of the off-diagonals.

For $q_i>0$ set $r_{ij}=M_{ij}/(2\sqrt{q_iq_j})$ on edges. There is a violating input exactly when
$$
 r_{01}^2+r_{12}^2+r_{02}^2+2r_{01}r_{12}r_{02}>1.
$$
Indeed $-M$ is congruent to the unit-diagonal matrix with off-diagonals $-r_{ij}$. All two-by-two principal minors are nonnegative since $h_j^2\le q_j$, so the determinant is decisive. A zero-$q_j$ bin contributes only a zero block and may be dropped. A strictly positive margin permits perturbation to populate all bins. This criterion is exact for these analyzers and the fixed null assignment. For uniform transmission $\eta$ and common visibility $v$ it reduces to $\eta>4/[2+v(1+\sqrt{11/3})]$ using the largest eigenvalue of $B$.

## A case where shaping matters

Take both arms at $19/20$ transmission in the outer bins and $3/10$ in the middle, with perfect overlap. For $c\propto(1,u,1)$ the advantage is
$$
 \frac{-19/50+\frac{57}{25\sqrt3}u-(51/50)u^2}{2+u^2},
$$
which is negative at $u=1$ and greater than $1/60$ at $u=13/20$ using $1.732<\sqrt3<1.733$. Thus a maximally entangled source can miss an attainable violation under the same switch losses.

## Confidence and background

The local bound requires independent fresh settings and locality within each trial, allowing memory. For fixed $M_0$ clock frames the null probability of a sample mean at least $2+s$ is bounded by $\exp(-M_0s^2/32)$ using the conditional Hoeffding bound for range eight. This test needs no loss model. Under a source mixture of single-pair probability $p$, ideal empty frames and arbitrary contaminated frames of probability $b$, the expected advantage is at least $p\,c^\dagger M c-6b$. Thus a pump-rate calculation must include dark counts and multiple pairs even if they are rare. For example with a guaranteed single pair, no contamination and the shaped example, $M_0>32(120)^2\log(1/\alpha)$ ensures both null tail at most $\alpha$ at threshold $2+1/120$ and miss probability at most $\alpha$ under independent trials. This is a design bound, without synthetic or observed Bell data. Physical switch calibration, timing, settings separation, backgrounds and the actual significance remain experimental.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005643/)

[1] Acín et al., [Quantum non-locality in two three-level systems](https://arxiv.org/abs/quant-ph/0111143).

[2] Vedovato et al., [Postselection-Loophole-Free Bell Violation with Genuine Time-Bin Entanglement](https://doi.org/10.1103/PhysRevLett.121.190401).

[3] Vijayadharan et al., [Postselection-loophole-free Bell test under strict spacetime constraints](https://arxiv.org/abs/2608.28190).

[4] Dekkers et al., [Observing High-dimensional Bell Inequality Violations using Multi-Outcome Spectral Measurements](https://arxiv.org/abs/2506.20796).

## Prior work on this problem

The CGLMP settings and nonmaximal-state advantage [1], active two-bin receivers [2,3] and spectral multi-outcome experiments [4] are precedents. I derive a three-bin source-design boundary accounting for the full null-assigned trial stream. No earlier Commons solution located.
