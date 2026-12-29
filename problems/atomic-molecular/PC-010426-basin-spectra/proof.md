# Resolving slow passages without assigning motion to an absolute eigenvalue

Use both a basin-sensitive coordinate and a fast internal coordinate, and retain an uninterrupted-residence channel when forming spectra. A single stationary line or even a peak width does not in general supply a residence time. Here is a finite-record inversion and a reproducible example for a specified reduced cluster. The [seven-atom study](https://pubmed.ncbi.nlm.nih.gov/11736070/) motivates the question. Its particular published lines are not inputs.

## Three correlations and what they recover

For samples $j=0,\ldots,N-1$ at interval $d$ use basin labels $b_j$ after symmetry reduction. In the two-basin case use $A_j=\pm1$. In general use the indicator vector of the basin. For identical atoms, basin assignment should identify structures up to the permitted permutations, for example by minimization over that group after an inherent-structure quench. Keep separate permutation labels only for a separate permutation-sensitive observable. Fix any hysteresis or dwell filter before spectral analysis. Below there is no filter.

Use the uncentered, zero-padded spectrum on $2N$ bins. With the unnormalized forward DFT, the inverse DFT of squared magnitude recovers $C(k)=\sum_{j=0}^{N-1-k}A_jA_{j+k}$ on nonnegative lags without wrap. For signs, the number of sampled basin changes is $(N-1-C(1))/2$. The number of pairs in the same basin at lag $k$ is $(N-k+C(k))/2$, or simply the vector autocorrelation for indicator vectors. This includes returns.

Partition the interval into maximal constant runs of lengths $L_i$. Assign a separate channel to each run and sum the squared DFT magnitudes of its indicator, discarding cross terms between runs. Equivalently sum $|\sum_{j=0}^{L_i-1}e^{-i\omega jd}|^2$. The inverse now gives
$$
 F(k)=\sum_i(L_i-k)_+,\qquad
 \#\{i:L_i=k\}=F(k-1)-2F(k)+F(k+1).
$$
Take $F(k)=0$ for $k\ge N$. This follows by differencing each triangular autocorrelation. Thus the **observed** duration histogram is exactly recoverable. Drop the two edge channels for complete visits, since those at the ends are censored. The same-basin count minus $F(k)$ counts pairs separated by at least one excursion. With two basins, after $m$ changes the full record contains $\max(0,m-1)$ consecutive two-switch returns. To resolve more detailed histories one can instead sum correlations only over pairs separated by exactly $r$ changes. The ordinary two-time spectrum sums over such histories and cannot, for example, distinguish a sequence from its time reverse. No reconstruction of the temporal ordering from a run histogram is implied.

For a vibrational displacement $B$ use the same window, also optionally masking by the separate run indicators. The unmasked spectrum includes inter-visit coherence. The sum over individual runs preserves only within-visit products, at the cost of convolution with short windows. The classical calculations below use the full $B$ spectrum, and a coordinate chosen to subtract the instantaneous basin deformation. Display spectra use demeaning and an $N$-sample rectangular periodogram. The count identities use the original uncentered padded transforms.

## An isolated vibrational model

Consider a reduced cluster with a tagged cap that can invert through its frame and a coupled breathing displacement. Freeze rotations, translations and all other vibrations. In mass-normalized units let
$$
 H=\tfrac12(p_x^2+p_y^2)+(x^2-1)^2+8[y-0.42(x^2-1)]^2.
$$
This confining model has two mirror configurations with minima $(\pm1,0)$ separated by the saddle $(0,-0.42)$ of energy 1. The sites are distinguishable. Set $A=\operatorname{sgn}x$ and $B=y-0.42(x^2-1)$. The latter measures vibration across the bent valley, while $A$ changes only on passage. These are dynamical correlation probes, without an assumed optical dipole.

For quantum preparation take $\hbar=0.12$ and the equal incoherent mixture of states with $1.00<E_n-E_0<1.24$. Use the connected correlation of each multiplication operator $O$, removing the elastic bin. Inserting the energy basis gives lines at signed angular frequencies $(E_m-E_n)/\hbar$ with weights $p_n|O_{mn}|^2$. Positive frequency denotes excitation. For the symmetrized version split each weight equally between the two signs. The odd basin marker couples opposite $x$ parities and the even stretch couples equal parities.

The [calculation](verify.py) projects the polynomial Hamiltonian on oscillator products of frequencies 2 and 4 with extra rows before multiplication to avoid truncation errors in powers. For even $i$ and odd $j$, the sign matrix element is $\phi_i(0)\phi_j'(0)/(j-i)$ for unit oscillator functions, obtained by integrating their Wronskian on the positive half-axis. Increasing the basis from $52\times18$ to $70\times24$ gives $E_0=0.45052894$ in both. Quoted initial energies are **above that quantum ground state**: 1.056676, 1.082274, 1.096410 and 1.175422 (zero-based states 15–18). The saddle is 0.549471 above that same reference.

* The strongest basin pair is $16\leftrightarrow17$, $|\omega|=0.11780$, weight 0.18927 per sign. The $15\to14$ transition at $-0.76115$ has weight 0.11924.
* The strongest stretch lines include $16\to32$ at 5.01034 and $17\to34$ at 5.27635. These lines shift by less than 0.0001 on basis enlargement.
* In the resolved band $0<|\omega|<6$ the respective masses below $1.5$ are $0.90894/0.97058$ and $0.000118/0.03585$. This separates the two probes spectrally. It does not convert a quantum coherence period into a classical first-passage time.

## Time and segment test

Prepare the classical point $(-1,0,\sqrt{3.10-0.49},0.7)$ in $(x,y,p_x,p_y)$, energy $1.099471$ above $E_0$. Integrate by velocity Verlet and sample every 0.05. Four successive windows have duration 409.6 each. For step 0.00125 the finite-time tangent growth rate is 0.239 per time unit and maximum sampled energy drift is $2.04\times10^{-5}$. Tangent growth is evidence of sensitivity over this run, without a claim of global ergodicity.

|window|changes|internal mean dwell|dominant $A$ frequency|$A$ fraction below 1.5|dominant $B$ frequency|
|---|---:|---:|---:|---:|---:|
|1|43|9.40|0.031|.921|5.154|
|2|85|4.73|0.859|.850|5.185|
|3|58|7.12|0.031|.901|5.154|
|4|44|9.47|0.046|.912|5.170|
|full|230|7.10|0.031|.900|5.204|

For the full record 229 complete intervals between changes are obtained. The repeated step 0.0025 gives 216 changes, mean 7.38, basin low fraction .907 and stretch low fraction .00238 versus .00226 in the finer run. The long trajectories decorrelate, so these are sensitivity comparisons, not identical-event convergence. The code verifies the count and second-difference identities on both time grids and every window. The coarse sampling interval can miss rapid recrossings. The recovered counts refer to that interval.

The rectangular frequency spacing is $2\pi/409.6$ per segment and four times finer on the whole record. The whole-record peak is not the average segment peak, since longer lags and cross-window products enter. A quantum finite-time periodogram likewise broadens each gap by the squared window transform. The stable assignment in this example is slow sign power versus fast valley vibration. The segment-dependent highest slow bin does not give an invariant rate or a new stationary level.
