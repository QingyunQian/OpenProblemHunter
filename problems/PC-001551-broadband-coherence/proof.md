# Broadband covariance synthesis with a sharp power versus accuracy curve

**Scope (`partial result`).** The frontier and causal delay-line synthesis below are proved **only** for an equal-radiance stationary source with covariance $s(\omega) I_d$, a target output space of the same dimension $d$, and ideal frequency-independent mode converters. For a general non-white source covariance (unequal input brightnesses) as posed in general by PC-1551, the reachable covariance set and optimal power-accuracy frontier differ and remain open.

Take $d=2m$ mutually incoherent, equal-radiance stationary source ports with covariance $s(\omega)I_d$, $s>0$ throughout a prescribed compact band. They can be independent filtered thermal inputs. Use flux-normalized output modes $u_{\ell p}(\mathbf r,\omega)$, for example orthogonal azimuthal modes with two polarizations. The known frequency-independent mode converters are part of the port convention. For a normalized positive matrix $Q$ of trace one and desired power $s\tau$ the cross-spectral density is
$$
 W_{ij}(\mathbf r,\mathbf r';\omega)=s\tau
 \sum_{\alpha,\beta} u_{\alpha i}(\mathbf r,\omega)
 Q_{\alpha\beta}(\omega)\overline{u_{\beta j}(\mathbf r',\omega)}.
$$
Here $\alpha=(\ell,p)$. For instance $Q=\bigoplus_\ell p_\ell R_\ell$ allows any distribution $p$ and independently any trace-one positive two by two polarization matrices $R_\ell$. The azimuthal distribution is then $p$. One can also use every intermodal correlation consistent with positivity. This describes a reconfigurable family with one fixed source.

## Sharp frontier

Use passive linear time-invariant optics per configuration, with optional empty loss ports. Work in classical cross spectra or normally ordered quantum flux with vacuum ancillary inputs. Use trace distance between normalized output and target for accuracy, which bounds errors in all normalized intensity events after any analyzer. Suppose $0<\tau\le d$. For decreasing target eigenvalues $q_i$ the minimum error at this throughput is
$$
 e_\tau(Q)=\sum_i(q_i-1/\tau)_+ .
$$
Hence exact throughput is at most $1/q_1$ in units of $s$. At allowed error $\epsilon<1$ the maximum is
$$
 \tau_*=\min\left(d,\ \min_{k:\,S_k>\epsilon}\frac{k}{S_k-\epsilon}\right),\qquad S_k=\sum_{i=1}^k q_i .
$$
At fixed $\tau$ the transmission fraction is $\tau/d$ and integrated power is $\tau\int_{\rm band}s(\omega)d\omega$ with the source's spectral measure convention. For uniform accuracy take the infimum of $\tau_*$ over the band.

Indeed a passive transfer $T$ produces $sTT^\dagger$, bounded by $sI$. Every positive contraction is attainable pointwise by its square root used as transfer, via a unitary singular-vector mesh and individual attenuators. Thus the allowed normalized matrices $R$ obey $R\le I/\tau$; this cap is the maximum brightness theorem ([arXiv:2608.12578](https://arxiv.org/abs/2608.12578)) specialized to equal input powers. Projecting onto the target eigenspaces above this cap gives the error lower bound. Clip those eigenvalues and redistribute the removed mass to unsaturated eigenvalues without exceeding the cap. This attains the bound. Taking the largest prefix excess gives the inverse formula. In particular a pure polarized single-mode target transmits at most $1/d$ of the source exactly, while $I/d$ transmits everything.

## One causal network for the band

Pointwise diagonalizations need not by themselves give a causal optical transfer. Here is a finite delay implementation and a uniform bound, even at changes of rank and degeneracies. Use ideal dispersionless couplers, phase offsets, true delays and dumps. Let $\theta=(\omega-\omega_0)\Delta$ vary over $[-\pi/2,\pi/2]$ by the choice of delay unit. Assume $Q$ is Lipschitz in Frobenius norm, constant $L$ in this variable. Continue across the other half-circle by linear interpolation between the endpoints, preserving positivity and the Lipschitz bound in angular distance.

Fix $\tau$ for the band. Use the unique Frobenius projection $R(\theta)$ onto the closed convex set of trace-one matrices between zero and $I/\tau$. This is an optimal redistribution above. Indeed pinching in the target eigenbasis reduces squared distance, and scalar projection gives $\min(1/\tau,q_i+\lambda)$ with $\lambda\ge0$ chosen to restore the trace. Metric projection is nonexpansive by its variational inequality. Thus for $A(\theta)=(\tau R(\theta))^{1/2}$,
$$
 \|A(\theta)-A(\phi)\|\le\sqrt{\tau L\,\mathrm{dist}(\theta,\phi)}
$$
in operator norm by monotonicity of the square root applied to the two operator inequalities with scalar error.

Take $N$ frequency nodes $\theta_j=2\pi j/N$. Split each input equally among $N$ paths, apply phases $e^{il\theta}$ by delays $l\Delta$ and fixed offsets, then a unitary discrete Fourier transform. The column from the initially excited port has amplitudes
$$
 b_j=\frac1N\sum_{l=0}^{N-1} e^{il(\theta-\theta_j)}.
$$
At each bin program the **constant** contraction $A(\theta_j)$ on the $d$ channels. Recombine with the inverse Fourier transform, complementary delays $(N-1-l)\Delta$ and conjugate splitter. Keep the original port of each channel. The resulting transfer, apart from common delay, is
$$
 T_N(\theta)=\sum_j |b_j|^2 A(\theta_j).
$$
Thus no inverse time evolution or ideal brick-wall spectral filter is needed. All bins operate on the same source. The weights sum to one, and multiplication of the geometric sum by $1-e^{i(\theta-\theta_j)}$ gives
$$
 \sum_j |b_j|^2 |e^{i\theta}-e^{i\theta_j}|^2
 = |1-e^{iN\theta}|^2/N\le4/N.
$$
Angular distance is at most $\pi/2$ times chord length. Jensen and Cauchy–Schwarz therefore give uniform transfer error $u_N=\sqrt{\tau L\pi}\,N^{-1/4}$. The covariance trace-norm error in source units is at most $2du_N$ by factoring the difference of products of contractions. Consequently
$$
 |\tau_N-\tau|\le2du_N,\qquad
 \operatorname{dist}(T_NT_N^\dagger/\tau_N,Q)\le e_\tau(Q)+2du_N/\tau
$$
for $2du_N<\tau$, by adding and subtracting the covariance divided by $\tau$. Here $\tau_N=\mathrm{Tr}(T_NT_N^\dagger)$. A known uniform transfer error $u_{\rm hw}$ of a passive implementation can be added to $u_N$.

Under the equal-radiance ($s(\omega)I_d$), equal-dimension-$d$, and ideal frequency-independent mode-converter hypotheses, the frontier is exact at a frequency and in the uniform closure over the band. Constant targets are realized exactly. The same finite network size suffices across a family with a common Lipschitz budget and a positive minimum throughput, reprogramming only the bin contractions. Neither general non-white source covariances (where the reachable set and frontier differ) nor arbitrary rapidly varying targets are solved by this finite device.
