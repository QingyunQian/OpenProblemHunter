# Few-fermion tangent modes and impurity twists in finite boxes

Bath momenta are periodic. Translating the impurity by L along x multiplies the LLP wavefunction by exp(iK₀L), since the conditional bath factors are periodic. Write K₀ = (2πj + θ)/L with θ reduced modulo 2π. The spacings √(π/N) k_F are about 0.79 and 0.59. The values 0.25 and 0.45 thus change θ. Varying N at fixed K₀ also changes θ. Only sectors differing by integer spacings compare momentum at fixed twist. No independent twist effect is extracted. The review finds late peaks 0.65, 3.27, 0.26 and 1.05 at N = 5, 9, 13 and 21 near a common physical cutoff.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9969#issuecomment-8115953083) discusses the limitation and motivates this revision.

Use $k_F=1$, $E_F=1$, equal masses, $\hbar=1$ and $K=(K_0,0)$. The LLP transformation removes the impurity coordinate. Undoing the transformation makes the determinant conditional on the impurity position, giving the laboratory ansatz of [Qu et al.](https://arxiv.org/abs/2209.10998). Here is a finite-box extension to nonzero momentum. It tests the identification of a density-of-states peak with flutter by resolving mode weights for the actual observable.

## Energy, stationary state and equations

For a rank-$N$ bath projector $P=OO^\dagger$ use diagonal momentum matrices $p_j$ and $u_j=\mathrm{tr}(p_j P)$. With contact matrix element $g$ including the volume factor,
\[
 E=|K|^2+\mathrm{tr}[(2p^2-2K\cdot p)P]+g\,\mathbf1^tP\mathbf1+
 \sum_j[u_j^2-\mathrm{tr}(p_jPp_jP)].
\]
The last exchange term and one copy of $\mathrm{tr}(p^2P)$ are the variance of the bath momentum by Wick contraction. Hence
\[
 h=2p^2-2(K-u)\cdot p+g\mathbf1\mathbf1^t-2\sum_jp_jPp_j,\quad
 i\dot O=hO,\quad P_{\rm imp,x}=K_0-u_x .
\]
$\mathbf1$ denotes the all-ones column. Momenta are $\sqrt{\pi/N}$ times lattice vectors of length at most $R$. The free closed shell has squared integer radius 1 or 2. Use the finite-box two-body pole prescription $1/g=-\sum_p(2p^2+2/a^2)^{-1}$ where $a=k_Fa_{2D}$. This gives binding energy $2/a^2$ in these units. Refit at each cutoff.

Minimize over real occupied graphs $W=(I,Z^t)^t$, $P=W(W^tW)^{-1}W^t$ starting at zero and a perturbed graph. The gradient is the lower block of $2(I-P)hW(W^tW)^{-1}$. Orthogonal completion gives empty columns $U$ and a one-particle unitary taking the sea to $O$. We check the stationary residual and both real and imaginary Hessians. This certifies a numerical local minimum, without excluding disconnected lower branches.

## Tangent modes and the momentum readout

Write $\delta O=U(X+iY)$ modulo the occupied gauge. Use row-major pair indices $(a,i)$ and $M_j=U^tp_jO$. Put
\[
 A=h_{uu}\otimes I-I\otimes h_{oo}^t-2\sum_j(p_j)_{uu}\otimes(p_j)_{oo}^t,
 \quad B_{ai,bl}=-2\sum_j(M_j)_{al}(M_j)_{bi},
 \quad S=4\sum_j\mathrm{vec}(M_j)\mathrm{vec}(M_j)^t .
\]
Directly varying $h$ gives $\dot X=H_yY,\dot Y=-H_xX$, where $H_y=A-B$, $H_x=A+B+S$. The exchange transpose changes sign in the imaginary variation and the total-momentum term is real only. Thus with $T=\sqrt{H_y}$ and $T H_x T v_j=\omega_j^2 v_j$, the finite density is $\sum_j\delta(\omega-\omega_j)$. The linear signal from the bare graph displacement $X_0=U^tO_{\rm sea}(O^tO_{\rm sea})^{-1}$ has cosine coefficients
\[
 (-2\,\mathrm{vec}(M_x)^t T v_j)(v_j^t T^{-1}\mathrm{vec}(X_0)).
\]
These are signed amplitudes, not probabilities. A nonlinear quench may invalidate the linear weights, so we also evolve the bare determinant with the full equations.

## Results

For five particles and $R=4$ there are 220 positive branches. [All bins, residuals and mode weights](trace/check.txt) are reproducible with [the solver](verify.py). Calling `run(1,4,.45,2.,96,True)` also writes every frequency, coefficient and the sampled time series.

|a|K|lowest frequency|counts below 1, below 2|largest absolute coefficient's frequency|early / late momentum peak|
|--|--|--|--|--|--|
|2|0|.972|1,8|symmetry|zero signal|
|2|.25|.827|2,8|3.416|3.403 / .785|
|2|.45|.581|2,10|.651|.654 / .654|
|4|0|1.103|0,8|symmetry|zero signal|
|4|.25|.851|2,8|.866|.916 / .916|
|4|.45|.558|2,11|.597|.654 / .654|

Peaks use mean removal and Hann windows on consecutive intervals of duration 48, so their bin spacing is 0.131. At $a=2,K_0=.45$ the early and late standard deviations are .0534 and .0515. Halving the time step changes the late mean by about $10^{-5}$ and reduces energy drift from $1.55\,10^{-4}$ to $4.87\,10^{-6}$. Increasing $R$ to 5 leaves the dominant frequency bin intact. But nine particles at $R=5$ give early and late peaks .916 and 3.272, near the two brightest linear frequencies .933 and 3.239. Thus long-lived oscillations occur over the test window, but the selected peaks vary with shell and twist. Finite boxes have recurrences and changing particle count at fixed integer cutoff changes the physical UV scale. A continuum lifetime or unique thermodynamic flutter frequency is not established.
