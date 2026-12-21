# Sharp leading coherence uncertainty from near-minimum covariance alone

Quantitative control of a separation-resolved, phase-compensated coherence after expansion without assuming a Gaussian state.

For symplectic excess occupation $\mu$ I obtain a two-sided error $2K(t)\sqrt{\mu}+O(\mu)$ at each fixed scaled separation, with explicit remainder and matching leading coefficient. The certificate uses centered second moments alone. Expansion and the laboratory measurements remain open.

## An observable with a physical distance

Let position variance be $V$, symmetrized cross covariance $C$, and $\mu=\sqrt{\det\Sigma}/\hbar-1/2$ for the measured covariance $\Sigma$. Center both variables and define

$$s=\sqrt{V/(\mu+1/2)},\quad Q=x/s,\quad P=s(p-Cx/V)/\hbar,\quad a=(Q+iP)/\sqrt2.$$

Then $[Q,P]=i$, $\langle a^\dagger a\rangle=\mu$, $\langle a^2\rangle=0$. For physical separation $D$ define $t=D/s$ and $W=\Re\langle e^{-itP}\rangle$. In the position representation the translation is by $D$ with a known linear midpoint phase. Thus $|W|$ lower bounds $\int|\rho(x,x+D)|dx$, bounded above by one by positivity. This avoids unstable normalization by tiny window populations. State the threshold explicitly, e.g. require $W>1/2$ at the independently measured diameter. The observable does not determine local phases.

## Uniform bound

Write $B=\cos(tP)$, $b_n=\langle n|B|0\rangle$. Expanding the normally ordered displacement gives zero odd coefficients and $b_n=e^{-t^2/4}(t/\sqrt2)^n/\sqrt{n!}$ for even $n$. Put $K^2=\sum_{n\ge4,\ n\ {\rm even}} b_n^2/n$. Then

$$|W-b_0|\le 2K\sqrt{\mu}+(1+b_0+2|b_2|)\mu.$$

Indeed the excited block has weight $\delta\le\mu$, hence contributes at most $\delta$ in modulus, and the vacuum diagonal correction costs $\delta b_0$. Positivity and weighted Cauchy-Schwarz give the indicated square-root term from the vacuum cross entries starting at four. The missing two-phonon entry is constrained by the *measured* vanishing anomalous moment. With $p_j=\rho_{jj}$,

$$\sqrt2|\rho_{20}|\le\sum_{j\ge1}\sqrt{(j+1)p_j(j+2)p_{j+2}}\le\sqrt{(\mu+\delta)\mu}.$$

This removes the dominant uncertain direction at small $t$. For computation truncate the sum through $M$ and add at most $(1-\sum_{n=0}^M b_n^2)/(M+1)$ for the tail by contraction. For a whole separation interval one may use $K^2\le(1-b_0^2-b_2^2)/4$, increasing with $|t|$. Propagate simultaneous measurement intervals by maximizing the error and minimizing $b_0$ over physically allowed covariances and diameters.

## Optimal coefficient

Fix $t\ne0$. Start with the unnormalized real vector

$$|0\rangle+u|2\rangle+v\sum_{n\ge4,\ n\ {\rm even}}\frac{b_n}{nK}|n\rangle.$$

Parity gives centering. Its anomalous moment is real analytic near zero, with derivative $\sqrt2$ in $u$ and zero in $v$. The implicit function theorem gives $u=O(v^2)$ setting that moment exactly to zero. After normalization its energy is $v^2+O(v^4)$ and its contrast is $b_0+2Kv+O(v^2)$. Each small positive energy is reached on either side by local monotonicity. This proves sharpness in the covariance class. Inverting the scaling and shear places the examples at the same physical covariance. An additional measured purity could further restrict the class.

## Sources

[Physics Commons PC-14195](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14195) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/709.json)

Background abstract — Quantum Delocalization of a Levitated Nanoparticle (https://arxiv.org/abs/2408.01264)

[[Challenge] PC-14195: Near-Gaussianity plus covariance and purity need not identify a separation-resolved coherence](https://github.com/OpenRSI-Foundation/physics-commons/issues/4737)
