# Photon-starved separation from block Gaussian displacement coding

For [PC-90421](https://github.com/OpenRSI-Foundation/physics-commons/issues/3511) take Bob at zero message rate, with **any fixed positive** budget $N_B$, and send $E=N_A$ to zero. In nats per use the optimum for displacement modulation of fixed Gaussian seeds has leading term

$$
\eta E\ln(1/E).
$$

This allows arbitrary block sizes, arbitrary multimode Gaussian seeds at both senders, including squeezing and entanglement across uses, arbitrary signal displacement distributions and joint decoding. In contrast, unrestricted coding achieves at least

$$
\left[\sup_{m\in\mathbb Z_{\ge0}}(m+1)\eta(1-\eta)^m+o(1)\right]E\ln(1/E).
$$

Thus at every $0<\eta<1/2$ non-Gaussian codewords strictly improve this Gaussian displacement envelope for sufficiently small, strictly positive energy. Interchange users for the opposite strict inequality. Divide rates by $\ln2$ for bits. This does not optimize over message-dependent Gaussian covariances or give the full capacity region.

## A photon-counting lower bound

Reserve a fixed fraction $\alpha>0$ of positions for a helper number state $|m\rangle$, with $\alpha m<N_B$, and use vacuum elsewhere. The deterministic schedule needs no shared randomness. In these positions send a single photon with probability $e=E/\alpha$ and otherwise vacuum. Record only whether all $m+1$ photons appeared at the receiver. The event is impossible on vacuum and has probability $c=(m+1)\eta(1-\eta)^m$ on a pulse, by the all-creation-operators-in-one-port coefficient and factorial normalization. Classical constant-composition coding gives rate $\alpha[h(ec)-e h(c)]$ with binary entropy in nats (approach the cost from below), as announced. Already $m=1$ beats $\eta$ if $\eta<1/2$.

## Uniform multimode converse

Use vacuum covariance $I$ with symplectic matrix $\Omega$ on $2n$ quadratures. Remove fixed first moments and center the displacements. Let $A,B$ be the seed covariances and $M$ Alice's displacement covariance in the same units. Thus

$$
\operatorname{tr}A-2n+\operatorname{tr}M\le4nE,\qquad V=\eta A+(1-\eta)B.
$$

The conditional output is a displacement of a Gaussian state with covariance $V$. Gaussian entropy maximization and Holevo's bound give an upper bound on information

$$
S_G(V+\eta M)-S_G(V)
=\tfrac12\int_0^1\ln\det(I+\eta M^{1/2}(V+it\Omega)^{-1}M^{1/2})\,dt. \tag{1}
$$

Indeed Williamson reduction gives the product of $\nu_l^2-t^2$ in each determinant before taking the ratio. Integrating its logarithm gives the Gaussian entropy up to an additive constant by elementary integration, including $\nu_l=1$ by continuity.

### Remove strong squeezing at bounded information cost

Fix $0<\delta<1/4$. We may reduce to $A$ pure in (1) by decreasing its Williamson eigenvalues to one. This decreases $V$ and increases the integrand by inverse order. In passive coordinates the new $A$ has pairs $s_j,s_j^{-1}$, $s_j\ge1$. For those pairs with $s_j>1+\delta$ replace the pair by $(1,1)$ to obtain $A'$. There are $O_\delta(nE)$ such pairs since $\sum (s_j+s_j^{-1}-2)\le4nE$. Set $V'=\eta A'+(1-\eta)B$.

This change can lower (1) by at most $O_\delta(nE)$ uniformly. Indeed the two positive matrices added to $I$ in (1) differ by rank at most $r$ twice the number of replaced pairs. By eigenvalue interlacing the loss before integration is at most the sum of $\ln(1+\lambda)$ over the top $r$ eigenvalues of the original positive matrix. Since $V+it\Omega\succeq(1-t)V\succeq(1-t)\eta A$, these eigenvalues are bounded by those of $M^{1/2}A^{-1}M^{1/2}/(1-t)$. The sum of the top $r$ square roots of the latter eigenvalues is at most

$$
\frac{\sqrt{\operatorname{tr} M}\sqrt{\sum_{i\le r}\lambda_i^\downarrow(A^{-1})}}{\sqrt{1-t}}\le \frac{\sqrt{4nE(2r+4nE)}}{\sqrt{1-t}}.
$$

For the first inequality restrict $A^{-1/2}M^{1/2}$ to its top left singular subspace and use trace-norm Hölder. For the second, each inverse eigenvalue is at most 2 plus the corresponding pair excess. Now use $\ln(1+x)\le2\sqrt x$ and integrate. This handles concentration of large energies into a vanishing fraction of modes.

### Only half the quadratures contribute to the logarithmic coefficient

Write $W=V'$, so $W\succeq \eta(1-\delta)I$. Take $P$ the spectral projection of $W+it\Omega$ onto eigenvalues below $\delta$. For a unit vector in its range,

$$
\delta\ge \eta\langle A'+it\Omega\rangle\ge \eta(1-\delta+t\langle i\Omega\rangle),
$$

since $B+it\Omega$ is positive. Thus $\langle i\Omega\rangle\le-1+\xi$ with $\xi=\delta+\delta/\eta$, taking $\delta$ small at fixed $\eta$. This holds also at $t=0$ vacuously. In particular $\langle W\rangle\ge1-\xi$ by the uncertainty relation. The projection $P$ lies within leakage norm $\sqrt{\xi/2}$ into the positive eigenspace of $i\Omega$. Its conjugate has the reverse property. Consequently

$$
\operatorname{tr} PM\le(1/2+O(\sqrt\xi))\operatorname{tr} M.
$$

Indeed $M$ is real, and $\|P+\bar P\|\le 1+2\sqrt{\xi/2}$ by bounding the norms of the two projected components of a unit vector together in the direct sum, relative to its two orthogonal circular components.

On $P$ the inverse is bounded by $1/[(1-t)(1-\xi)]$, since $W+it\Omega\succeq(1-t)W$. On the complement it is at most $1/\delta$. Use $\ln\det(I+H)\le\operatorname{tr}H$ for $0\le t\le1-E$ in (1). Including the prefactor and dividing by $n$ gives at most

$$
\eta\,\frac{1+O(\sqrt\xi)}{1-\xi} E\ln(1/E)+O_{\delta,\eta}(E).
$$

On the remaining interval use $W+it\Omega\succeq(1-t)\eta(1-\delta)I$ and Jensen on the $2n$ eigenvalues. After division by $n$ this costs at most $\int_0^E\ln(1+2E/[(1-\delta)u])du=O(E)$. Take $E\downarrow0$ then $\delta\downarrow0$. Fano's inequality transfers the uniform bound to vanishing-error codes. Coherent modulation with a vacuum helper attains $g(\eta E)$ in bits, giving the matching coefficient.

## Context and checks

Compare the squeezed displacement regions of [Yen–Shapiro](https://arxiv.org/pdf/quant-ph/0506171) and [Anderson–Bash](https://arxiv.org/abs/2207.00139). The bound compares a specified Gaussian encoding class with unrestricted achievable rates. It allows no environment access at the receiver. Run **python3 -IB check.py** for exact finite beam-splitter probabilities and numerical checks of the entropy integral and low-cost asymptote.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
