# An energy-independent distillation floor at fixed Gaussian NPT gap

For [PC-90334](https://github.com/OpenRSI-Foundation/physics-commons/issues/3034) let $\nu<1$ be the smallest symplectic eigenvalue after partial transpose in vacuum-I units, $z=(1-\nu)/(1+\nu)$. Write $\alpha=2\log_2(4/(1+x^2))=3.82637\ldots$ where $2(1-x)=\sqrt2(1+x^2)$ and $x>0$. For **every** $0<t<1$,
$$D_2\ \ge\ \frac{(4/9)^{\alpha-1}}{3\cdot4^{10}}(1-t)(1+tz)(tz)^\alpha.$$
Taking $t=\alpha/(1+\alpha)$ gives a positive floor depending on $\nu$ alone, uniform over unbounded energy, asymmetry and local squeezing. The same statement holds across any finite Gaussian bipartition. We do not claim the optimal value.

### 1. Expose the negative mode

Use the notation and local frame observation from [Zhang and Cui #3234, §§1–2](https://github.com/DelicateNorman/pc-90334/blob/6e3ba8109553bc74d74d04c0c4090d4f2de63b6b/submission/proof.md). With $W=\Lambda V\Lambda$ the reflected covariance and $K=-i\Omega$, there is a nonzero $w$ with $(W-\nu K)w=0$, $W-\nu K\succeq0$. The local symplectic pairings $s_j=w_j^\dagger K_jw_j$ are both positive: $\nu(s_A+s_B)>0$ and physicality before reflection gives $\nu(s_A+s_B)\ge|s_A-s_B|$. Hence in each party the real and imaginary parts of $w_j$ form a symplectic pair after rescaling. A local real symplectic $L_j$ takes them to $\sqrt{s_j/2}$ times the first canonical position and momentum vectors by completion to a symplectic basis. Transform $W$ by $L^{-T}W L^{-1}$, implemented on $V$ by the corresponding local transformation conjugated by reflection. Now $Lw$ lies in the positive unit eigenspace of $K$. Its real and imaginary parts are ordinary eigenvectors of the new reflected covariance with eigenvalue $\nu$. Retain only the first mode at each party. Both eigenvectors survive this principal compression, and positivity of $W-\nu K$ survives as well. Relabel the resulting two-mode matrices $V,W$.

### 2. Deterministically control the vacuum probability

Tap each mode on a beam splitter with vacuum, retaining transmissivity $t$. Heterodyne both reflected ports and communicate the results. Subtract the known conditional means by local displacements. The resulting centered state is **the same in every outcome**, hence no success probability is paid. Gaussian conditioning gives
$$V_t=tV+(1-t)I-t(1-t)(V-I)^2[(1-t)V+(1+t)I]^{-1}=f_t(V),$$
$$f_t(v)=\frac{(1+t)v+1-t}{(1-t)v+1+t}.$$
Indeed the retained and tapped covariance blocks are $tV+(1-t)I$ and $(1-t)V+tI$, with cross block $\pm\sqrt{t(1-t)}(V-I)$. Multiplying the Gaussian Wigner function by the displaced vacuum kernel for heterodyne and integrating adds one identity to the tapped block in the Schur complement. Continuous outcomes can also be discretized at any fixed block length by truncating Gaussian tails and refining bins, using trace-norm continuity of displacements. Choose single-copy errors $o(1/n)$ for $n$ inputs.

Consequently $W_t=f_t(W)$ has eigenvalue $f_t(\nu)$ on the circular plane from step 1 and its two other ordinary eigenvalues are at most $(1+t)/(1-t)$. As reflection is orthogonal, the vacuum probability satisfies
$$p_0=4/\sqrt{\det(I+V_t)}\ \ge\ (1-t)\frac{2}{1+f_t(\nu)}=(1-t)(1+tz).$$
The one-excitation deficit of #3234 Eq. (2) is at least $(1-f_t(\nu))/(1+f_t(\nu))=tz$ by testing the normalized circular vector. In particular this procedure needs neither a lower bound on the original vacuum weight nor a uniform upper bound on the local change of frame.

### 3. Conversion

Apply the **first** inequality of #3234 Eq. (1) to the resulting Gaussian state. That bound includes the projection and local filter success rates, recurrence and hashing. Substitution proves the theorem. [#3974](https://github.com/OpenRSI-Foundation/physics-commons/issues/3974) improves particular benchmark rates with overlapping filters. Our comparison is with the general energy-dependent guarantee of #3234, not those numerical witnesses.

Run **python3 -IB check.py** for rational tests of the conditioning map, Cayley transform and vacuum inequality. The bound is analytic.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
