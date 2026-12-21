# Exact finite-shift null cone for incoherent mixtures of bounded-width packets

Excluding arbitrary mixtures of narrow packets even when their centers and internal phases are unknown.

For a step $h$ and packet support width at most $L$, the complete set of translation moments is a linear image of trace-one positive matrices of size $\lceil L/h\rceil$. Every separating finite harmonic has a sharp eigenvalue bound, with a strict two-harmonic improvement demonstrated below. Laboratory preparation and detection remain open.

## Operational null

Test a mixture of wavefunctions each supported on some interval of length at most $L$, with no common center, smoothness or bandwidth assumption. Set $c_k=\langle e^{-ikhp/\hbar}\rangle$. These Fourier samples of a momentum histogram integrate spatial coherences at separation $kh$ (up to complex conjugation according to convention).

Let $n=\lceil L/h\rceil$ and $S$ the truncated one-site shift on $n$ sites. Then for all positive integers $k$ simultaneously the feasible vectors are exactly

$$c_k={\rm tr}(R S^k),\qquad R\succeq0,\quad {\rm tr} R=1.$$

To see this, translate each individual packet to start at zero, which leaves all moments invariant. Slice the wavefunction into vectors $(\psi(r+jh))_{j=0}^{n-1}$ for $0\le r<h$. Integration of their outer products gives $R$. Conversely place any unit vector of amplitudes on translated copies of the same unit pulse supported strictly inside $(0,L-(n-1)h)$. Their shift overlaps have the stated form. Mix eigenvectors for general $R$. Zero-padding works also for integer ratios. The null permits arbitrary broadening of the position histogram by a classical distribution of translations.

For weights $\gamma_k$, the sharp upper bound for $\Re\sum_k\gamma_k c_k$ is the largest eigenvalue of the Hermitian part of $\sum_k\gamma_k S^k$. For a single harmonic at distance $D$ this gives $\cos(\pi/(\lceil L/D\rceil+1))$ by the sine eigenvectors of a path. With independent additive momentum noise of calibrated characteristic values $b_k$, replace $\gamma_k$ by $\gamma_k b_k$ for the raw data, avoiding unstable division. If each packet has at most $\delta$ probability outside its assigned interval, normalized truncation changes any score by at most $2\sqrt\delta\sum|\gamma_k|$ by the pure-state trace distance. This also holds for an average tail bound by concavity.

## A strict gain from two harmonics

Take $L=3h$. The null implies $\Re(c_1-c_2)\le1/2$ by the three-site matrix. Use a four-pulse state with amplitudes proportional to $(1,2,2,1)$ and neighbor phase increment $\theta$. It has $c_1=.8e^{\pm i\theta}$ and $c_2=.4e^{\pm 2i\theta}$. Mix the opposite phases equally with $\cos\theta=.5$. The real moments are $.4,-.2$, individually below even the respective modulus limits $\sqrt2/2,1/2$, yet the score is $.6$. To test the diameter specifically set a harmonic separation equal to that diameter and report its own measured moment as well. A multi-distance violation alone need not locate a particular nonzero matrix element.

## Sources

[Physics Commons PC-11378](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11378) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/568.json)

Background abstract — Large Quantum Superpositions and Interference of Massive Nanometer-Sized Objects (https://arxiv.org/abs/1103.4081)
