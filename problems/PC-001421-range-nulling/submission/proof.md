# Simultaneous idler nulling for several candidate delays with a finite-block error bound

A multi-bin receiver after correlation-to-displacement conversion using one shared stored idler and a finite-block performance certificate.

A passive zero-forcing construction nulls wrong delays simultaneously. In the ideal-storage high-background weak-signal limit, a scaled count threshold certifies a leading exponent at least ks/B per retained mode to leading order, about half the optimal quantum benchmark. The finite-noise bound includes false alarms.

## Model and construction

Use $M$ retained signal-idler pairs, one true return among $J\le M$ disjoint delay windows and independent background thermal modes of occupancy $B$. Transmit two-mode squeezed pairs of signal brightness $s$, reflectivity $k$, idler storage transmission $\eta$ and added output noise $\nu$. Assume a known common phase and orthogonal resolved temporal modes. Conjugate the heterodyne data and divide all columns by $\sqrt{B+1+ks}$ to obtain an $M\times J$ matrix $Z$. Its true column is standard circular Gaussian, the others have variance $d=(B+1)/(B+1+ks)$. Conditional on the data under hypothesis $j$, the stored idlers are thermal of occupancy $n=\eta s+\nu-g$ with displacement $\sqrt g Z_j$, where $g=\eta k s(1+s)/(B+1+ks)$. This is the Gaussian conditional mean and Schur complement with phase-sensitive covariance $\sqrt{\eta ks(1+s)}$ and heterodyne variance $B+1+ks$.

For full rank put $G=Z^\dagger Z$, $a=\lambda_{\min}(G)$ and $W=\sqrt a G^{-1}Z^\dagger$. Then $WW^\dagger=aG^{-1}\preceq I$. Append auxiliary vacuum ports with matrix $\sqrt{I-WW^\dagger}$ to make orthonormal rows, and extend to a passive unitary. This uses a single stored bank. Every wrong output has zero displacement and only output $j$ has energy $ga$ in its displacement. No contraction with equal isolated gain can improve $a$ by testing the least singular direction. A singular matrix can be charged as failure.

## Finite block

For $0<r<1$, with probability at least $1-\epsilon$,

$$a\ge a_0=dM[1-r-(J-1)r],\quad
\epsilon=J e^{-M r^2/2}+J e^{-M(r-\log(1+r))}+\binom J2 e^{-Mr^2/(1+r)}.$$

Indeed first standardize columns to unit variance. Gamma Chernoff bounds control all squared lengths in $M(1\pm r)$. Conditional on a column of squared length at most $M(1+r)$ its inner product with another is circular Gaussian of variance at most this value. Union bound and the row-sum eigenvalue bound give the result after rescaling. Take $Jr<1$.

Choose the unique port with count at least $K$, charging all other cases as error. For $0<z<1$ an upper bound is

$$\epsilon+(J-1)(n/(1+n))^K+z^{1-K}\exp[-ga_0(1-z)/(1+n(1-z))].$$

Wrong marginals are thermal of occupancy at most $n$. The true port count generating function at $z$ for actual noise $n'\le n$ is $\exp[-ga(1-z)/(1+n'(1-z))]/[1+n'(1-z)]$, by Gaussian averaging coherent Poisson counts. Apply Markov to the lower tail and union bound without assuming independent port noise.

The check uses four delay bins, $1.25$ million transmitted modes with 80 percent retained, unit time-bandwidth convention per complex mode, $B=10,s=.001,k=.1,\eta=.9,\nu=.0001$. A second equal-energy example raises both mode counts by a factor of 100 and lowers brightness by the same factor, keeping the other physical parameters. With one-count threshold, the limit as z tends to zero and r=.001, its bound falls below .00064, beating the matched homodyne error of about .000813. The coherent comparator uses all transmitted modes with known-phase homodyne, displacements $\sqrt{2M_{\rm sent}ks}$ versus zero, variance $B+1/2$, and maximum likelihood. It integrates the correct-bin probability. This comparison does not establish an advantage over optimum classical ranging. All figures are design parameters. A run must actually report bandwidth, pulse duration, retained fraction, delay-dependent loss and error counts.

## Sources

[Physics Commons PC-1421](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1421) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/71.json)

Background abstract — Advances in Quantum Radar and Quantum LiDAR (https://arxiv.org/abs/2310.07198)

Related Gaussian conditioning architecture — https://arxiv.org/abs/2303.18206

## Relation to optimal ranging and the exponent of this receiver

[Zhuang, PRL 126, 240501 (2021)](https://doi.org/10.1103/PhysRevLett.126.240501) gives the multiary one-pulse formulation with one stored idler and a practical binary receiver. [The correlation-to-displacement analysis, Sec. II.3.4 and Theorem 1](https://arxiv.org/abs/2207.06609) includes ranging within composite-channel discrimination. The Gaussian conditioning and the optimal high-noise quantum advantage are prior results. The construction here implements **simultaneous zero forcing for more than two delays** on a single shared bank by a data-dependent passive contraction followed by counts. Its finite-block bound explicitly charges ill-conditioning, storage loss and wrong-port noise.

For clarity, under ideal storage with a fixed number of possible bins the standard high-noise, low-brightness pairwise quantum exponent for two distinct delays is asymptotic to $2ks/B$ per transmitted mode. Two entries of the amplitude pattern change, each contributing squared distance $k$. The coherent benchmark exponent is $ks/(2B)$. Compare equal retained and sent mode counts. At typical Gram matrices $a/M\to d$ for $J\ge2$, so $ga/M\sim ks/B$. In the noiseless displaced-vacuum limit the one-count miss probability conditional on the displacement is $e^{-ga}$. This suggests only half of the ideal optimum exponent. A fixed threshold with nonzero thermal noise can have a false-click floor.

In fact the displayed finite bound certifies a leading exponent at least $(1-o(1))g$ per retained mode in this limit. First let $M\to\infty$ for fixed parameters with $n>0$, then take weak signal and high noise with ideal idler storage. Set $L=\log(1+1/n)$, $K=\lceil Mg/\sqrt L\rceil$, $r=g^{1/3}$ and $z=L^{-1/2}$. For sufficiently small $g,n$ the Gram terms have rates of order $g^{2/3}$ and the wrong-port term has rate at least $g\sqrt L$. The miss term has limiting rate

$$g\left[\frac{d(1-Jr)(1-z)}{1+n(1-z)}-\frac{\log(1/z)}{\sqrt L}\right]=(1-o(1))g.$$

This is an achievable lower bound on the exponent of a particular rule. No matching converse for all passive processing is used. For nonideal storage the actual $g,n$ and retained fraction must be used. This comparison does not give a measured advantage.
