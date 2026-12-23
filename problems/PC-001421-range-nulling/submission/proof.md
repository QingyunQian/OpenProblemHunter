# Simultaneous idler nulling for several candidate delays with a finite-block error bound

One-pulse microwave illumination with multiple orthogonal delay bins and one stored idler bank.

A passive receiver uses the smallest Gram eigenvalue of the heterodyne returns to create one output per bin with zero displacement in every incorrect bin. I give a finite-block error bound with explicit idler loss and a coherent homodyne comparator. This requires a laboratory ranging experiment.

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
