# The quasiparticle entropy formula for a constrained Bethe chain with momentum-dependent scattering

Milestone 1 in the stated scattering-phase sense. The model is the nearest-exclusion hopping chain at density 1/3 after a period-three product quench.

For hopping 1/2 and initial pattern 100, the entropy per site at fixed $`t/\ell=\zeta`$ tends to $`(2\ln2/3)\int_{-\pi}^{\pi}\min(1,3\zeta|\sin k|)\,dk/(2\pi)`$. The iterated two-cut growth rate is $`4\ln2/\pi`$ along complete periods.

## Model and predicted answer

Take binary sites on the line, no adjacent ones. Exchange a neighboring 10 and 01 with amplitude $`1/2`$ when the new configuration is allowed. Equivalently sandwich the hopping by empty-site projectors on the two outer sites. Start from repeated 100. Entropies use natural logarithms. We prove the formula for any fixed finite nonnegative ratio and for arbitrary origin, and the iterated rate for lengths divisible by three with fixed origin.

Represent each particle and the empty site immediately following it by one occupied tile, and each remaining zero by a vacant tile. In an open physical box of length $`M`$ with the last site forced empty and $`K`$ particles, this is a bijection onto binary strings of length $`M-K`$ and weight $`K`$. A hop exchanges tiles, hence the squeezed Hamiltonian is exactly open free hopping. For $`M`$ a multiple of three with aligned initial pattern the squeezed input is alternating.

In ordered coordinates the plane-wave determinant uses $`x_j-(j-1)`$. Interchanging adjacent momenta $`k,p`$ therefore multiplies its coefficient by $`-e^{i(p-k)}`$. Moving a particle around the ring gives

```math
(M-K)k_j+\sum_i k_i=2\pi I_j+\pi(K-1)
```

up to integer branch choices, by cycling the determinant. Thus the density of available modes is $`(1-\rho)/(2\pi)`$ per physical site. The transferred alternating state has diagonal momentum occupations $`1/2`$ (its only extra coherences pair $`k,k+\pi`$). The coarse-grained filling concentrates there since each mode-bin count in the Slater state has variance at most the bin size, and the coherences dephase locally by the oscillatory integral for dispersion $`\cos k`$. Equivalently the squeezed local stationary state is the half-filled tracial state. This gives Yang–Yang entropy density $`(1-\rho)\ln2/(2\pi)`$ by binomial counting. The common twist in the periodic equations affects mode counts by $`O(1)`$ per bin. Dressing momentum and energy derivatives uses the same constant kernel: $`f^{\rm dr}(k)=f(k)-\int f^{\rm dr}(p)\,dp/(4\pi)`$ by differentiating the phase with half filling. Hence $`1^{\rm dr}=2/3`$, $`(-\sin k)^{\rm dr}=-\sin k`$. The predicted speed is $`-3\sin k/2`$. These identifications explain the comparison. The following proof of the entropy uses no hydrodynamic hypothesis.

## Entropy survives squeezing to leading order

For a given bounded range of ratios work in an aligned box of length $`M=O(\ell)`$ with margins a sufficiently large constant times $`\ell`$ on both sides. Boundary errors for both chains are exponentially small. Indeed the finite-range Lieb–Robinson bound applied to arbitrary unit-norm interval observables gives a trace norm error bounded by a polynomial in $`\ell,t`$ times $`\exp(vt-c\,{\rm margin})`$ by integrating the deleted end bonds. Entropy continuity then costs $`o(1)`$. The squeezed margins for the deterministic interval below are also proportional to the physical margins.

Put the physical cuts after $`a,b=a+\ell`$ sites from the left. If $`k`$ tiles are fully consumed after $`a`$ sites, then

```math
a=k+N_k+e,\quad e\in\{0,1\},
```

where $`N_k`$ counts occupied tiles in the prefix and $`e=1`$ requires tile $`k+1`$ occupied (a cut after the 1 of a 10). Use $`l,f`$ at the second cut. Write $`J=(k,e,l,f)`$, with $`O(M^2)`$ possible labels. The left count of ones and its final bit determine $`k,e`$. At the right one needs the bit immediately before the cut as well. Use a preliminary measurement of the last bit of the interval ($`f`$), followed by the two exterior counts and the left final bit. The known total particle count then determines $`l`$.

The average entropy in the pure sectors differs from the unmeasured interval entropy by $`O(\log M)`$. A local projective measurement on either side of a pure bipartition lowers average entanglement by between zero and the outcome entropy, by concavity and the entropy-of-mixing bound on the untouched side. Apply this successively. In each sector the interval is isometric to the complete tiles from $`k+e+1`$ through $`l`$, with fixed fragments attached. Exterior decoding is likewise local on the complement. This follows by unique parsing with fixed lengths and flags. Thus conditional entropies are exactly the corresponding squeezed entropies.

For clarity, the exterior left string alone gives $`e`$ and $`k=a-\#1_{\rm left}`$. On the right $`l=b-(K-\#1_{\rm right})`$. The boundary bit $`f`$ distinguishes a straddling tile there. No measurement of internal particle positions is used.

Let $`w=\lceil M^{2/3}\rceil`$. Both $`k,l`$ are within $`w`$ of $`2a/3,2b/3`$ except with probability $`O(M/w^2)`$. For any fixed prefix its count has variance at most $`M`$ by the Slater correlation formula. Its mean differs from half its length by $`O(\log M)`$ uniformly in time. With $`h`$ the open hopping matrix and $`D`$ alternating signs, the excess diagonal is half that of $`e^{-2ith}D`$. For any nonzero eigenvalue, the partial alternating mass of its normalized sine eigenvector can have a small denominator. Summing the elementary geometric series bound over all modes gives the sufficient uniform bound $`O(\log M)`$: with length $`m=M-K`$ the mode $`r`$ contributes at most $`C(1+1/|\cos(\pi r/(m+1))|)/(m+1)`$, and $`m`$ is even. Chebyshev at the two fixed test prefixes on either side of each predicted cut and strict monotonicity of $`k+N_k`$ prove the assertion.

Take a fixed squeezed core between the predicted cuts inset by $`2w+3`$ at each end, with integer rounding. For every typical label the sector projector on the fixed-number space acts on the complement of this core. Indeed the first prefix count and flag are to the left, and the second count is equivalently a suffix count by fixed $`K`$, with its flag on the right. Use the simultaneous exterior occupation measurement coarse-grained to the typical labels and one residual outcome (disjoint on the support, extended arbitrarily on unused exterior strings). The mean conditional core entropy differs from the original core entropy by $`O(\log M)`$. On typical labels changing the core to the decoded interval costs $`O(w)`$ by subadditivity and Araki–Lieb. The atypical total cost is $`O(M^2/w^2)`$ by the dimension bound. Restoring the deterministic squeezed interval costs another $`O(w)`$. We have proved

```math
S_{\ell}(t)=S^{\rm free}_{2\ell/3+O(1)}(t)+o(\ell).
```


## Free interval calculation

On the infinite squeezed line let $`P`$ project on $`m`$ adjacent sites, $`U=e^{-2ith}`$ and $`D`$ alternate signs. The correlation matrix restricted to the interval is $`(I+PUD P)/2`$ on its range since $`Dh=-hD`$. For a contiguous spin block in this fixed-number state the Jordan–Wigner strings external to the block cancel in number-preserving observables, with all other expectations zero. The entropy is the sum of binary entropies of the correlation eigenvalues by Gaussian diagonalization. The square of $`PUD P`$ is $`PQP`$ for $`Q=UPU^*`$. Hence we need the spectral measure of $`PQP`$ on the range of $`P`$.

For $`t/m\to\tau`$ one has for $`j=1,2`$

```math
\lim m^{-1}\operatorname{Tr} (PQP)^j=\int_{-\pi}^{\pi}(1-2\tau|\sin k|)_+\,\frac{dk}{2\pi}.
```

Here is a trace argument. Replace the interval multiplier by $`g(X/m)`$ for smooth compactly supported $`0\le g\le1`$ approximating the unit-interval indicator, with $`X`$ position translated to the left end. The normalized trace norm cost per replacement, conjugated or not, tends to the $`L^1`$ error. By Fourier inversion $`Ug(X/m)U^*`$ is an integral of conjugated modulations. In momentum space each modulation shifts by $`\xi/m`$ and acquires phase $`\exp[-2it(\cos k-\cos(k-\xi/m))]`$, tending uniformly to $`\exp(2i\tau\xi\sin k)`$ at fixed $`\xi`$. To take a trace keep one outer $`g(X/m)`$ in position space. Expand all other factors by inversion. In a diagonal position element the net shift supplies the usual modulation at $`x/m`$, and intermediate momentum shifts vanish in the limiting phases. Dominated convergence uses integrable Fourier transforms and the remaining compact position support. Thus the normalized trace tends to the integral in $`dx\,dk/(2\pi)`$ of $`[g(x)g(x+2\tau\sin k)]^j`$, using cyclicity before replacement. Removing the smoothing gives the overlap length above.

The first two moments coincide, so the limiting spectrum on $`[0,1]`$ is supported at 0 and 1. The entropy test function $`h_{\rm bin}((1+\sqrt x)/2)`$ is continuous and takes values $`\ln2,0`$ there. This proves the stated formula on returning to physical length.

## Iterated rate

For fixed time the two separated cuts contribute independently in the infinite-length limit along complete periods. To detail the error, pass to the interaction picture with all terms straddling the two cuts removed from the reference Hamiltonian. Reference evolution is local to the bipartition. Each boundary generator may be truncated to radius $`R`$ with integrated norm error $`C e^{v t-cR}`$ by Lieb–Robinson. For disjoint neighborhoods the truncated evolutions act on separate product factors. Increasing a single radius from $`R`$ to $`R+1`$ changes its entanglement by at most $`C'(R+1)e^{(vt-cR)/2}`$ when the error is small, by finite-dimensional entropy continuity on those sites. Thus single-cut entropies converge by summing the tail. Taking $`R=\lfloor\ell/4\rfloor`$ gives an interval error tending to zero also for $`\ell`$ a sufficiently large fixed multiple of $`t`$ as $`t\to\infty`$, since the full continuity bound costs only $`O(\ell)`$ times the square root of the error. Round this multiple to complete periods. Consequently the iterated rate equals the initial slope of the proved scaling function, $`4\ln2/\pi`$.

## Context and sources

The Bethe chain and excluded-volume map are standard. The step here controls entropy under a moving, state-dependent coordinate cut and proves the scaling law. [Challenge #5556](https://github.com/OpenRSI-Foundation/physics-commons/issues/5556) concerns the distinction between initial slope and saturation. The calculation keeps the mode-dependent cutoff throughout.

[Proposal #5252](https://github.com/OpenRSI-Foundation/physics-commons/issues/5252) · [arXiv cond-mat/9904042](https://arxiv.org/abs/cond-mat/9904042) · [arXiv 2108.13724](https://arxiv.org/abs/2108.13724) · [arXiv 1608.00614](https://arxiv.org/abs/1608.00614) · [arXiv 1712.07529](https://arxiv.org/abs/1712.07529)
