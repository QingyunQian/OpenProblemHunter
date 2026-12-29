# Vacuum reflection from a three-dimensionally localized static magnet

**Partial result (weak-field convergent representation in the subthreshold strip $|\operatorname{Im} K_4| < 2$).** For a real Schwartz magnetic field localized in all three spatial directions with Fourier $L^1$ norm $\|v\|_1 = \eta < 1 - |\operatorname{Im} K_4|/2$, I give a convergent weak-field amplitude expansion of the renormalized off-forward spinor-loop polarization tensor obeying both Ward identities, explicit truncation bounds inside the strip $|\operatorname{Im} K_4| < 2$, and a certified nonzero **on-shell** backscattering matrix element at photon energy $m/4$ with all higher background orders bounded. No limit of large widths or small gradients is used. Strong-field regimes ($\eta \ge 1 - |\operatorname{Im} K_4|/2$) and explicit convergent quadratures outside the subthreshold strip (including above the pair-production threshold $|\omega| \ge 2m$, which are only outlined via physical-sheet analytic continuation) remain open.

## Field and convention

Set $m=1$ and use the charge-weighted potential $V=eA$. Thus two derivatives in physical photon fields multiply the answer below by $e^2$. Write $V_j(x)=\int d^3q\,v_j(q)e^{i q\cdot x}$ with no extra factors. Take only component 3, with

$$
 v(q)=\frac{\eta}{2}[h(q-a e_1)+h(q+a e_1)],\qquad
 h(q)=C\exp[-1/(1-|q|^2/\epsilon^2)]\,{\bf1}_{|q|<\epsilon},
$$

where $\int h=1$, $a=1/4$, $\epsilon=10^{-10}$, $\eta=10^{-6}$. This is real, Schwartz in all three spatial directions after transformation and nonconstant transversely. The magnetic field is the curl, with zero electric field. It obeys the homogeneous Maxwell equations. A static external current is allowed. The general tensor construction below only needs a real Schwartz potential of this polarization with $\|v\|_1=\eta<1$ and bounded Fourier support.

Use the Euclidean Hessian of $-\log\det(1+S i\gamma V)$ with Hermitian Euclidean gamma matrices, $S(p)=(1-i\gamma\cdot p)/(1+p^2)$. Insert probes $u e^{iKx},u'e^{-iK'x}$, all components allowed. Remove the common $2\pi\delta(K_4-K'_4)$, and write $Q=\mathbf K'-\mathbf K$. The time-ordered answer uses Wick continuation of the energy, $K_4=-i(\omega+i0)$ for positive energy, with one-forms continued by $x^0=-i x^4$ and the action convention $i\Gamma_M=-\Gamma_E$. I report the continued Euclidean kernel, fixing in particular the sign for the spatial example.

## Explicit quadratures

Add the on-shell charge-renormalized vacuum term

$$
 (2\pi)^3\delta^3(Q)\,u'_\mu u_\nu
 (K^2\delta_{\mu\nu}-K_\mu K_\nu)
 \frac{-1}{2\pi^2}\int_0^1 x(1-x)\log[1+x(1-x)K^2]\,dx .
$$

For example the coefficient of $K_\mu K_\nu$ before subtraction follows by combining the two propagators, with numerator $-8x(1-x)$ multiplying the scalar squared denominator. Subtracting at zero yields the displayed logarithm.

For each even $n\ge2$ integrate with

$$
 (2\pi)^3\delta^3(\textstyle\sum q_i-Q)\prod_{i=1}^n v(q_i)d^3 q_i .
$$

In what follows the reduced scattering kernel has this common $(2\pi)^3$ removed as well. Form $n+1$ words of length $N=n+2$, starting with $(K,u)$ and inserting $(-K',u')$ in each gap before, between or after the $n$ ordered $((q_i,0),e_3)$. With $P_j$ the partial sum **before** slot $j$ and $t_j$ its polarization, sum and integrate

$$
 \int \frac{d^4p}{(2\pi)^4}
 \left[
 \operatorname{tr}\prod_{j=1}^{N}\big(S(p+P_j)i\gamma\cdot t_j\big)
 -{\bf1}_{N=4}\operatorname{tr}\prod_{j=1}^{N}\big(S(p)i\gamma\cdot t_j\big)
 \right]. \tag{1}
$$

For complex energies the first product has loop energy centered so the two possible imaginary shifts are $\pm \operatorname{Im} K_4/2$ (one can simply subtract $K_4/2$ from every partial sum). The zero term uses real loop energy. The shift is harmless for the combined subtraction by the decay of the large-radius surface term. Cyclicity cancels $1/N$ in the log, and charge conjugation cancels odd orders by reversing the orientation. No $n!$ divides the sum. Formula (1) contains only free denominators and explicit measures.

**Gauge and UV checks.** Use a translation-invariant gauge regulator first, for example subtract heavy Dirac determinants with Pauli–Villars coefficients cancelling the mass moments of orders zero, two and four including the physical field. At fixed order polarize all slots and sum cyclic words. Contraction with the entering momentum inserts the difference of adjacent inverse propagators. The two collapsed terms cancel between successive insertions round the trace, using the shift of loop variable across the initial slot. This works separately for either probe. The regulated four-leg answer at all momenta zero vanishes, by the constant-potential shift or by analyticity and the Ward identity in a free incoming momentum. Hence subtracting that value word by word inside the regulated sum changes nothing. The difference decays as $O(|p|^{-5})$ and the subtracted heavy loop tends to zero by rescaling momentum by the heavy mass (the residual shift is of order inverse mass). For $N>4$ heavy loops decouple as mass to $4-N$. The two-leg subtraction is transverse. Thus both Ward identities hold after removing the regulator and after convolution. With identical background insertions the convolution provides the full symmetrization used here.

## Exactness and the frequency domain

Let $d=1-|\operatorname{Im} K_4|/2>\eta$. A propagator with real shifted momentum $p'$ and the centered imaginary shift has norm at most $d^{-1}(1+|p'|^2)^{-1/2}$ by a Neumann bound. For unit coordinate probes Hölder gives for a word of length $N>4$ the absolute loop bound $4 d^{-N} C_N$, with

$$
 C_N=\int\frac{d^4p}{(2\pi)^4}(1+p^2)^{-N/2}
 =\frac{\Gamma(N/2-2)}{16\pi^2\Gamma(N/2)}.
$$

Convolution costs at most $\|v\|_\infty\eta^{n-1}$ or $\|v\|_2^2\eta^{n-2}$ by Young's inequality. Multiply by $n+1$ for the full order. Summing this geometric majorant with $C_N\le C_6$ controls any tail. For $N=4$ interpolate shifts from zero and differentiate one propagator, gaining a fifth factor and the finite $C_5$ estimate. All Euclidean momenta and the physical example lie in the domain. Because multiplication by $V$ has norm at most $\eta$, each of the two background propagators in the Hessian has a convergent resolvent expansion there. Inserting both expansions gives exactly these words. One can first do this with the regulator, then pass through the sum by the bounds above. This excludes any assumption of a merely formal field series.

The continuation outside this strip is specified by the physical sheet. More explicitly, use the analytic germ (1) in energy and continue off the real pair cuts by overlapping Taylor disks. The static Dirac Hamiltonian has squared blocks $1+(\boldsymbol\sigma\cdot(-i\nabla+\mathbf V))^2$, hence a gap of two between the negative and positive subspaces. In spectral variables integrating the loop energy pairs opposite signs, with denominators $E_+-E_-\pm\omega$. This follows by closing the energy contour, with same-sign residues cancelling. Equivalently one can take sufficiently many energy derivatives first to remove UV polynomial terms. For compactly smeared probes the spectral expression after, for example, six derivatives is locally normally convergent off the two rays $|\omega|\ge2$ on the real axis. To see the UV estimate, for a compact smooth multiplier $f$, $f(1+H^2)^{-1}$ is Hilbert–Schmidt by the free Fourier integral in three dimensions and boundedness of $(1-\Delta)(1+H^2)^{-1}$ (bounded smooth lower-order coefficients and the first-derivative interpolation inequality). In the double spectral integral the seventh power denominator dominates two factors $1+E^2$ for each energy together, and Cauchy–Schwarz with the two localized Hilbert–Schmidt factors suffices. Integration constants are fixed by (1). This gives the usual distributional momentum and threshold prescription. The simple geometric error bound applies in the strip only.

## Certified backscattering

Take incoming and negative outgoing Euclidean momenta $p_+=(a,0,0,ia)$ and $p_-=(a,0,0,-ia)$ with both polarizations $e_3$. Exchanging the time signs gives the same value by time reflection. Both are null, and $Q=-2a e_1$. Report the reduced kernel in units $\eta^2\|h\|_2^2/(16\pi^2)$. The vacuum term vanishes. At $n=2$ only the two negative packets contribute, with total convolution $\eta^2\|h\|_2^2/4$.

First put both background momenta at their centers $b=(-a,0,0,0)$. For each word integrate over four simplex coordinates $w_j$ summing to one, with volume $1/6$. Write $T=\sum w_jP_j$, $U=\sum w_j P_j^2-T^2$ using bilinear dots. Feynman combination and translation give denominator $(l^2+1+U)^4$. The imaginary shifts are small enough for this translation, or continue the identity from real energy. Number the slots from zero. With $C=\operatorname{diag}(-1,-1,1,-1)$ and $g_j=C^j(l+P_j-T)$, the trace divided by four is

$$1-\sum_{i<j}g_i\cdot g_j+(g_0\cdot g_1)(g_2\cdot g_3)
 -(g_0\cdot g_2)(g_1\cdot g_3)+(g_0\cdot g_3)(g_1\cdot g_2).$$

Indeed conjugation by $\gamma_3$ reflects the other directions. The angular quartic average vanishes since $\langle(l^TCl)^2\rangle=|l|^4/2$. Write the remaining angular average as $A+B|l|^2/2$. At zero external momenta $A=1,B=0$. Radial integration with the Feynman factor six yields $1/(4\pi^2)$ times the simplex integral of
$A/(1+U)^2+B/(1+U)-1$.
This cancels the remaining unit factors in the central box.

The spatial range of the partial sums is at most $2a$ and the imaginary time range at most $a$, so $|U|\le a^2$ by the variance bound. The Hermitian lengths of the centered shifts are at most $\sqrt5 a$. Thus $|A|<4$ and $|B|<24$ by expanding the dot products (six quadratic and eighteen quartic choices for two loop factors). Integrate through power seven of $U$ by the simplex factorial rule. For $t=a^2$ the total discarded part is bounded by
$\frac12 t^8[4(9-8t)/(1-t)^2+24/(1-t)]$.

Smearing changes each partial sum by at most $\epsilon$, with at most three variable propagators per word. The derivative identity $\partial S=-S(i\gamma\cdot\partial P)S$ gives normalized error at most $4\pi^2\cdot 3\cdot 3\cdot4C_5\epsilon/d^5$ with $d=7/8$. For the rest use $\|v\|_2^2\le\eta^2\|h\|_2^2$ and the sum from $n=4$ above. A conservative bound is
$16(4/6)d^{-4}z^2(5-3z^2)/(1-z^2)^2$ with $z=\eta/d$ (even dropping the first factor 16 suffices).

[Exact rational integration](reflection.py) gives the central truncation
$-30237089122149263/44992639437845299200 \approx -0.000672045239$.
The combined error is below $10^{-8}$ ($9.942\times 10^{-9}$: simplex truncation $7.484\times 10^{-9}$, smearing $2.340\times 10^{-9}$, all higher orders $1.188\times 10^{-10}$). The continued spatial kernel in the specified units is therefore strictly between **−0.000672056 and −0.000672035** (enclosure $[-0.000672055181, -0.000672035297]$, independently cross-checked by direct 4D numerical quadrature of Formula (1)). This tests momentum reversal in a fully spatially localized weak-amplitude profile inside the subthreshold strip with all background orders included.
