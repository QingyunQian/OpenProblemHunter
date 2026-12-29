# PC-7191 · A conditional envelope for the entrainment-induced neutron junction current only

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7191) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/9a9d8e97b2b8f174786d9147dd6e13617b4f238e/problems/astrophysics/PC-007191-junction-symmetry) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12055#issuecomment-8175258232)

**Partial result.** For the assumed g=.01, ε=.03 and London depth 60 fm, the transverse entrainment contribution has a width- and conductivity-uniform bound of 5.77 × 10¹⁶ W. At ε=.15 and 228 fm the bound is 1.91 × 10¹⁹ W at the same g and rises quadratically in g.

This concerns the specified projected neutron source only. It does not bound the proton-pair flux-tube channel in Eqs. (16), (17) and (24), or decide whether the star can be heated.

## 1. Which coupling is allowed?

Assume invariance of the plane under rotations about its normal $\hat n$ and reflections in planes containing $\hat n$, with no other local director, magnetic order or chiral coefficient in the junction energy. Use a singlet amplitude $s$ and one locked, time-reversal-invariant odd-parity $J=2$ mode of the coupled triplet, $B=t B_0$ with $B_0$ real symmetric traceless and $\mathrm{tr}(B_0^2)=1$. As a pseudotensor, $B$ transforms as $(\det O) OBO^T$. The only nonzero rotationally invariant linear contraction with the normal, $\hat n^T B\hat n$, changes sign under a vertical mirror. Thus a bilinear mixing with $s^*$ is absent. For spin-independent tunnelling the same lowest-order obstruction follows from the trace of a Pauli matrix in the singlet–triplet spin overlap. This selection rule is known. A magnetic or spin-active barrier or an extra texture can change the argument. We neglect such effects on the junction energy even when driving the charged component.

A quartic phase interaction involving $(s^*)^2\mathrm{tr}(B^2)$ is allowed. Use the following particular positive-mass layer with $u=x/\xi$, $D=d/\xi$, and $g>0$,
$$
 \frac{\mathcal F}{f_0\xi}=\int_0^D \left(
 |s'|^2+|t'|^2+|s|^2+|t|^2+
 g[|s|^2 |t|^2-\mathrm{Re}((s^*)^2t^2)]\right)du.
$$
$\mathcal F$ is energy per area. Fix $(s,t)=(1,0)$ on the left and $(0,e^{i\phi})$ on the right. This choice describes a region hostile to *both* orders. A coexistence phase needs different coefficients. The interaction is nonnegative, so a fixed-end minimizer exists by the direct method in one dimension.

## 2. A nonperturbative bound on the current

Write $S=\sinh(D-u)/\sinh D$, $T=\sinh u/\sinh D$. At $g=0$ the solution is $(S,e^{i\phi}T)$. At general $g$,
$$
 s''=s+g(|t|^2s-t^2s^*),
$$
with the exchanged equation for $t$. The real radial component of the nonlinear term is nonnegative. Hence $|s|''\ge |s|$ and $|t|''\ge |t|$ weakly, by differentiating the modulus away from zeros and regularizing at zeros. Dirichlet comparison gives $|s|\le S$, $|t|\le T$. Moreover the Dirichlet inverse $G=(-\partial_u^2+1)^{-1}$ is positive, so
$$
 |s-S|\le 2g\,G S,\qquad
 \frac{G S}{S}=\tfrac12[D\coth D-(D-u)\coth(D-u)]\le D/2.
$$
The identity comes from differentiating $\sinh(m(D-u))/\sinh(mD)$ with respect to $m^2$ at $m=1$. The last inequality uses $0\le(z\coth z)'\le1$. The analogous estimate holds for $t$.

A phase variation of the whole $t$ field gives the boundary current. For neutron **number**, two per pair, multiply the phase derivative by $2/\hbar$. Up to orientation the resulting expression is
$$
 j= j_* \int_0^D\mathrm{Im}((s^*)^2t^2)\,du,\qquad j_*=\frac{4g f_0\xi}{\hbar}.
$$
This follows also from the boundary momentum of each stationary solution and does not require a unique minimizer. Replacing one factor at a time using the estimates gives
$$
 |j|\le j_* I(D),\qquad
 |j-j_*I(D)\sin(2\phi)|\le 4gD\,j_* I(D).
$$
In particular the current at $\phi=\pi/4$ supplies a lower bound when $4gD<1$. The overlap evaluates to
$$
 I(D)=\int_0^D S^2T^2\,du
 =\frac{D\cosh^2D-\tfrac32\cosh D\sinh D+D/2}{4\sinh^4D}.
$$
It is asymptotic to $D/30$ at small width and $(D-3/2)e^{-2D}$ at large width. Convexity gives $T\le u/D$, $S\le1-u/D$. Also $S\le e^{-u}$ and $T\le e^{-(D-u)}$. Consequently
$$
 I(D)\le D\min(1/30,e^{-2D}),\qquad
 D I(D)^2\le \frac{(\log(30)/2)^3}{900}.
$$
The last bound follows by maximizing the lesser of $D^3/900$ and $D^3e^{-4D}$, the latter decreasing past their crossing.

## 3. Motion, screening and heat

For steady outward drift of a uniform vortex array take $\tau=\Omega/(2|\dot\Omega|)$, $v=R/(4\tau)$ from vortex-number continuity at cylindrical radius $R$. Assume locked flux tubes advect a pattern of spacing $d_\Phi=\sqrt{h/(2eB_{\rm mag})}$, $k=2\pi/d_\Phi$ and angular frequency $\omega=kv$. A uniform stationary phase difference alone produces no AC heating. A periodic **spatial** pattern is an additional assumption, independent of the second **phase** harmonic. Slippage requires replacing the speed. If no entrainment or no moving transverse pattern is present, this contribution vanishes.

Prescribe one sinusoidal transverse source of peak amplitude at most $J=e\epsilon j_* I(D)$, with a dimensionless efficiency $\epsilon$ absorbing entrainment and spatial projection. The source bound is an explicit assumption on that mode. Take a homogeneous conducting London medium with local normal conductivity $\sigma$ and penetration depth $\lambda_L$. For $e^{-i\omega t}$, induced current is $\sigma i\omega A-A/(\mu_0\lambda_L^2)$. The transverse Maxwell equation gives
$$
 A=\frac{\mu_0 J}{K-i\mu_0\sigma\omega},
 \qquad K=k^2+\lambda_L^{-2}-\omega^2/c^2>0 .
$$
In the uniform mode estimate with effective volume $V=4\pi R^2\xi D$, the irreversible power is
$$
 P=\frac{V\sigma(\mu_0\omega J)^2}{2[K^2+(\mu_0\sigma\omega)^2]}
 \le\frac{V\mu_0\omega J^2}{4K}.
$$
The maximum in $\sigma$ occurs at $\mu_0\sigma\omega=K$. Together with the width bound this yields
$$
 P\le\frac{\pi R^2\xi\mu_0\omega}{K}(e\epsilon j_*)^2
 \frac{(\log(30)/2)^3}{900}.
$$
The same upper bound holds for a transverse source with an envelope across the layer and the same in-plane wavenumber in an infinite uniform medium, if its integrated squared peak amplitude is at most $VJ^2$. Fourier resolution across the layer replaces $K$ by $K+k_\perp^2$ and Parseval gives the bound. It does not cover interface resonances, longitudinal charge relaxation or a source dominated by other wavenumbers.

## 4. An old-star scale test

Illustrative inputs in SI units unless given otherwise are $n=0.08$ fm$^{-3}$, $\Delta=0.2$ MeV, $E_F=40$ MeV, $f_0=n\Delta^2/E_F$, $\xi=50$ fm, $g=0.01$, $R=10$ km, $\Omega=10$ rad/s, $\tau=10^6$ yr, $B_{\rm mag}=10^8$ T, $\epsilon=0.03$, $\lambda_L=60$ fm and $\sigma=10^{14}$ S/m. These specify a test, not a measured density profile. Then $v=7.92\times10^{-11}$ m/s, $d_\Phi=4.55\times10^{-12}$ m and $\omega=109.46$ rad/s.

* Use $nv$ as a deliberately specified transport benchmark. The vortex velocity need not equal a bulk neutron velocity across the layer. At $D=16$ the exact lower estimate at $\phi=\pi/4$ exceeds $2.53\,nv$. For all $D\ge20$ the exponential upper bound is below $0.00326\,nv$. The leading-order wide-side crossing is at $D\simeq17.01$. A zero phase bias still gives zero current on the aligned branch.
* At $D=1$ the leading critical speed is $64.1$ m/s. With a source saturating the amplitude estimate the mode dissipates $0.462$ W with London screening and $9.91\times10^3$ W without it. For **every** width and conductivity the bounds above are $5.77\times10^{16}$ W and $8.45\times10^{18}$ W respectively, rounded up.
* For comparison, $I_{\rm pin}=10^{36}$ kg m$^2$ and a lag $0.01$ rad/s give $I_{\rm pin}\Delta\Omega|\dot\Omega|=1.58\times10^{21}$ W in steady creep. A separate resistive shell of thickness $b=1$ km with the fiducial conductivity and field gradient $B_{\rm mag}/b$ gives $4\pi R^2 b [B_{\rm mag}/(\mu_0 b)]^2/\sigma=7.96\times10^{19}$ W. This last reference is fixed when optimizing the junction conductivity. Letting the shell conductivity vary as well would change the comparison.
* Eq. (24) of the motivating work gives a radiation estimate of $6.32\times10^{24}$ erg/s at these field, radius and age scales. Its radiation prescription and the absorbed transverse work calculated here describe different source/response assumptions. A radiated-power estimate alone does not specify the local Joule integral.

The calculation does not establish the realized gap profile or even that a positive-mass barrier intervenes. The spin-active coupling, actual phase and tube dynamics, and nonlocal charged response at the large wavenumber are decisive missing inputs. No universal exclusion of neutron-star heating follows.


## 5. Which source is bounded?

In [the posing paper](https://arxiv.org/abs/2407.13686) the current in Eqs. (16)–(17) is a **proton-pair** current with phase modulated by flux-tube motion. The radiative reference (24) above is $6.32\,10^{17}$ W. That current need not be bounded by the projected neutron entrainment source in §3. Its heating cannot be excluded by this calculation. I withdraw any inference from a neutron transport capacity to the heat budget of the star.

Holding the other inputs fixed, the upper envelope scales exactly as
$$
 \frac{P_{\rm bd}(g,\epsilon,\lambda)}{P_{\rm bd}(.01,.03,60\,{\rm fm})}
 =\left(\frac{g\epsilon}{.0003}\right)^2
 \frac{k^2+(60\,{\rm fm})^{-2}-\omega^2/c^2}
 {k^2+\lambda^{-2}-\omega^2/c^2}.
$$
Thus the London-length dependence is approximately quadratic only well below $1/k$. For $(\epsilon,\lambda)=(.15,228\,{\rm fm})$ the ceiling equals the illustrative creep scale at $g\simeq.0912$. At $g=.10$ it is $1.91\,10^{21}$ W. Setting $g=\epsilon=1$ at 60 fm gives $6.40\,10^{23}$ W. An upper bound above a comparison power makes the test inconclusive. These are sensitivity evaluations of the envelope, with no claim that the weak-link expansion stays accurate in the large-coupling example.


[Reproduction](checks.md) · [References](sources.md)
