# An outgoing local index and a solvable radiative transition

**Claim (`partial result / illustrative example`):**
1. The local Fredholm winding $\nu = (2\pi i)^{-1}\oint d\log\det D$ is the operator argument principle for the matched outgoing interface operator $F$: it counts outgoing poles **by construction** and involves no bulk topological invariant of the media (it therefore does not supply a bulk-derived topological invariant as requested for PC-1556).
2. The worked dispersive example below uses **two identical homogeneous Lorentz media** where the mode is bound solely by the interface sheet $\chi_s$. It does **not** test an incomplete band gap of a three-dimensional photonic crystal, and its negative conclusion covers strictly this homogeneous-bulk construction rather than answering the general photonic-crystal question.

Use time dependence $e^{-i\omega t}$. The useful local topology at fixed tangential momentum is a winding of the **matched outgoing subspaces**, with a separate test of their radiation components. The index protects a pole count, not confinement by itself. Bulk-only data at one momentum cannot in general decide confinement here.

## Conditions and test for vector Maxwell fields

Use tangential Bloch boundary conditions in one interface cell. Match the tangential electric and magnetic Cauchy data of the two outgoing half-space solutions, including any specified interface layer. For example, in a regular electric-trace chart the mismatch operator $F$ is the sum of outward magnetic admittances less the prescribed sheet response, in consistent normal conventions. Equivalently use the jump of the trace pair on the product of outgoing solution spaces, with holomorphic local coordinates. Use **full** outgoing traces as the source and response, since one far-field channel alone can miss a dark state.

Here are sufficient analytic hypotheses specifying the domain of the test.

* On the frequency neighborhood of interest the causal material functions have a holomorphic continuation on the chosen sheet. No material poles, diffraction thresholds, or branch points of the outgoing splitting intervene. Select outgoing waves by limiting absorption from above, continuing from there for resonances. In a projected gap all selected transverse factors decay. At real frequencies in a pass band assume a complete evanescent and finite propagating channel decomposition with nonzero flux for open channels.
* Use trace spaces in which the outgoing matching problem is holomorphic Fredholm of index zero and invertible at some nearby frequency. Avoid half-space chart poles by changing trace coordinates or retaining their internal variables. The test can be applied within an invariant symmetry sector. These conditions matter for dispersive tensors. Causality alone would not imply meromorphic continuation through an arbitrary absorption spectrum.

For a small disk choose complements to kernel and range at its center. In these domain and range splittings the infinite complement block $F_{22}$ is invertible throughout a sufficiently small disk. The finite matrix
$$
D=F_{11}-F_{12}F_{22}^{-1}F_{21}
$$
is square. For a boundary free of zeros define
$$
\nu=(2\pi i)^{-1}\oint d\log\det D .
$$
Elimination by holomorphic invertible block factors gives exact equivalence to $\mathrm{diag}(D,F_{22})$. Thus the winding counts outgoing poles with algebraic multiplicity. In particular positive winding is necessary and sufficient for existence within the disk. Its value is unchanged by regular changes of frames or sufficiently small perturbations preserving boundary invertibility. A direct sufficient bound is $\sup_{\partial}\|F^{-1}\delta F\|<1$ in a common chart, with the complement still invertible. Larger windows can be covered by disjoint local zero neighborhoods with the remainder tested for invertibility. A simple pole with right and left nullvectors $u,l$ has displacement
$$
\dot\omega=-\frac{l^*F_pu}{l^*F_\omega u}.
$$
The denominator includes material dispersion and outgoing-admittance derivatives. Amplitude attenuation per unit time is $-\operatorname{Im}\omega$, with twice this for energy. For propagation along a nonstationary real branch one can instead solve for complex tangential momentum by the same derivative rule, using $F_k$.

In a projected gap an isolated real lossless root gives confinement, which persists while all contributing transverse factors stay decaying. Without that gap, test whether the projection of the matched field onto **every** open channel vanishes. In the lossless case, outgoing flux balance forces this for a real source-free mode, since each outgoing contribution has positive outward power. An exact symmetry excluding every open channel in a sector is sufficient. If a small perturbation opens radiation, the continued root is generically a resonance, with the sign and order computed from the reduced matrix rather than inferred from winding. For lossy media follow the factors on the continued sheet and apply the decay test directly. Complex frequency alone need not mean spatial leakage.

## Example with both coefficients fixed

Take two identical homogeneous Lorentz media (periodic in three dimensions) with $\mu=1$, $\epsilon=1+3/(4-\omega^2-i\gamma\omega)$ in units with vacuum wave speed one. At their interface $z=0$ put a tangential electric sheet polarized along $y$ with susceptibility
$$
\chi_s(x)=\sqrt2(3/2+2\delta\cos(\sqrt2 x)).
$$
It is a causal instantaneous positive sheet for small real $\delta$. Take the sector uniform in $y$, electric polarization along $y$, and $k_x=\sqrt2/4$. This is an exact invariant sector of the vector problem. For order $n$ the outgoing normal factor is $\exp(-\sqrt2\,\alpha_n|z|)$ with
$$
\alpha_n=\sqrt{(n+1/4)^2-\omega^2\epsilon/2}.
$$
Take positive real roots for closed orders and negative imaginary roots for open ones on the lossless real axis. Integrating Maxwell's scalar TE equation through the sheet gives the derivative jump $-\omega^2\chi_s E_y$, hence
$$
D_n u_n-\delta\omega^2(u_{n-1}+u_{n+1})=0,\qquad D_n=2\alpha_n-3\omega^2/2 .
$$
Near $(\omega,\gamma,\delta)=(1,0,0)$ this is a holomorphic map from weighted $\ell^2$ with one derivative to $\ell^2$. The diagonal entries grow like $2|n|$ and only $D_1$ vanishes. Its complement therefore has bounded inverse, persisting by a Neumann series. Orders $0,-1$ are open. With no modulation the folded order 1 is exactly confined, and on the lossless axis the local winding is one since $D'_1=-55/9$.

Eliminating all other orders gives
$$
D_{\rm eff}=D_1-\delta^2\omega^4(1/D_0+1/D_2)+O(\delta^4).
$$
Odd orders vanish because returning walks have even length. At the base point $\partial_\gamma D_1=-2i/9$, $D_0=-3/2-i\sqrt{15}/2$ and $D_2=(\sqrt{65}-3)/2$. Thus $\operatorname{Im}(1/D_0)=\sqrt{15}/12$. The implicit root satisfies
$$
\boxed{-\operatorname{Im}\omega=\frac{2}{55}\gamma+
\frac{3\sqrt{15}}{220}\delta^2+
O(\gamma^2+\gamma\delta^2+\delta^4).}
$$
At $\delta=0$ absorption damps the confined order without opening radiation. At $\gamma=0$ and small nonzero $\delta$, $u_0/u_1=\delta/D_0+O(\delta^3)$, and the pole leaks. Both situations retain the same local winding and identical homogeneous bulk Lorentz media, showing why the radiative projection gives additional local pole information in this sheet-bound setting. With no sheet at all the same homogeneous bulks have no decaying matched mode in this window. Because the construction uses two identical homogeneous Lorentz media rather than a three-dimensional photonic crystal with an incomplete band gap, this negative observation applies strictly to this homogeneous-bulk-plus-sheet model rather than settling the general 3D photonic-crystal case.
