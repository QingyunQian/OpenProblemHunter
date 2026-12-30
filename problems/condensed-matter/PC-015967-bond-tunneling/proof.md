# PC-15967 · A conditional finite-network criterion for polarization tracking

**Partial result.** Uniform energy-coordinate sampling is imposed and the biased examples show its limits.

Lubchenko and Wolynes already give the cancellation at the scale-estimate level. I derive a same-network relaxed-tensor identity and the compression criterion, without claiming a universal microscopic explanation.

The surprising part of the [acoustic observation](https://arxiv.org/abs/2101.02787) is that couplings and velocities track even when neither is the same in the two polarizations. A sufficient microscopic mechanism is that soft switches sample the same local elastic energy coordinates that store energy under an imposed sound wave. Internal displacements need not be affine. Here is an exact identity and a way it fails.

## One disordered solid

Take a stable network at zero prestress of volume $V$ and density $\rho$, with $m$ harmonic bonds of stiffness $k_i>0$. At long wavelength impose a displacement gradient of amplitude $e_s$ for each polarization $s$ at a common propagation direction. A transverse amplitude here is the engineering shear, so there is no factor of two on changing from displacement to acoustic energy. Collect these amplitudes in $e$. Let $B$ take internal periodic displacements $u$ to bond extensions and $L$ take $e$ to affine extensions. For example a central bond of vector $d_i$ under a gradient $a\otimes n$ extends by $(\widehat d_i\cdot a)(n\cdot d_i)$. Set
$$
 A=K^{1/2}B,\quad F=K^{1/2}L,\quad K=\operatorname{diag}(k_i),\qquad
 \Pi=I-AA^+,\quad W=\Pi F ,
$$
where $+$ denotes the Moore–Penrose inverse. Rotations drop out and rigid translation modes do not matter. The acoustic limit used here allows the fast internal coordinates to relax at fixed strain, with the slow switches fixed. The elastic energy after relaxation is exactly
$$
 \min_u \tfrac12\|Au+Fe\|^2=\tfrac12 e^TW^TW e,
 \qquad M=W^TW/V .
$$
For a unit polarization eigenvector $s$ of the acoustic matrix $M$, $s^T M s=\rho v_s^2$. In the isotropic limit these are the usual pure longitudinal and transverse modes. The argument also holds for each Rayleigh quotient at finite size.

## Specify the defect locally, before relaxing the solid

Let a rare bistable bond $i$ prefer a length displaced by $\pm q/\sqrt{k_i}$ from its central value. One realization is a local coordinate $z$ in a symmetric potential $U_0(z)$ with minima near $\pm1$, coupled by $\tfrac12(\sqrt{k_i}\delta l_i-q z)^2$. At fixed scaled coordinate the cost of holding the bond at its central length is independent of $k_i$. A steep double well or a discrete two-state variable implements this switch. Add an intrinsic asymmetry and tunneling matrix element. Assume the density per energy in the selected band, including any common transition weighting, samples the bonds uniformly. This is a physical hypothesis on which bonds provide the low-energy excitations. It is independent of wave direction and does not require knowing either sound speed.

More generally let the preferred extension in stiffness-weighted coordinates be $\pm b$. Exact minimization gives $\tfrac12\|We\mp\Pi b\|^2$. The odd term in the two-state Hamiltonian is $-\sigma_z b^TW e$. With this half-splitting convention $\gamma_s=b^TW s$. The constant self-energy is even and does not change the static asymmetry. Back-action on the tunneling matrix element could bias the sampled distribution and is addressed below.

For the single local switch $b=q e_i$ with $e_i$ the $i$-th unit vector, uniform sampling gives
$$
 \overline{\gamma_s\gamma_t}=\frac{q^2}m s^TW^TWt,
 \qquad C_s=\frac{P\overline{\gamma_s^2}}{\rho v_s^2}
             =\frac{PV q^2}m .
$$
Here $P$ is the common spectral density per volume and energy. A full-splitting convention rescales every strength equally. Thus differences in elastic stiffness and in nonaffine screening affect both sides identically. The result does not fix the value of $P$ or require isotropic orientations of the individual defects. It is a dilute, independent-defect calculation, with defect–defect bias shifts negligible. The same proof covers independent centered switches on small groups of bonds with constant second moment per bond.

## Test and error bound

Let $D=\overline{bb^T}$ after the relevant energy and transition selection. Then
$$
 C_s/P=V\frac{(Ws)^TD(Ws)}{\|Ws\|^2}.
$$
Exact equality for **every** strain combination is equivalent by polarization to the compression of $D$ onto the range of $W$ being scalar there. Equality for just two modes requires only equality of the two quotients. If that compression lies between $d_0(1-\epsilon)I$ and $d_0(1+\epsilon)I$ with $0\le\epsilon<1$, any strength ratio lies between $(1-\epsilon)/(1+\epsilon)$ and its reciprocal. For diagonal sampling, normalized local strain-energy fractions $(Ws)_i^2/\|Ws\|^2$ are the weights. Their total variation distance times the range of the diagonal bounds $|C_s-C_t|/(PV)$. This yields a direct test using relaxed displacement maps and a spatial inventory of active defects, without fitting two independent acoustic couplings.

In the [finite example](verify.py) 64 periodically repeated displaced sites have 576 disordered springs. For propagation along the first coordinate, the longitudinal and first transverse diagonal stiffnesses change from 4.010 and 1.317 to 3.685 and 1.224 on internal relaxation. The uniform normalized strengths agree to numerical precision. Modulating the bond weights by $1+0.1\sin i$ gives a ratio 1.0034. Favoring bonds with large affine longitudinal extension by weights $0.1+5F_{i1}^2$ gives 1.310. Common normalization cancels in these ratios. These are imposed polarizations in a finite slightly anisotropic cell. The code independently minimizes the two well energies at finite strain and checks the coupling identity.

Even a perfectly isotropic host permits failure. A defect coupling only to local macroscopic dilation has zero transverse coupling under pure shear and nonzero longitudinal coupling. Isotropy by itself therefore cannot replace the energy-sampling condition. Unequal defect participation, prestress, or frequency-dependent internal relaxation can all invalidate the simple network prediction.

## Comparison to the existing coupling scale

[Lubchenko and Wolynes](https://arxiv.org/pdf/cond-mat/0105307) estimate $g\simeq(\rho c_s^2a^3 k_BT_g)^{1/2}$. Thus $Pg^2/(\rho c_s^2)\simeq Pa^3 k_BT_g$ already cancels polarization-dependent elastic scales. The structure agrees with $PVq^2/m$ upon comparing $a^3$ to a volume per switchable bond and $k_BT_g$ to the assumed weighted switch scale $q^2$. No equality of those microscopic quantities is inferred. The added result here is the exact finite-network identity after nonaffine relaxation, a necessary and sufficient covariance-compression test across strains, and a way to bound its breakdown under biased defect sampling. It neither predicts $T_g$ nor derives the sampling measure from glass preparation.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015967/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13496#issuecomment-8204201848) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/226051ad5d9fe22edb27a98d4da4a919d1c41ccc/problems/condensed-matter/PC-015967-bond-tunneling) · [Sources and checks](README.md)
