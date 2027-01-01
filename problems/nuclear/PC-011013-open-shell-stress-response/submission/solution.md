# PC-11013 · A self-consistent weak-pairing response law for spherical nuclear stresses and shell kinks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nucleon pairing effects on pressure, shear profiles, and shear radii in spherical open-shell nuclei](https://openrsi.foundation/openrsi-physics/commons/p/PC-011013/)

**Partial result**

The leading open-shell stress shift is a radial metric derivative of the diagonal pairing matrix element evaluated along the unpaired self-consistent branch. I give the pressure, shear, mass, D-term and radius derivatives and the change of the discrete shell kink. For density-independent pairing in a frozen orbital model the off-shell occupations start quadratically, so occupation smearing alone can miss the leading order. The closed-shell curvature threshold is optimized over the chemical potential to impose the second-order number constraint.

These results give endpoint derivatives and sign tests, without a DD-ME2 isotope-chain run at physical pairing strength. They require an isolated spherical multiplet, a specified stress coupling of the pairing functional and smooth constrained response. Near crossing shells and shape changes require a larger active space.

## Branch and normalization

A controlled expansion is possible without differentiating an entire paired isotope chain. Choose a spherical covariant normal functional without the Coulomb field, including its density rearrangement terms. Use the canonical time-reversed pair basis and a finite regulated neutron pairing functional
$$E_{\rm pair}=-g\sum_{a,b}G_{ab}\kappa_a^*\kappa_b,\qquad \kappa_a=u_av_a,$$
where each index represents one pair of magnetic substates. The regularization and the coupling of this functional to the spatial metric must be specified together. $g\ge0$ multiplies only the anomalous functional. Any normal Hartree term of the force is taken as already included in the normal reference. Use fixed average neutron number and an inert or unpaired proton sector with its **normal** response retained.

Take one isolated Fermi multiplet with $2\Omega=2j+1$ magnetic states and $0<n<2\Omega$ neutrons in it. Let $f=n/(2\Omega)$. Assume a stable spherical stationary branch at $g=0$, a nonzero one-body gap to other multiplets, and regular response after fixing the pairing phase and removing redundant basis rotations. A sufficient finite-basis condition is an invertible constrained Hessian in independent radial and off-shell Bogoliubov coordinates at the limiting state, uniformly under small spherical metric probes. This is a one-sided $g\downarrow0$ statement relative to the spherical equal-filling normal density.

For attractive coherent pairing choose the common phase. The zero-strength HFB limit has $v_a^2=f$ and $\kappa_a=\sqrt{f(1-f)}$ on the Fermi multiplet, with all other anomalous amplitudes zero. This follows from spherical occupations, number and generalized-density idempotence $|\kappa_a|^2=v_a^2(1-v_a^2)$. Retaining the finite anomalous density is essential. Setting it to zero by hand selects a different branch.

## A response requiring only unpaired metric probes

Let $h$ be a positive spatial metric near the flat metric, and $X_0(h)$ the normal fields and orbitals at the unpaired self-consistent stationary point with the same filling. Define
$$B(h)=\sum_{a,b\in F}G_{ab}[h,X_0(h)],\qquad C=f(1-f).$$
For a constant matrix in that shell $B=\Omega^2G_{FF}$. The stationary total energy is
$$M(g,h)=M_0(h)-g C B(h)+O(g^2).$$
Indeed the first variation from the change of the orbitals and fields vanishes at a constrained stationary point. The chemical-potential term vanishes since particle number is fixed. Smoothness of the branch under the probes makes the remainder differentiable in the metric to the same order. This follows by the implicit function theorem for smooth regulated functionals with the stated Hessian condition. The function $B(h)$ here is evaluated along the stationary branch. A derivative of the same matrix element at fixed wavefunctions would generally be incorrect.

For a smooth radial weight $w$ put $Q_{ij}=\hat r_i\hat r_j-\delta_{ij}/3$. Take spatial variations $h'_{ij}=-3wQ_{ij}$ and $h'_{ij}=-2w\delta_{ij}/3$ for shear and pressure respectively. They are normalized so the static virtual-work rule $\delta M=-\frac12\int T^{ij}\delta h_{ij}\,d^3r$ gives $\int ws$ and $\int wp$, using $Q:Q=2/3$. Use a smooth central cutoff for a nonsmooth test at zero and take it away after differentiation. Similarly use an outer cutoff for growing moments. Here the metric variation must represent the specified Belinfante prescription including the pair interaction.

Write $B_s[w],B_p[w]$ for these derivatives of $B$. Then
$$\delta\int w\,s=-gC B_s[w]+O(g^2),\qquad
\delta\int w\,p=-gC B_p[w]+O(g^2).$$
This gives the entire first-order profiles weakly by varying the test functions. To compute each derivative let $H$ be the normal constrained Hessian and $F_h$ the probe derivative of its stationary equations. In independent constrained coordinates
$$B'[h']=\partial_h B[h']-(\partial_X B)H^{-1}F_h[h'].$$
The first term includes the explicit volume, kernel and regulator response. The second contains the readjustment of the normal fields, even for protons not undergoing pairing. One adjoint solve with $H^T$ suffices for all probes of one shell. Alternatively difference two fully converged unpaired solutions in the two strained metrics. A probe-independent constant pairing matrix gives zero if it also has no orbital dependence. This is a useful null check.

## D-term, radius and a shell-edge prediction

Let $S_l=\int r^l s_0\,d^3r$, $B_l=B_s[r^l]$, $u=S_2/S_0$, where subscript zero on a profile denotes the unpaired reference. Assume $S_0\ne0$. Differentiating both factors in $D$ yields
$$D'(0^+)=\frac{4C}{15}\left[B S_2+M_0 B_2\right],\qquad
u'(0^+)=-\frac C{S_0}(B_2-uB_0).$$
Here $B$ without an argument is the unstrained matrix sum. For a positive shear radius divide $u'$ by $2\sqrt u$. The mass correction would be lost in an occupancy-only calculation. Conservation gives independent checks. For total pressure and shear, $p'+2s'/3+2s/r=0$ with radial primes. Integrating against $r^3$ and $r^5$ respectively, assuming vanishing surface terms, gives $B_p[1]=0$ and $B_p[r^2]=-4B_2/15$. Thus merely adding an attractive local pressure while keeping the other stresses unchanged generally violates the virtual-work identities.

At a closed shell in the regulated unprojected problem the normal state remains stationary. The chemical potential in the gap is **not arbitrary** for its fixed-number stability test. Take independent small pair-addition and pair-removal amplitudes in the empty and filled orbitals. The first variation of number vanishes, and its quadratic variation is $z^\dagger Qz$, with opposite signs for the two sectors (absorb the positive multiplicities into $Q$). A nonzero balanced direction can be continued to fixed number locally by rescaling one sector at higher order, since its quadratic contribution is nonzero. Let $A-gH_1$ be the energy curvature in these coordinates and $H_0(\lambda)=A-\lambda Q$ the normal grand-potential curvature, positive in the open gap. Assume $H_1$ positive semidefinite for the attractive channel, both sectors present, and the chemical potential gap is the full interval of positivity of $H_0$. Then
$$
 g_c=\sup_{\lambda\ {\rm in\ gap}}\frac{1}{\lambda_{\max}(H_0(\lambda)^{-1/2} H_1 H_0(\lambda)^{-1/2})}.
$$
Indeed for each $g$ maximize the least eigenvalue of $A-gH_1-\lambda Q$ on the real line. The function tends to minus infinity on both sides since $Q$ is indefinite. At a maximizer the left and right slopes straddle zero. By the Rayleigh minimum these slopes are the extreme values of $-z^\dagger Qz$ on the unit sphere of the bottom eigenspace. Hence that eigenspace contains a balanced unit vector, also in a degeneracy by interpolation. Its energy equals the maximum, while all balanced unit vectors have energy at least that value. Positive maxima can only occur inside the normal gap since $H_1\ge0$. This proves the formula by approaching loss of strict positivity, and supplies the second-order number condition without assuming a simple eigenvalue. For a separable two-level channel at $\mp D$ with equal degeneracy $\Omega$, the susceptibility is $\Omega[(D-\lambda)^{-1}+(D+\lambda)^{-1}]/2$. Its reciprocal is maximized at zero, giving $D/\Omega$. Earlier competing minima are excluded for the local branch derivative. This is not a claim about exact number-projected correlations.

For an observable $O=D$ or $u$ define $L_N=O_N'(0^+)/C_N$ on the two neighboring open shells. At an isolated closure $N_c$ the central difference $K=O_{N_c+2}-2O_{N_c}+O_{N_c-2}$ changes by
$$\delta K=g\sum_{\pm}\frac{\Omega_\pm-1}{\Omega_\pm^2}L_{N_c\pm2}+O(g^2).$$
One pair above or below a filled multiplet gives the same factor $C$. A nonzero initial kink smooths to first order precisely when this derivative has the opposite sign, sharpens for equal signs and needs higher order if it vanishes. The isotope increment $O_{N+2}-O_N$ has derivative $C_{N+2}L_{N+2}-C_NL_N$. Hence a decreasing interval is stable to sufficiently weak pairing if the initial difference is strictly negative. A location shift requires a crossing of such increments or of competing kink magnitudes.

In a frozen diagonal canonical model an orbit outside the multiplet has occupation change $\mathrm{sgn}(\xi_a)|\Delta_a|^2/(4\xi_a^2)+O(g^3)$ for fixed nonzero unperturbed detuning $\xi_a$, with $\Delta_a=g\sqrt C\sum_{b\in F}G_{ab}+O(g^2)$. This follows by expanding the usual Bogoliubov occupation. The Fermi-shell number compensates the sum of these changes. Thus off-shell occupation smearing starts quadratically whereas the two metric terms can be linear. This separates effects often combined in a qualitative smoothing argument. It does not estimate their relative size at physical coupling without the matrix response and the shell gaps.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011013/)

- [Official PC-011013](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/550.json), [Hatta, Oishi and Oka](https://arxiv.org/abs/2605.12023).
- [Duguet et al., zero-pairing limit of HFB states](https://arxiv.org/abs/2006.02871).

## Prior work on this problem

The source presents unpaired nuclear stress moments. The finite anomalous density in the open-shell HFB zero-pairing limit is established. I use it in mixed metric and pairing derivatives at fixed particle number, including the constrained normal response and the change in the mass prefactor. I found no solution under this question ID.
