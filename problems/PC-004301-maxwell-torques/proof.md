# Paired sourced Maxwell currents with compensating matter flux and kinetic support torque

Local balance in a specified transverse-potential convention with an electric dipole realization. The mechanical force is distinguished from the source of the reassigned angular current.

## Revision and scope

### Material completion of Section 3

Write $C=\mathbf r\times(P\times B)$, $F=(\mathbf r\times E)\otimes P$ and take divergence on the spatial (second) index. Equation (5) says the Lorentz torque on the bound matter is $\mathbf r\times f_d+P\times E+\dot C-\mathrm{div} F$. The field orbital changes $(+C,-F)$ in Section 3 must be paired with matter orbital changes $(-C,+F)$. Adding $\partial_t(-C)+\mathrm{div}F$ to the Lorentz matter equation cancels both improvements pointwise. The spin equation is unchanged. Total density, total flux and all boundary contributions are then unchanged, including at a finite surface treated as a smooth layer.

For a stationary electric dipole distribution, group the Lorentz forces by their actual centers. The center force density is
$$ f_{\mathrm{kin}}=(P\cdot\nabla)E+\dot P\times B=f_d+\partial_t(P\times B). $$
This follows from the electric field difference across the two charges and the polarization current, followed by Faraday's law. Hence the torque applied to their translational supports is $\mathbf r\times f_{\mathrm{kin}}$. A rigid external clamp supplies its negative to keep the centers still, with the separately transmitted bath and orienting torques included if attached to that clamp. A free charge adds its ordinary force. Equivalently, keep the Lorentz field density, move just $F$ to the matter flux with its opposite on the field side, and use the kinetic source plus $P\times E$. The time derivative is generally nonzero even on a fixed substrate. The verifier tests both balances and that nonvanishing term.

### Scope of priority

The transverse densities have precedents in Stewart (6–8,17). The transverse spin source and flux are related to Nienhuis (21,23–24), and the complementary magnetic balance to Mikhail et al. (10, App. G). We use the established dipole force identity of Crimin and Barnett (5). Hashiyada and Tanaka (2–10) give sourced derivative-field balances. Our comparison uses instantaneous transverse potentials, including the spatially nonlocal longitudinal projection. We supply the charge-dependent orbital dyads and complementary longitudinal stress in the same undifferentiated angular momentum balance, and explicitly keep the opposite matter improvement through dispersive polarization dynamics. We claim neither a first sourced conservation law nor uniqueness under conserved improvements.

**Result.** A charge contribution to the orbital density and two transport terms in its flux restore the full local Lorentz torque in a transverse-potential formulation. The complementary magnetic formulation uses a transverse projection and a longitudinal stress correction. Averaging produces the dual-symmetric vacuum limit without assuming matter is dual symmetric. We also give an explicit split into mechanical dipole spin and orbital torque in a dispersive, potentially absorbing medium.

Use rationalized units with $c=\epsilon_0=\mu_0=1$, real time-dependent fields, a fixed origin and a specified laboratory frame. All free, polarization and magnetization charges and currents are initially counted as matter. Take smooth fields with a fixed Helmholtz inverse, e.g. decaying fields on $\mathbb R^3$. The continuity equations are local in the fields and specified potentials. As for the [free-space formulation, Eqs. (3.18)–(3.19)](https://arxiv.org/pdf/1404.5486), constructing transverse potentials from field strengths alone involves a spatial inverse. We do not assert a unique, manifestly covariant or strictly field-strength-local split.

## 1. A useful sourced identity

Use dummy fields $e,b$ with a transverse vector potential $a$ and sources $j,k$ satisfying

$$
b=\nabla\times a,\qquad \dot a=-e+k,\qquad
\dot e=\nabla\times b-j,\qquad \rho=\nabla\cdot e .
$$

Consequently $\dot b=-\nabla\times e+\nabla\times k$ and $\dot\rho=-\nabla\cdot j$. Flux index $j$ in components below denotes a spatial direction. Write $\mathcal R(T)_{\cdot j}=\mathbf r\times T_{\cdot j}$, and define
$$
p_l=e_m\partial_l a_m,\qquad
T_{lj}=\epsilon_{jmn}b_n\partial_l a_m+\tfrac12\delta_{lj}(e^2-b^2).
$$

Define the following densities and fluxes, denoting a dyad by $\otimes$:

$$
\begin{aligned}
S&=e\times a,&
\Sigma&=(b\cdot a)I-b\otimes a-a\otimes b,\\
L&=\mathbf r\times(p+\rho a),&
\Lambda&=\mathcal R(T)+a\otimes b+
(\mathbf r\times a)\otimes j-(\mathbf r\times k)\otimes e .
\end{aligned}
\tag{1}
$$

Their separate balances are

$$
\begin{aligned}
\dot S+\operatorname{div}\Sigma&=s,\qquad s=-j\times a+e\times k,\\
\dot L+\operatorname{div}\Lambda&=
\mathbf r\times[-\rho e-j\times b+e\times(\nabla\times k)]-s .
\end{aligned}
\tag{2}
$$

Here $\operatorname{div}$ contracts the last index. To prove the first line, expand $\operatorname{div}\Sigma$. The result is $a\times(\nabla\times b)+b\times(\nabla\times a)$ because both $a,b$ are transverse. The second cross product vanishes and the first cancels the curl term in $\dot S$.

For the second line the canonical momentum obeys
$$
\dot p_l+\partial_j T_{lj}=-j_m\partial_l a_m+e_m\partial_l k_m .
$$
Indeed differentiating $b_n$ in $T$ cancels the electric time derivative's curl term, and differentiating $\partial_l a_m$ supplies $\partial_l b^2/2$. Multiplication by $\mathbf r\times$ generates an extra flux divergence term $\epsilon_{ijl}T_{lj}=-b_j\partial_j a_i$. It is exactly cancelled by $\operatorname{div}(a\otimes b)$. This is the opposite spin–orbit improvement of the vacuum currents: the unimproved spin flux is $\Sigma+a\otimes b$ and the unimproved orbital flux lacks this dyad.

Finally $\partial_t(\rho a)+\operatorname{div}(a\otimes j)=\rho(-e+k)+(j\cdot\nabla)a$. Subtracting $\operatorname{div}(k\otimes e)$ cancels $\rho k$ and leaves the two gradient-curl differences in (2). The two new dyads inside the moment contribute $j\times a-e\times k$ when the derivative hits $\mathbf r$. This proves both equations, including the torque terms without a moment arm.

For comparison with kinetic angular momentum, put
$$
\Pi(e,b)=\tfrac12(e^2+b^2)I-e\otimes e-b\otimes b .
$$
The sum in (1) satisfies
$$
S+L=\mathbf r\times(e\times b)+\operatorname{div}[(\mathbf r\times a)\otimes e].
\tag{3}
$$
This follows from $e\times b=p-(e\cdot\nabla)a$. The kinetic density with flux $\mathcal R(\Pi)$ has exactly the summed right hand side of (2) by the Maxwell identities. Thus the sum reproduces the torque **locally**, even before integrating a surface term. For a finite volume the density improvement and its accompanying flux must be kept together. If equality of the *densities* with the kinetic density is desired, subtract the divergence in (3) from $L$ and add the time derivative of its dyad to $\Lambda$. This changes neither balance. We use (1) to keep the named vacuum fluxes themselves.

## 2. Physical electric and complementary choices

Let the actual equations be $\dot E=\nabla\times B-J$, $\dot B=-\nabla\times E$, $\nabla\cdot E=\rho_e$, $\nabla\cdot B=0$. Set $E=E_T+E_L$, $J=J_T+J_L$ by Helmholtz decomposition, with $\dot E_L=-J_L$. Write $f=\rho_e E+J\times B$ for the force on matter.

**Electric convention.** Take $(e,b,a,j,k)=(E,B,A,J,E_L)$, with $\nabla\times A=B$ and $\dot A=-E_T$. Then (1) gives the desired electric-biased densities and fluxes. The field spin source is
$$s_e=-J\times A+E\times E_L,$$
and the orbital source is $-\mathbf r\times f-s_e$. Their sum is exactly minus the Lorentz torque on matter. Ignoring the contact terms in (1) would instead give canonical gradient forces. When the sources and longitudinal field vanish, (1) is the improved electric vacuum pair.

**Complementary convention.** A curl cannot equal $-E$ in a charged region. Take the transverse $C$ with $\nabla\times C=-E_T$. Set $K=\dot C+B$, so $\nabla\times K=J_T$ and $\nabla\cdot K=0$. Use
$$
(e,b,a,j,k)=(B,-E_T,C,0,K)
$$
in (1). The spin source is $s_m=B\times K$ and the raw sum gives $-\mathbf r\times(J_T\times B)$. Keep $S,\Sigma$ and correct the raw orbital quantities by
$$
L_m=L+\mathbf r\times(E_L\times B),\qquad
\Lambda_m=\Lambda+\mathcal R[\Pi(E,B)-\Pi(E_T,B)].
\tag{4}
$$
The correction is the difference of the full and transverse Maxwell moment balances. The transverse fields satisfy ordinary Maxwell equations with zero charge and current $J_T$. Hence after (4) the orbital source is $-\mathbf r\times f-s_m$. This construction also handles a time-dependent longitudinal electric field.

**Dual average.** Average the two corrected pairs with equal weights. The source of spin is $(s_e+s_m)/2$, and that of orbital angular momentum is minus the total matter torque minus this spin source. In free space $E_L=0$, $K=0$ with the fixed inverse, and this average is precisely symmetrization under $(E,B,A)\mapsto(B,-E,C)$ as in [the vacuum paper](https://arxiv.org/abs/1404.5486). This is a convention for ordinary electric matter. It does not give an extra duality symmetry to the constitutive equations.

The exchange can be recorded without ambiguity once a mechanical spin torque $t_s$ on matter is specified. Put $t_o=\mathbf r\times f-t_s$. For any of the three choices, $\chi=s+t_s$ is the internal transfer into field spin: the two field sources are $-t_s+\chi$ and $-t_o-\chi$. For structureless Lorentz charges take $t_s=0$. Below the dipolar choice has an intrinsic torque, and the kinetic partition also changes. The two transfers refer to their stated definitions and cannot be measured as a convention-independent split from the total torque alone.


## 3. A material realization and the mechanical split

For a stationary electric dipole medium take $P=\sum_\alpha P_\alpha$ with
$$
m_\alpha\ddot P_\alpha+\Gamma_\alpha\dot P_\alpha+K_\alpha P_\alpha=E .
$$
Here the positive scalar inertia densities in polarization coordinates, positive symmetric stiffnesses and nonnegative symmetric damping matrices may depend on position. Take $m_\alpha$ time independent. This choice gives a local-in-space causal dispersive susceptibility with tensor resonances. The damping removes power $\sum_\alpha\dot P_\alpha\cdot\Gamma_\alpha\dot P_\alpha$ from the resolved oscillators. Include bound sources $\rho_b=-\operatorname{div}P$, $J_b=\dot P$ in Maxwell's equations. Free charges may be added separately. This model uses the averaged electric field in the oscillator equation and does not assume a universal microscopic local-field factor.

Write $f_b=\rho_b E+J_b\times B$ and $(f_d)_i=P_l\partial_i E_l$. Direct use of Faraday's law gives
$$
\mathbf r\times f_b=
\mathbf r\times f_d+P\times E+
\partial_t[\mathbf r\times(P\times B)]
-\operatorname{div}[(\mathbf r\times E)\otimes P].
\tag{5}
$$
In fact $\dot P\times B=\partial_t(P\times B)+P\times(\nabla\times E)$, and $(P\cdot\nabla)E+P\times(\nabla\times E)=f_d$. The term $P\times E$ comes from differentiation of the moment arm. Thus for a dipole-center convention, **add** $\mathbf r\times(P\times B)$ to the field orbital density and **subtract** $(\mathbf r\times E)\otimes P$ from its flux. The summed field source now equals
$$
-\mathbf r\times(f_{\rm free}+f_d)-P\times E .
$$
This is the same physical balance with a changed field/material transport allocation. The pure Lorentz convention of Section 2 needs no such change.

The internal matter angular momentum $\ell_{\rm dip}=\sum_\alpha m_\alpha P_\alpha\times\dot P_\alpha$ obeys
$$
\dot\ell_{\rm dip}=P\times E-
\sum_\alpha P_\alpha\times(\Gamma_\alpha\dot P_\alpha+K_\alpha P_\alpha).
$$
The last two torques go to the damping bath and orienting matrix, respectively. Add the opposite signs to their balances and use the shifted material current given above. The load on a fixed support must include the kinetic derivative term, even though the shifted local source uses $f_d$. In this convention $t_s=P\times E$, $t_o=\mathbf r\times(f_{\rm free}+f_d)$ for spinless free charges, and $\chi=s+P\times E$ in the two field equations. Adding material and field gives a closed angular balance including the support, or an external torque if the support is held by an external agent.

Several consequences follow.

* Dispersion is retained in the dynamical polarizations. Eliminating them makes the sources history dependent. Replacing $E$ by a frequency-dependent displacement in the vacuum spin flux would omit these source and transport terms.
* In an absorbing solid the resolved field and oscillators alone lose angular momentum to the bath. A spring tensor proportional to the identity gives no restoring torque, whereas an anisotropic crystal can exchange angular momentum even without dissipation.
* Inhomogeneity adds no restriction to the Maxwell identities. Derivatives act on the full $P$ including its spatially varying response. For interfaces retain the bound surface charges and flux jumps, or take a specified smooth-interface limit before multiplying discontinuous fields. Clamps and externally fixed inhomogeneities can absorb torque.
* General conserved magnetization currents and even spatially nonlocal constitutive laws still satisfy Section 2. The specific oscillator spin and force split in (5) is for local electric dipoles. Additional internal stresses or magnetic torques require their own material law. Removing all response and sources, with no residual homogeneous longitudinal fields, removes all the additional terms.

## 4. Checks and relation to existing accounts

[The symbolic check](verify.py) creates a transverse polynomial $W$ from a curl, sets $A=\nabla\times W$, $C=\dot W$, and adds an independent scalar potential. It generates the physical sources by Maxwell's equations. For a further polarization check it writes those sources as $P=\int\nabla\times B\,dt-E$, choosing a solenoidal integration constant. No oscillator assumption is required for identity (5). Exact polynomial residuals vanish in both conventions, including the longitudinal stress correction and dipole repartition. [Nonzero sampled torques](check_output.txt) rule out a trivial source-free check. These local polynomials test the differential identities rather than boundary conditions at infinity.

[Dispersive optical momentum](https://arxiv.org/abs/1706.05493) and [angular balances in gauge-field QED](https://arxiv.org/abs/2405.02143) give context. The construction here concerns real classical fields, a specified force convention and a time-domain material model. It does not require a monochromatic field or a claim about unique photon spin operators.

### Additional sources for the revision

[Stewart](https://doi.org/10.1155/2011/728350) · [Nienhuis](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.93.023840) · [Mikhail et al.](https://arxiv.org/pdf/2511.22114) · [Crimin and Barnett](https://eprints.gla.ac.uk/333585/2/333585.pdf) · [Hashiyada and Tanaka](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.7.L022052)
