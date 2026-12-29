# Partial result: Unitary frame transport and order-$\hbar^2$ measure ambiguity in a regulated scalar–tensor model

## Scope (partial result)

This submission is a **partial result** answering the first part of PC-4666 in an explicit finite-regulator reduced model, while **withdrawing any claim to answer the second part** (which physical requirement fixes the metric defining the functional measure when the same quantization rule is applied independently in each conformal frame).

- **What is proved here:** In four spacetime dimensions with inhomogeneous metric and scalar fluctuations plus material clock and rod fields in a fixed clock patch and at finite cutoffs, transporting the measure, state, Weyl ordering, lattice regulator, renormalization conditions, and calibrated rod detector between Jordan and Einstein variables by the half-density unitary $U$ gives identical transition probabilities, dimensionless power spectra, and all-orders $\hbar$ expansions (including two loops and beyond). Moreover, Section 4 and Section 5 quantify exactly—both via the order-$\hbar^2$ Weyl symbol expansion (1) and via an exact one-site operator identity—the non-constant, field-dependent $O(\hbar^2)$ discrepancy that arises when the **same** flat-measure Weyl ordering and lattice-regulator rule is applied independently in different conformal variable sets $b^{(\sigma)} = F^\sigma b$.
- **What remains open (withdrawn from claim):** Applying the same ordering and regulator rule independently in $q^{(\sigma)} = (F^\sigma b, \phi)$ yields a continuous one-parameter family of **physically distinct** quantum Hamiltonians $\widehat{H}^{(\sigma)}_{\rm indep}$ differing at order $\hbar^2$ (and at order $\delta^2$ in the lattice differences), not merely unitarily equivalent representations of one theory. Unitary frame transport of a single fixed theory does not address which $\sigma$ should be chosen when quantizing from scratch. Identifying a physical principle that uniquely fixes the measure metric $\sigma$ among these inequivalent quantizations—or proving from a clearly stated complete set of physical axioms that none can—remains open.

## 1. One model and one clock chart

Use reduced Planck units, signature $(-+++)$ and spatial topology a three-torus. In Jordan variables take the density
$$
 \sqrt{-g}\left[\frac12 F R(g)
 -\frac12 F(1-6a^2)(\partial\phi)^2_g-F^2 V(\phi)
 -\frac12\sum_{A=0}^3(\partial X^A)^2_g\right],
\quad F=e^{2a\phi},\quad a=\tfrac14,\quad
 V=\tfrac12 m^2\phi^2+\tfrac{\lambda}{4!}\phi^4,\quad m,\lambda>0 .
$$
The four material reference fields are part of the model. $X^0$ is real and the other three are circle-valued with one winding in their respective directions. Include the Dirichlet gravitational boundary term with factor $F$ and fix the clock endpoints. Set $g_E=Fg$, keeping both scalar and reference coordinates unchanged. The Einstein density is
$$
 \sqrt{-g_E}\left[\frac12R(g_E)-\frac12(\partial\phi)^2_E
 -V-\frac{1}{2F}\sum_A(\partial X^A)^2_E\right] .
$$
In fact the scalar kinetic coefficient becomes $(1-6a^2)+\frac32(F'/F)^2=1$. The normal derivative in the transformation of the curvature cancels against that in the boundary term. This ensures the reduced cotangent transformation below with no unrecorded endpoint phase.

Use the sector where the fields provide good coordinates $X^0=t,\ X^i=x^i$. This is a local clock choice in the space of histories. Both descriptions use exactly the same sector. The role of reference matter in reduced gravity is discussed, for example, in [Giesel and Vetter](https://doi.org/10.1088/1361-6382/ab26f4). We spell out the reduction as the ordering and regulator matter here.

Write $h_{ij},\pi^{ij},\phi,p_\phi$ for the Einstein spatial canonical variables, $h=\det(h_{ij})$, and use the density momenta
$$
 C=\frac{2}{\sqrt h}\left(\pi^{ij}\pi_{ij}-\tfrac12\pi^2\right)
 -\tfrac12\sqrt h\,R(h)+\frac{p_\phi^2}{2\sqrt h}
 +\sqrt h\left(\tfrac12 h^{ij}\partial_i\phi\partial_j\phi+V\right),\qquad
 C_i=-2h_{ij}\nabla_k\pi^{jk}+p_\phi\partial_i\phi .
$$
These exclude the reference matter. The constraints in the clock chart are
$$
 P_i=-C_i,\quad
 C+\frac{F}{2\sqrt h}(P_0^2+\textstyle\sum_i P_i^2)
       +\frac{\sqrt h}{2F}\textstyle\sum_i h^{ii}=0 .
$$
Take the future-lapse root $P_0=\sqrt D$, where
$$
 D=-2\sqrt h\, C/F-\sum_i C_i^2-h\sum_i h^{ii}/F^2>0.
$$
The lapse fixed by the time condition is $\sqrt h/(F P_0)$ and the spatial coordinate conditions then fix the shift. The gauge-constraint bracket determinant in absolute value is $F P_0/\sqrt h$, exactly the Jacobian for eliminating the four momenta. Equivalently pull back the canonical one-form to obtain reduced Hamiltonian density $-\sqrt D$. This patch is nonempty. For constant spatial metric and fields, a sufficiently large pure-trace momentum makes $C$ sufficiently negative. The patch contains an open set of inhomogeneous data.

Let $q$ denote the six independent components of a positive definite Jordan spatial matrix $b$ and the scalar. The reduced point map at every spatial point is
$$
 y=T(q)=(Fb,\phi).
$$
It is invertible on the whole configuration domain. The cotangent map is $p=T'^t P$ for the two sets of **reduced** momenta, using independent-component pairing. Thus $p_b=F P_h$ and $p_{\phi,J}=p_{\phi,E}+2a\sum_{\alpha=1}^6 h_\alpha P_{h_\alpha}$. This follows directly by substitution in the reduced one-form. In particular the clock reduction has eliminated lapse and shift before quantization. No presumption about canonical equivalence of unreduced lapse momenta is needed. Compare [Gionti and Galaverni](https://arxiv.org/abs/2310.09539).

## 2. A finite regulator and the transported kernel

Use an $N^3$ periodic lattice in the three rod coordinates with spacing $\delta$. Retain all six metric components and the scalar at every site. Define an Einstein symbol $H_E$ as follows.

1. Replace spatial integrals by $\delta^3$ sums. In $C,C_i$ use site momenta divided by $\delta^3$ and centered differences $(f_{x+e_i}-f_{x-e_i})/(2\delta)$. Use the coordinate Christoffel formula for $R(h)$ with the same difference for the derivative of the Christoffel symbols. Treat $\pi^{ij}$ as a density of weight one and use half of each independent off-diagonal momentum in the full symmetric tensor. All matrix inverses are pointwise.
2. Multiply $-\delta^3\sum_x\sqrt{D_x}$ by a smooth cutoff compactly supported where all $D_x>0$ and all matrices are positive definite. For example choose a closed phase-space ball of radius $r$ centered at the constant data above strictly inside that open set. With $v$ the squared Euclidean distance to its center divided by $r^2$, take the cutoff $\beta(1-v)/[\beta(1-v)+\beta(v-1/4)]$ where $\beta(x)=e^{-1/x}$ for $x>0$, zero otherwise. Extend the symbol by zero. More general compact subsets of the same chart can be exhausted by such cutoffs using finite unions. These extra regulators keep all assertions about operators literal.
3. On $L^2(\mathcal Q_E,dy)$, where $\mathcal Q_E$ is the open positive-matrix configuration domain, take the Weyl kernel restricted to the domain, $n=7N^3$,
$$
 K_E(y,y')=\int\frac{d^n P}{(2\pi\hbar)^n}
 e^{i(y-y')\cdot P/\hbar}H_E((y+y')/2,P).
$$
The restricted operator is Hilbert–Schmidt by the full-space Weyl isometry (or Plancherel in $y-y'$). It is self-adjoint by kernel symmetry and boundedness. Thus it generates exact unitary clock evolution. The cutoff is an explicit quantization of the reduced EFT in the chosen chart. We do not require a lattice substitute for the continuum constraint algebra.

The transported Jordan quantization on $L^2(\mathcal Q_J,dq)$ is given by the following concrete kernel and state,
$$
 J(q)=\prod_x F(\phi_x)^6,\qquad
 K_J(q,q')=\sqrt{J(q)J(q')}\ K_E(Tq,Tq'),\qquad
 \psi_J(q)=\sqrt{J(q)}\,\psi_E(Tq).
$$
The off-diagonal scalar derivative of the conformal factor does not enter the triangular determinant. The square root at each end is essential. These formulas fully specify the Jordan discretization, including which products are differenced. For example the derivative of $Fb$ at a site uses the two neighboring **products**. Expanding by the continuum product rule before discretization would change the regulator.

Let $U\psi=\sqrt{J}\,\psi\circ T$. It is onto and isometric by the ordinary finite-dimensional substitution theorem. In particular
$$
 \widehat H_J=U\widehat H_E U^{-1},\qquad
 e^{-it\widehat H_J/\hbar}=U e^{-it\widehat H_E/\hbar}U^{-1}.
$$
For a time-sliced functional integral this prescription gives the full slice measure. Each intermediate $dq$ acquires $J(q)$ from the two adjacent half-densities. The initial and final half-densities transport the wave functions. This is an operator identity for each product of exact short-time evolutions, with no infinite determinant or interchange of two divergent integrals.

## 3. A dimensionless measurement

For example choose an Einstein initial packet with wave function proportional to
$$
 \chi(y)\exp[-|y-y_0|^2/(2\sigma^2)+iP_0^{\rm red}\cdot y/\hbar]
$$
where $\chi$ is the preceding smooth cutoff in configuration variables alone, about the positive constant metric, and $P_0^{\rm red}$ is its chosen reduced momentum center. Use the Jordan packet above. The matter rods measure the Jordan metric. For a nonzero allowed lattice wave vector $k$ define
$$
 Z_k=N^{-3}\sum_x e^{-ik\cdot x}
 \tanh\!\left[\frac16\log(\det b_x/\det b_{\rm ref})\right].
$$
Here $b_{\rm ref}$ is a fixed calibration in the same rod units. The saturation makes this log-volume readout bounded. In Einstein coordinates the argument is $\frac16\log(\det h_x/\det b_{\rm ref})-\frac12\log F_x$. Thus both scalar and metric fluctuations enter the transported detector. The connected power
$$
 \langle Z_k^\dagger Z_k\rangle_t-|\langle Z_k\rangle_t|^2
$$
is identical in both frames by the two operator identities. So are its ratios between modes with nonzero denominators, and all probabilities for transported projection-valued or generalized measurements. This is a finite-clock relational spectrum. No assumption that these rods are a realistic inflationary detector is needed.

## 4. What changes beyond one loop

There is a useful explicit check beyond the measure Jacobian. For a smooth Einstein Weyl symbol $H$ as above define $L=\log J$, $B=T'(q)$ and evaluate the following bracketed expressions at $y=T(q),P=B^{-t}p$. In the interior the transported Weyl symbol through order $\hbar^2$ is
$$
 \begin{aligned}
 H_J(q,p)={}&[H]
 -\frac{\hbar^2}{8}\partial_{p_i}\partial_{p_j}
  [ L_{,ij}H+T^\alpha_{,ij} H_{,y^\alpha}]\\
 &+\frac{\hbar^2}{24}\partial_{p_i}\partial_{p_j}\partial_{p_k}
  [T^\alpha_{,ijk}P_\alpha H]+O(\hbar^4).
 \end{aligned} \tag{1}
$$
Repeated indices run through the site coordinates. To derive (1) insert $q\pm v/2$ into the kernel and Fourier transform in $v$. The log of the prefactor is $L+v_i v_j L_{,ij}/8+\cdots$. The midpoint of the transformed arguments differs from $Tq$ by $T_{,ij}v_i v_j/8+\cdots$ and their difference is $Bv+T_{,ijk}v_i v_j v_k/24+\cdots$. Replace $v_i$ by $i\hbar\partial_{p_i}$ on the Fourier delta. Its linear change of variables cancels $J$. This gives (1), including the positive cubic-term sign. One may localize near the diagonal for the interior expansion, since the smooth compact momentum support suppresses off-diagonal contributions to all orders by integration by parts.

For the local symbol $P_\phi^2$ at one site, or a compactly cut off symbol equal to it near the evaluation point, (1) gives
$$
 (p_\phi-2a b\cdot p_b)^2+6a^2\hbar^2 = (p_\phi-2a b\cdot p_b)^2 + \frac{3}{8}\hbar^2 \qquad (a=\tfrac14).
$$
Indeed $L$ is linear and only the three permutations of a metric index and two scalar indices in the last term survive. Each metric component contributes $(2a)^2\cdot 3\cdot 2/24=a^2$. This also follows by taking the Weyl star-square of the linear-in-momenta generator. More generally, for a one-parameter conformal frame change $b^{(\sigma_0)} = F^{\sigma_0-\sigma} b^{(\sigma)}$ between any two variable sets $q^{(\sigma_0)}$ and $q^{(\sigma)}$ (replacing $2a$ by $\gamma = 2a(\sigma_0-\sigma)$) and any smooth scalar-dependent factor $f(\phi)$, exact conjugation of the Weyl-ordered operator $\mathrm{Op}_W^{(\sigma_0)}(f(\phi) P_\phi^2)$ by the half-density unitary $U_{\sigma,\sigma_0}$ gives the **exact** operator identity (verified symbolically in `verify.py` with no $\hbar^4$ remainder):
$$
 U_{\sigma,\sigma_0}\,\mathrm{Op}_W^{(\sigma_0)}\!\left(f(\phi) P_\phi^2\right) U_{\sigma,\sigma_0}^{-1}
 - \mathrm{Op}_W^{(\sigma)}\!\left(f(\phi)\bigl(p_\phi^{(\sigma)} - 2a(\sigma_0-\sigma)\,b^{(\sigma)}\cdot p_b^{(\sigma)}\bigr)^2\right)
 = 6a^2(\sigma_0-\sigma)^2 \hbar^2 f(\phi)
 = \frac{3}{8}(\sigma_0-\sigma)^2 \hbar^2 f(\phi). \tag{2}
$$
In the reduced discriminant $D = -2\sqrt{h}\,C/F - \sum_i C_i^2 - h\sum_i h^{ii}/F^2$, the scalar kinetic term enters specifically with $f(\phi) = F(\phi)^{-1} = e^{-2a\phi}$, so the difference (2) is a non-constant, $\phi$-dependent order-$\hbar^2$ quantum potential shift $\frac{3}{8}(\sigma_0-\sigma)^2 \hbar^2 e^{-\phi/2}$ whenever $\sigma \neq \sigma_0$. Thus even the scalar momentum sector warns against silently repeating an ordering rule in a new frame. Equation (1) applies to the full interacting lattice Hamiltonian, where $H_{,y^\alpha}$ is also nonzero and produces further field-dependent $O(\hbar^2)$ terms.

A symbol correction alone would not prove equality of all loop contributions. Exact intertwining does. For any finite family of real compactly supported counterterm or interaction symbols add their quantizations with coefficients $c_j$ and transport each kernel. The bounded-operator Dyson expansion in $c_j$ converges on finite time intervals and agrees coefficient by coefficient for transported measurements. At fixed cutoffs the equality also holds for every $\hbar>0$. Consequently whenever the measured quantity has a semiclassical loop expansion its coefficients agree by uniqueness of the asymptotic expansion, including the two-loop coefficient. The exact conclusion needs no summability assumption.

For renormalization, define the parameters by measured quantities in rod units, for instance selected packet transition probabilities and powers at specified times and modes equal to prescribed numbers. Calibration can include as many independent probes as needed. At fixed regulators the maps from bare coefficients to these values are identical, so the solution sets agree, including any finite ambiguities. Transport the same branch of bare parameters and composite-operator counterterms as the cutoffs vary. Every existing matched limit then agrees. This deduction does not assert existence of a UV completion of gravity. In particular the known [one-loop frame discriminant](https://arxiv.org/abs/1812.08187) for separately chosen measures does not invalidate the transported calculation.

## 5. Measure selection across $F^\sigma b$: unitary re-representation versus independent quantization (open part)

To address the second question of PC-4666 clearly, one must distinguish two fundamentally different operations on the continuous conformal family of spatial metric variables
$$
 q^{(\sigma)} = (b^{(\sigma)}, \phi), \qquad b^{(\sigma)} = F^\sigma b, \qquad \sigma \in \mathbb{R}
$$
(where $\sigma=0$ is the Jordan metric $b$ and $\sigma=1$ is the Einstein metric $h=Fb$):

1. **Unitary re-representation of one fixed quantum theory (trivial redundancy):** Start from one fixed regulated quantization—say $\widehat{H}^{(\sigma_0)}_{\rm std}$ defined by the flat coordinate measure $dq^{(\sigma_0)}$, centered differences in $q^{(\sigma_0)}$, and Weyl ordering in $q^{(\sigma_0)}$—and conjugate every operator and state by the half-density unitary $U_{\sigma,\sigma_0}: L^2(\mathcal Q_{\sigma_0}, dq^{(\sigma_0)}) \to L^2(\mathcal Q_\sigma, dq^{(\sigma)})$ with Jacobian $J_{\sigma_0\leftarrow\sigma} = \prod_x F(\phi_x)^{6(\sigma_0-\sigma)}$ (equivalently, pulling $dq^{(\sigma)}$ back to $b$ gives weight $w_\sigma = \prod_x F_x^{6\sigma}$, and multiplying wave functions by $w_\sigma^{-1/2}$ is unitary). By construction, the resulting transported family $\widehat{H}^{(\sigma)}_{\rm trans} = U_{\sigma,\sigma_0}\widehat{H}^{(\sigma_0)}_{\rm std} U_{\sigma,\sigma_0}^{-1}$ preserves every physical probability, clock evolution, and classical principal symbol identically for all $\sigma$. In the Euclidean path-integral language of [Bonanno, Falls and Ferrero](https://arxiv.org/abs/2503.02941), shifting $d\mu \to e^f d\mu$ together with $S \to S + \hbar f$ leaves the combined quantum weight unchanged. This unitary conjugation alone does **not** select $\sigma$, because it describes the exact same quantum theory in different Hilbert-space bases.

2. **Applying the same ordering and regulator rule independently in each variable set $F^\sigma b$ (genuine $O(\hbar^2)$ ambiguity):** Suppose instead that for each $\sigma \in \mathbb{R}$ one applies the **same** quantization prescription independently in $q^{(\sigma)}$: flat coordinate measure $dq^{(\sigma)}$ on $L^2(\mathcal Q_\sigma, dq^{(\sigma)})$, standard Weyl ordering of the classical pulled-back symbol $H^{(\sigma)}_{\rm cl}(q^{(\sigma)}, p^{(\sigma)})$, and centered lattice differences taken directly on $b^{(\sigma)}$ and $\phi$. Call the resulting operator $\widehat{H}^{(\sigma)}_{\rm indep}$. Transporting $\widehat{H}^{(\sigma)}_{\rm indep}$ back to the common reference Hilbert space $L^2(\mathcal Q_{\sigma_0}, dq^{(\sigma_0)})$ via $U_{\sigma,\sigma_0}^{-1}\widehat{H}^{(\sigma)}_{\rm indep} U_{\sigma,\sigma_0}$ exposes **two genuine, non-unitary discrepancies** between different choices of $\sigma$:
   - **Order-$\hbar^2$ ordering/measure discrepancy:** By (1) and the exact operator identity (2), even before discretizing spatial gradients, replacing the transported Weyl symbol by the independently Weyl-ordered symbol in $q^{(\sigma)}$ shifts the operator on the common Hilbert space at order $\hbar^2$. For the scalar kinetic structure $f(\phi) P_\phi^2$ with $f(\phi)=F(\phi)^{-1}=e^{-2a\phi}$ inside $D$, the exact shift is
     $$
      U_{\sigma,\sigma_0}^{-1}\,\mathrm{Op}_W^{(\sigma)}\!\left(F(\phi)^{-1}\bigl(p_\phi^{(\sigma)} - 2a(\sigma_0-\sigma)\,b^{(\sigma)}\cdot p_b^{(\sigma)}\bigr)^2\right) U_{\sigma,\sigma_0}
      - \mathrm{Op}_W^{(\sigma_0)}\!\left(F(\phi)^{-1} P_\phi^2\right)
      = -\frac{3}{8}(\sigma_0-\sigma)^2 \hbar^2 e^{-\phi/2}
     $$
     (at $a=1/4$), and in the full interacting reduced Hamiltonian $-\delta^3\sum_x \sqrt{D_x}$ Eq. (1) yields additional field-dependent $O(\hbar^2)$ shifts from $T^\alpha_{,ij} H_{,y^\alpha}$ and $T^\alpha_{,ijk} P_\alpha H$. Because these shifts depend nontrivially on $\phi$ and the spatial metric rather than being an overall constant, they change energy differences, transition amplitudes, and calibrated rod spectra at order $\hbar^2$.
   - **Order-$\delta^2$ regulator discrepancy:** Independently taking centered lattice differences on $b^{(\sigma)}$ and $F$ rather than on $h = F^{\sigma_0-\sigma} b^{(\sigma)}$ fails the discrete Leibniz rule at order $\delta^2$: for smooth $G(x)=F(\phi(x))^{\sigma_0-\sigma}$ and $B(x)=b^{(\sigma)}(x)$, the two centered differences differ by $\frac{\delta^2}{2}(G'' B' + G' B'') + O(\delta^4)$ (verified in `verify.py`), modifying the finite-cutoff Hamiltonian on inhomogeneous configurations whenever $\sigma \neq \sigma_0$.

Consequently, when the same quantization rule (flat measure + Weyl ordering + lattice regulator) is applied directly in $q^{(\sigma)} = (F^\sigma b, \phi)$, different values of $\sigma$ define **physically inequivalent quantum theories** differing at order $\hbar^2$ (and at finite cutoff $\delta$).

**Status of the measure-selection question (explicitly open):** What fixes $\sigma$ among the inequivalent quantizations $\{\widehat{H}^{(\sigma)}_{\rm indep}\}_{\sigma\in\mathbb{R}}$? In our model, the kinetic coupling of the reference matter $X^A$ identifies $g$ ($\sigma=0$) as the metric read by that apparatus, which fixes how the rod detector $Z_k$ transforms between frames, but it does **not** by itself force the gravitational quantization measure/ordering rule to be flat in $b^{(0)}$ rather than $b^{(1)}$ or another $b^{(\sigma)}$. Classical frame equivalence and unitary transport of one fixed quantization constrain only how a *chosen* quantum theory transforms; they cannot choose among the distinct theories $\widehat{H}^{(\sigma)}_{\rm indep}$. Selecting a preferred metric variable $\sigma$ requires an additional physical input beyond the classical action and unitary frame transport—for example, a microscopic UV completion specifying the fundamental variables, a field-space covariance principle (such as a preferred DeWitt/Vilkovisky metric and covariant ordering rule on configuration space), an anomaly/Ward-identity requirement, or empirical matching of $O(\hbar^2)$ observables to fix the finite counterterms/ordering parameters. Because this work neither supplies a physical requirement that uniquely fixes $\sigma$ nor proves from a complete set of physical requirements that $\sigma$ cannot be fixed, **we withdraw the claim to answer the second part of PC-4666 and present this submission as a partial result.**
