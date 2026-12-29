# Massive tadpole reduction for the dyed scalar form factor, a contact mismatch and cut residues

**Partial result for PC-5322.** [Li, Yang and Zhu, Appendix A](https://arxiv.org/abs/2606.27022), comparison with Feynman diagrams, Eqs. (235)–(238) (see also the paragraph after (A.27) in the section-numbered version), already match the CK-dual family to the Feynman-rule integrand at $c_{1,2}=0$, $c_{3,1}=5$, $c_{3,2}=4$ up to a term integrating to zero. I take $\kappa=c_{3,1}-c_{3,2}=1$ from that work. In the displayed unreduced master basis the squared-graph massive sector with half the heavy residue gives $(-17/2-4/D)A_0$ in addition to its triangle and bubble terms. The independent five-point rematch with both light residues and the heavy residue gives $(-9-4/D)A_0$ in the stated local model, a difference of $-A_0/2$. The subtracted one-point sources in (6) and (7) contribute zero under the specified vacuum prescription.

Partial result. The forward polynomial identities, gauge pole subtraction, bleaching, explicit restricted contact comparison and cut residues are retained. The regular part of cut (c) depends on the reference vector for the bare continuation. A unique renormalized gravitational amplitude, a complete off-shell color–kinematics construction and a physical prescription fixing independent finite local terms remain open.

[Review and corrections requested](https://github.com/OpenRSI-Foundation/physics-commons/issues/11225#issuecomment-8149527458) · [Li, Yang and Zhu, Appendix A](https://arxiv.org/abs/2606.27022)

The appendix treats a truncated set and leaves the massive tadpoles open. Below I use a contact prescription to select a representative at this known value. Its square is an algebraic candidate, so agreement with a local gravity calculation is a separate test. All loop expressions are stripped of common couplings and use tree amplitude one. Absorb the symmetry factor for the identical light fields into the definition of the stripped cubic coupling.

## 1. Theory, Color Normalization, and Exact Feynman Rules

Following Section 3.1 and Appendix A of `arXiv:2606.27022`, the dyed Yang–Mills–scalar-Higgs Lagrangian for the operator $\operatorname{tr}(\phi^2)$ is
$$\mathcal{L}^{\overline{\text{YMsH}}}_{\operatorname{tr}(\phi^2)} = -\frac{1}{4}\operatorname{tr}(F_{\mu\nu}F^{\mu\nu}) + \frac{1}{2}(D_\mu \phi)^a (D^\mu \phi)^a + \frac{1}{2}(D_\mu H)^a (D^\mu H)^a - \frac{1}{2} m^2 H^a H^a + \lambda d^{abc} H^a \phi^b \phi^c,$$
where $\phi = \phi^a T^a$ is a single massless real adjoint scalar (so $[\phi,\phi]=0$ and no $\phi^4$ interaction exists), $\bar H = H^a T^a$ is a massive real adjoint scalar of mass $m \equiv m_H$, and we work at order $g^2 \lambda$ (strictly one $\operatorname{tr}(\phi^2)$ insertion).

### 1.1 Color Conventions and Normalization Reconciliation
In `arXiv:2606.27022`, the structure constants are defined by
$$f^{abc} = \operatorname{tr}([T^a, T^b] T^c), \qquad d^{abc} = \operatorname{tr}(\{T^a, T^b\} T^c).$$
With the amplitudes normalization $\operatorname{tr}(T^a T^b) = \delta^{ab}$ (so $T^a = \sqrt{2} T^a_{\text{std}}$, $f^{abc} = i\sqrt{2} f_{\text{std}}^{abc}$, $d^{abc} = \sqrt{2} d_{\text{std}}^{abc}$, and each gauge vertex carries $g/\sqrt{2}$), the $SU(N_c)$ quadratic Casimir contraction satisfies
$$f^{a x y} f^{y x b} = +2 N_c \delta^{ab}.$$
As verified explicitly on $SU(3)$ in `verify_all.py`, this normalization reproduces the exact Appendix A Eq. (A.2) color ratios in terms of $\tilde{C} \equiv N_c\, d^{q a_1 a_2}$:
$$C_1 = d^{q b_1 b_3} f^{b_1 a_1 b_2} f^{b_2 a_2 b_3} = \tilde{C}, \qquad C_2 = d^{q b_1 b_3} f^{b_1 b_2 b_3} f^{b_2 a_1 a_2} = 0,$$
$$C_3 = f^{q b_1 b_3} f^{b_2 b_1 a_1} d^{b_3 b_2 a_2} = \tilde{C}, \qquad C_4 = f^{q b_1 b_3} f^{b_3 b_1 b_2} d^{b_2 a_1 a_2} = 2\tilde{C},$$
$$C_5 = d^{q b_2 a_2} f^{b_2 b_1 b_3} f^{b_3 b_1 a_1} = 2\tilde{C}, \qquad C_6 = C_7 = C_8 = 0,$$
where $C_6, C_7, C_8$ vanish identically because each contains a tadpole factor $f^{b_1 b_3 b_3} = 0$. (In Eq. (3.11) of `arXiv:2606.27022`, $\operatorname{tr}(T^a T^b)=\frac{1}{2}\delta^{ab}$ was mentioned for $d^{ab\mathbf{1}}=\delta^{ab}$; with $\operatorname{tr}(T^a T^b)=\delta^{ab}$, bleaching $T^q \to \mathbf{1}$ gives $\mathcal B_q(d^{qbc}) = 2\delta^{bc}$ and $\mathcal B_q(f^{qbc}) = 0$, which acts homogeneously on both tree and loop amplitudes so that all normalized ratios $\mathcal{F}^{(1)}/\mathcal{F}^{(0)}$ are convention-independent.)

### 1.2 Kinematics and Feynman Rules
All external momenta are outgoing: $p_1 + p_2 + q = 0$, with $p_1^2 = p_2^2 = 0$ and $q^2 = (p_1+p_2)^2 = 2 p_1\cdot p_2 = s_{12}$. Throughout the off-shell construction we treat $s_{12}$ and $m^2$ as independent variables and define the off-shellness parameter
$$\Delta \equiv s_{12} - m^2 = q^2 - m^2.$$
In mostly-minus metric $(+,-,\dots,-)$ and Feynman gauge ($\eta_{\mu\nu}$), the color-stripped vertices (all momenta outgoing, stripping coupling $g/\sqrt{2}$ per gauge vertex and $\lambda$ per $H\phi\phi$ vertex) are:
- $S(k_1, a_1) - S(k_2, a_2) - g_\mu(k_3, a_3)$ for $S \in \{\phi, \bar H\}$: $f^{a_1 a_2 a_3} (k_1 - k_2)_\mu$,
- $\bar H(a_1) - \phi(a_2) - \phi(a_3)$: $d^{a_1 a_2 a_3} \cdot 1$,
- Seagull vertices $H$-$H$-$g$-$g$ and $\phi$-$\phi$-$g$-$g$: $O(g^2)$ contact terms proportional to $\eta_{\mu\nu}$, generating purely scaleless massless gluon tadpoles $\int d^D\ell/\ell^2 = 0$ at one loop.

The two propagator bases of Appendix A are
$$\mathcal P^{\text{A}} = \big\{D_1 = \ell^2,\; D_2 = (\ell + p_1)^2,\; D_{3A} = (\ell + p_1 + p_2)^2\big\},$$
$$\mathcal P^{\text{B}} = \big\{D_1 = \ell^2,\; D_2 = (\ell + p_1)^2,\; D_{3B} = (\ell + p_1 + p_2)^2 - m^2\big\}.$$

---

## 2. Polynomial completion on forward momenta

### 2.1 List of One-Loop Cubic Topologies at $O(g^2\lambda)$
We use the following cubic graph labels with external legs $(1^\phi, 2^\phi, q^{\bar H})$, one $H\phi\phi$ vertex, and two gauge vertices in the specified routing (up to the permutation $\sigma_2$ of $1^\phi \leftrightarrow 2^\phi$, plus scaleless massless $\phi$ tadpoles):

| Topology | Graph description | Propagators $D_i$ | Sym. $S_i$ | Color $C_i / \tilde{C}$ |
| :---: | :--- | :--- | :---: | :---: |
| **(1)** | Massless $(\phi, g, \phi)$ triangle | $D_1 D_2 D_{3A}$ | $2$ | $1$ |
| **(2)** | Massless $\phi$-loop bubble on $s_{12}$ gluon bridge | $s_{12}\, D_1 D_{3A}$ | $4$ | $0$ |
| **(3)** | Massive $(g, \phi, \bar H)$ triangle | $D_1 D_2 D_{3B}$ | $1$ | $1$ |
| **(4)** | 1PR massive $(g, \bar H)$ self-energy on $q^{\bar H}$ bridge | $\Delta\, D_1 D_{3B}$ | $2$ | $2$ |
| **(5)** | 1PR external massless $(g, \phi)$ bubble on $1^\phi$ bridge | $p_1^2\, D_1 D_2$ | $1$ | $2$ |
| **(6)** | Cubic massive $\bar H$-loop tadpole on $q^{\bar H}$ via $g(r)$ | $r^2 \Delta\, (k^2 - m^2)$ | $2$ | $0$ |
| **(7)** | Cubic massive $\bar H$-loop tadpole on $1^\phi$ via $g(r)$ | $r^2 (p_1+r)^2 (k^2 - m^2)$ | $1$ | $0$ |
| **(8)** | Cubic massless gluon tadpole on $q^{\bar H}$ via $g(r)$ | $r^2 \Delta\, \ell^2$ | $2$ | $0$ |


For the last three rows the table records the formal forward routing. The regulated denominators and the momentum-conservation constraint before the forward limit are specified below. In (6) and (7) $k=\ell-q$ at zero injection. The color factors vanish before taking any singular limit. For the graph expression sum over both light-leg orderings and divide each term by its symmetry factor.

### 2.2 Six numerator identities in this routing

1. **Edge $b_2$ (gluon) of Topology (1):**
   $$C_1(1,2) - C_1(2,1) = C_2 \quad \Longrightarrow \quad N_2(p_1, p_2, \ell) = N_1(p_1, p_2, \ell) - N_1(p_2, p_1, \ell).$$
2. **Edge $b_2$ (internal $\phi$) of Topology (3):**
   $$C_3(1,2) + C_3(2,1) = C_4 \quad \Longrightarrow \quad N_4(p_1, p_2, \ell) = N_3(p_1, p_2, \ell) + N_3(p_2, p_1, \ell).$$
3. **Edge $b_3$ (massive $\bar H$) of Topology (3) $\leftrightarrow$ Edge $b_1$ (internal $\phi$) of Topology (1):**
   Keeping the gluon $b_1$ (momentum $\ell$) and internal $\phi$ $b_2$ (momentum $\ell+p_1$) fixed at the $1^\phi$ vertex maps the loop momentum of Topology (1) with $(p_2, p_1)$ to $\ell_1 = \ell - p_2$:
   $$C_3(1,2) + C_1(2,1) = C_5(1,2) \quad \Longrightarrow \quad N_5(p_1, p_2, \ell) = N_3(p_1, p_2, \ell) + N_1(p_2, p_1, \ell - p_2).$$
4. **Edge $b_1$ (gluon) of Topology (4) $\leftrightarrow$ Cubic massive $\bar H$-tadpole (6):**
   Reversing the massive $\bar H$ momentum $k \to -k$ sends $\ell = k - (p_1+p_2) \to -k - (p_1+p_2) = -\ell - 2(p_1+p_2)$:
   $$C_4(k) - C_4(-k) = C_6(k) = 0 \quad \Longrightarrow \quad N_6(p_1, p_2, k) = N_4(p_1, p_2, \ell) - N_4(p_1, p_2, -\ell - 2p_1 - 2p_2).$$
5. **$q$-$1$-$2$ $df$-Jacobi of Topology (6) $\leftrightarrow$ Cubic massive $\bar H$-tadpoles (7):**
   $$C_7(1,2) + C_7(2,1) = C_6 = 0 \quad \Longrightarrow \quad N_7(p_1, p_2, k) + N_7(p_2, p_1, k) = N_6(p_1, p_2, k).$$
6. **Edge $b_3$ (massive $\bar H$) of Topology (4) $\leftrightarrow$ Massless gluon tadpole (8):**
   $$C_4(\ell) - C_4(-\ell) = C_8(\ell) = 0 \quad \Longrightarrow \quad N_8(p_1, p_2, \ell) = N_4(p_1, p_2, \ell) - N_4(p_1, p_2, -\ell).$$


These are identities on the stated kinematic locus. In particular the relations involving the forward graphs constrain polynomials there. They cannot define contact terms away from the locus.

### 2.3 Matching the heavy self-energy

From Appendix A, imposing Topology (1) flip symmetry $N_1(p_1,p_2,\ell) = N_1(p_2,p_1,-\ell-p_1-p_2)$, Jacobi relations (1–2) and (3–4), and the three planar two-particle cuts (a), (b), (c) yields the 4-parameter family:
$$\begin{aligned}
N_1 &= -\tfrac{1}{2}(c_{1,1} - c_{1,2} + 2)m^2 + (c_{1,2} + 1)\ell^2 + c_{1,2}(\ell\cdot p_1) + (c_{1,2} + 2)(\ell\cdot p_2) + c_{1,1}(p_1\cdot p_2), \\
N_2 &= -2(\ell\cdot p_1) + 2(\ell\cdot p_2), \\
N_3 &= -\tfrac{1}{2}(c_{3,1} - 4)m^2 + \tfrac{1}{2}(c_{3,2} - 2)\ell^2 + c_{3,2}(\ell\cdot p_1) + (c_{3,1} - 3)(\ell\cdot p_2) + c_{3,1}(p_1\cdot p_2), \\
N_4 &= -(c_{3,1} - 4)m^2 + (c_{3,2} - 2)\ell^2 + (c_{3,1} + c_{3,2} - 3)(\ell\cdot p_1 + \ell\cdot p_2) + 2 c_{3,1}(p_1\cdot p_2).
\end{aligned}$$

Rewriting $N_4$ in terms of the Basis B propagators $(D_1, D_{3B})$ and $\Delta = s_{12} - m^2$ (holding $m^2$ fixed!) gives
$$N_4 = 4 m^2 + \underbrace{\frac{\kappa + 3}{2}}_{\alpha_\Delta} \Delta \underbrace{-\frac{\kappa + 1}{2}}_{\alpha_1} D_1 + \underbrace{\frac{c_{3,1} + c_{3,2} - 3}{2}}_{\alpha_3} D_{3B}, \qquad \kappa \equiv c_{3,1} - c_{3,2},$$
with the constraint $\alpha_\Delta + \alpha_1 = +1$ independent of $(c_{3,1}, c_{3,2})$. Dividing by $\Delta D_1 D_{3B}$, the coefficient of the reducible massive $\bar H$ tadpole $\frac{1}{\Delta} \mathcal P^{\text{B}}[0,0,1]$ is $\alpha_1 = -\frac{\kappa+1}{2}$.

Evaluating the new Jacobi relations (4–6) and (1–3–5) on this 4-parameter family gives two remarkable exact formulas:
$$N_6(p_1, p_2, k) = 2(\kappa + 1)(k\cdot p_1 + k\cdot p_2) = -2(\kappa + 1)(k\cdot q) = +4\alpha_1 (k\cdot q),$$
$$N_5(p_1, p_2, \ell) = \frac{c_{1,1} - c_{1,2} + c_{3,1} - 2}{2}\Delta + \left(c_{1,2} + \frac{c_{3,2}}{2}\right)\ell^2 + (c_{1,2} + c_{3,2} + 2)(\ell\cdot p_1) + (c_{3,1} - c_{1,2} - 5)(\ell\cdot p_2).$$
Notice that the $m^2$ term in $N_5$ vanishes **automatically**!

[Li, Yang and Zhu, Appendix A](https://arxiv.org/abs/2606.27022), comparison with Feynman diagrams, Eqs. (235)–(238) (see also the paragraph after (A.27) in the section-numbered version), already match the CK-dual family to the Feynman-rule integrand at $c_{1,2}=0$, $c_{3,1}=5$, $c_{3,2}=4$ up to a term integrating to zero. I take $\kappa=c_{3,1}-c_{3,2}=1$ from that work. The following check explains the representative used here. Changing $(5,4)$ to $(4,3)$ leaves both $\alpha_\Delta$ and $\alpha_1$ unchanged and decreases $\alpha_3$ by one. Thus $N_4$ shifts by $-D_{3B}$, giving $-1/(\Delta D_1)$ after division. This is scaleless in dimensional regularization. Equivalence after integration in the gauge problem alone cannot justify squaring a representative.

In a routing that retains numerator contacts, the scalar pair in the self-energy has current $\ell-2q$. Matching its Feynman-gauge square on graph (4) gives
$$(\ell-2q)^2=4m^2+2\Delta-D_1+2D_{3B}.$$
This reproduces the input $\alpha_1=-1$, equivalently $\kappa=1$. The term proportional to $D_{3B}$ leaves a scaleless integral, and matching even that term gives $c_{3,2}=3$. Taking the coefficients of $\ell\cdot p_2$ and $\Delta$ in $N_5$ to vanish is a convenient choice, giving $(c_{1,1},c_{1,2},c_{3,1},c_{3,2})=(-3,-1,4,3)$. A representative satisfying the six displayed relations is

$$\begin{aligned}
N_1(p_1, p_2, \ell) &= -3(p_1\cdot p_2) - (\ell\cdot p_1) + (\ell\cdot p_2), \\
N_2(p_1, p_2, \ell) &= -2(\ell\cdot p_1) + 2(\ell\cdot p_2), \\
N_3(p_1, p_2, \ell) &= \tfrac{1}{2}\ell^2 + 3(\ell\cdot p_1) + (\ell\cdot p_2) + 4(p_1\cdot p_2), \\
N_4(p_1, p_2, \ell) &= \ell^2 + 4(\ell\cdot p_1) + 4(\ell\cdot p_2) + 8(p_1\cdot p_2) = (\ell + 2p_1 + 2p_2)^2 = N_4^{\text{feyn}}, \\
N_5(p_1, p_2, \ell) &= \tfrac{1}{2}\ell^2 + 4(\ell\cdot p_1), \\
N_6(p_1, p_2, k)    &= 4(k\cdot p_1 + k\cdot p_2) = -4(k\cdot q) = N_6^{\text{feyn}}, \\
N_7(p_1, p_2, k)    &= 4(k\cdot p_1) = N_7^{\text{feyn}}, \\
N_8(p_1, p_2, \ell) &= 8(\ell\cdot p_1 + \ell\cdot p_2) = -8(\ell\cdot q) .
\end{aligned}$$

The Ward contraction for this routing is $\ell\cdot(2q-\ell)=\Delta-D_{3B}$. It cannot be discarded before a division by $\Delta$.

## 3. Regulator and the heavy-leg pole

Write $M=m^2$, $s=M+\Delta$, $U=D_1,V=D_2,W=D_{3B}$. The masters are $A=A_0(M)=\int 1/W$ and $B(s)=\int 1/(UW)$ with the usual $+i0$ and common loop measure $d^D\ell/(2\pi)^D$. Work in pure dimensional regularization, $D=4-2\epsilon$. Set scaleless integrals to zero. For the massless external gauge bubbles this is the on-shell massless prescription. In graph (5), $N_5=-3U/2+2V-2p_1^2$ if this polynomial is continued directly. After cancelling the scaleless single denominators, division by $p_1^2$ leaves a massless bubble. With $\Re\epsilon<0$ this is proportional to $(-p_1^2)^{-\epsilon}$ and tends to zero before Laurent expansion. The square has one additional power of $p_1^2$. This argument does not apply to a massive vacuum insertion.

The Feynman-parameter representation of $B(s)$ has weight $[xM-x(1-x)s]^{-\epsilon}$ and common prefactor $i\Gamma(\epsilon)/(4\pi)^{D/2}$. Approach shell from below and differentiate at $\Re\epsilon<0$ before analytic continuation. At threshold the weight is $M^{-\epsilon}x^{-2\epsilon}$. The differentiated integral divided by the undifferentiated one gives
$$
\frac{\epsilon}{M}\frac{\int_0^1 x^{-1-2\epsilon}(1-x)\,dx}{\int_0^1x^{-2\epsilon}\,dx}=-\frac1{2M},
\qquad B(M)=\frac{D-2}{2(D-3)}\frac{A}{M}.
$$
The latter follows from $A=i\Gamma(\epsilon)M^{1-\epsilon}/[(4\pi)^{D/2}(1-\epsilon)]$. For graph (4) the stripping in `1 gives
$$\Sigma_g(s)/\tilde C=2[(4M+2\Delta)B(s)-A].$$
Its shell value is $2(D-1)A/(D-3)$ after stripping $\tilde C$ and its shell derivative vanishes. Our sign convention defines the external-leg insertion as $+\Sigma(s)/\Delta$. Subtract $\Sigma(M)$ and $\Delta\Sigma'(M)$ before taking the limit in this quotient. The renormalized quotient vanishes, leaving the field factor $+\Sigma'(M)/2$ per external leg. A separate finite coupling counterterm would change the answer. These are dimensionally continued identities, with no statement of infrared finiteness at $D=4$.

## 4. Bleaching the gauge representative

As established in Appendix A of `arXiv:2606.27022`, loop-level bleaching $\mathcal B_q$ ($T^q \to \mathbf{1}$) must be applied **before** internal color contraction $\mathcal C$. With $\operatorname{tr}(T^a T^b) = \delta^{ab}$:
$$\mathcal B_q(f^{qbc}) = 0, \qquad \mathcal B_q(d^{qbc}) = 2\delta^{bc}.$$
Applying $\mathcal C \circ \mathcal B_q$ across all eight topologies:
- **Topologies (3), (4), (6), (8):** Each contains $f^{q b_1 b_3}$ (or $f^{q b_2 b_1}$), so $\mathcal B_q(C_{3,4,6,8}) = 0$ identically **before** contraction. Every massive-$\bar H$ loop and every 1PR $\bar H$-pole diagram drops out completely.
- **Topologies (2), (7):** $\mathcal B_q(C_2) = 2\delta^{b_1 b_3} f^{b_1 b_2 b_3} f^{b_2 a_1 a_2} = 0$; $\mathcal B_q(C_7) = 0$ since $f^{b_1 b_3 b_3}=0$.
- **Topology (5):** $\mathcal C \circ \mathcal B_q(C_5) = 2\delta^{b_2 a_2} f^{b_2 b_1 b_3} f^{b_3 b_1 a_1} = 4 N_c \delta^{a_1 a_2}$, multiplying a strictly scaleless massless external-$\phi$ bubble (vanishing in dimensional regularization).
- **Topology (1):**
  $$\mathcal C \circ \mathcal B_q(C_1) = 2\delta^{b_1 b_3} f^{b_1 a_1 b_2} f^{b_2 a_2 b_3} = 2(2 N_c \delta^{a_1 a_2}) = \mathbf{4 N_c \delta^{a_1 a_2}},$$
  whereas contracting first and bleaching second gives $\mathcal B_q \circ \mathcal C(C_1) = \mathcal B_q(N_c d^{q a_1 a_2}) = 2 N_c \delta^{a_1 a_2}$. Thus $\mathcal C$ and $\mathcal B_q$ fail to commute by an exact **factor of 2 even on Topology (1)**!

Combining $\mathcal C \circ \mathcal B_q(C_1) = 4 N_c \delta^{a_1 a_2}$ with $\frac{g^2}{2}$, symmetry factor $\frac{1}{S_1} = \frac{1}{2}$, $\sum_{\sigma_2}$ (factor $2$), and dividing by the bleached tree form factor $\mathcal B_q(d^{q a_1 a_2}) = 2\delta^{a_1 a_2}$ yields, for generic $q^2=s_{12}\ne 0$ in this representative ($N_1 = \frac{1}{2} D_1 - D_2 + \frac{1}{2} D_{3A} - 2 s_{12}$):
$$\frac{\mathcal{F}^{(1)}_{\operatorname{tr}(\phi^2)}(s_{12})}{\mathcal{F}^{(0)}_{\operatorname{tr}(\phi^2)}} = \frac{(g^2/2) \cdot 2 \cdot (1/2) \cdot 4 N_c \delta^{a_1 a_2}}{2\delta^{a_1 a_2}} \int \frac{d^D\ell}{(2\pi)^D} \frac{N_1}{D_1 D_2 D_{3A}} = g^2 N_c \Big[-2 s_{12} C_0^{\text{A}}(s_{12}) - B_0(s_{12}; 0, 0)\Big]$$


Here $C_0^{\rm A}=\int 1/(UV D_{3A})$. The simplification uses vanishing massless bubbles on the two null external momenta. The bleaching calculation tests the surviving gauge graphs and cannot fix a color-zero contact.

## 5. Squared graphs and the independent local calculation

### 5.1 Master reduction before eliminating the threshold bubble

Let $C_B=\int1/(UVW)$, $B=B(M)$. The massive triangle numerator is $N_3=-U+V+W/2+2M+3\Delta/2$ and the heavy numerator is $N_4=-U+2W+4M+2\Delta$. At threshold let $T(f)=\int f/(UVW)$. A factor of $W$ leaves scaleless integrals for the quadratic polynomials here. The other entries are
$$
T(1)=C_B,\quad T(U)=A/M,\quad T(V)=B,\quad T(UV)=A,\quad
T(U^2)=(2-2/D)A,\quad T(V^2)=A/2.
$$
For the first quadratic term shift to $j=\ell+p_1$. The vector integral of $j$ over $VW$ is $-p_2 (D-2)A/(DM)$, since the parameter average of $x$ with weight $x^{-\epsilon}$ is $(D-2)/D$. For the other term use $2\ell\cdot(p_1+p_2)=W-U-\Delta$ and Lorentz covariance of the $UW$ bubble. Thus
$$2T(N_3^2)=8M^2 C_B+8MB+(-7-4/D)A.$$
For the bubble $\int U/W=(M+s)A$ by shifting the integration variable. This gives
$$
\Sigma_{\rm sq}(s)=\int\frac{N_4^2}{UW}=(4M+2\Delta)^2B(s)-(6M+3\Delta)A.
$$
The residue is $2(D+1)MA/(D-3)$ and the derivative is $8MB-3A$. The massive-sector candidate after half the residue derivative is therefore
$$
8M^2 C_B+12MB+(-17/2-4/D)A.
$$
We have kept $B$ as a distinct label for comparing reductions, despite its threshold relation to $A$. The discrepancy below also survives eliminating $B$. No claim about a physical coefficient follows from squaring the subtracted gauge integrand alone.

### 5.2 Regulated massive-loop vacuum insertions in graphs (6) and (7)

A closed, translation-invariant one-point function carries $(2\pi)^D\delta^D(r)$. A value of its amputated loop at a general nonzero bridge momentum cannot be inferred from the forward cut. We specify the following extension and subtraction. Strip the delta function from the one-point coefficient and multiply **both** that coefficient and its counterterm by the same smooth approximate delta function $f_\sigma(r)$. In the attached tree impose $q+p_1+p_2+r=0$. Keep
$$
(P,M)=(q,m),(p_1,0),(p_2,0),\quad
x=P^2-M^2,\quad d=(P+r)^2-M^2,\quad b=r^2-\mu_b^2 .
$$
All three external virtualities and $\mu_b^2$ are nonzero. Use generic momenta away from $bd=0$, or common pole prescriptions. Here $\mu_b$ only regulates multiplication of the bridge by the source. One may take compact support near zero avoiding the poles at fixed regulators. In particular graph (6) has denominator $bd$ after the massive loop integration, with $d=(p_1+p_2)^2-m^2$, which differs from $x$ away from the forward limit.

**Cubic numerator prescription.** For the pair $k+r/2,-k+r/2$ the difference momentum is $2k$. The other scalar pair has difference $2P+r$. Continue the squared current as $[2k\cdot(2P+r)]^2$ with the loop coefficient defined at zero injection. Per occurrence, before graph weights, dimensional regularization gives
$$
\int_k\frac{4k_\mu k_\nu}{k^2-m^2}=4C\eta_{\mu\nu},
\qquad C=\frac{m^2}{D}A_0(m^2),
$$
by Lorentz invariance and $\int_k1=0$. In the gauge amplitude the closed color factor already vanishes. In the squared current the unrenormalized insertion is
$$
4C f_\sigma(r)\frac{(2P+r)^2}{bd}
=4C f_\sigma(r)
\left[\frac{2}{b}+\frac{4M^2+2x-\mu_b^2}{bd}-\frac1d\right].
$$
The first term cancels the neighboring scalar propagator and the last cancels the bridge. Omitting the $\mu_b^2$ term would spoil the identity. At $r=0$ with the virtualities fixed, the expression divided by $f_\sigma$ is $16C(M^2+x)/(b x)$. For a massless leg it equals $16C/b$, so setting $p_i^2=0$ in the numerator alone is invalid.

Define subtraction on the **whole source** by $4C\eta_{\mu\nu}\mapsto(4C-4C)\eta_{\mu\nu}$ before propagator cancellations, with identical smearing, routing, weights and attached current. The counterterm thus cancels all three displayed terms at finite regulators. This prescription removes the full one-point coefficient, including its finite part. Subtracting only the pole residue of the forward tree would leave the contact terms undetermined.

**Vacuum condition in a metric and dilaton description.** Write the stripped loop sources as $T_h^{\mu\nu}=t_h\eta^{\mu\nu}$ and $T_\varphi=t_\varphi$. Choose the linear terms of $\delta\Lambda\sqrt{-g}+\delta t\sqrt{-g}\,\varphi$ to impose $t_h+t_h^{\rm ct}=t_\varphi+t_\varphi^{\rm ct}=0$ at the chosen flat background. Denote these two sums by $\bar t_h,\bar t_\varphi$. With coupling factors included in the vertices, the complete one-source attachment to the normalized tree has the form
$$
\frac{f_\sigma(r)}{b}\left[
-\frac{2\bar t_h}{D-2}\left(\operatorname{tr}W_h+
\sum_{P}\frac{\operatorname{tr}V_h(P,-P-r)}{d_P}\right)
+\bar t_\varphi\left(W_\varphi+
\sum_P\frac{V_\varphi(P,-P-r)}{d_P}\right)\right].
$$
Here the de Donder numerator sends $\eta$ to $-2\eta/(D-2)$, $V$ emits from a scalar line and $W$ emits directly from the $H\phi^2$ vertex, including its metric volume factor and dilaton dressing. For example, in the convention $V_h^{\mu\nu}(u,v)=2[u^\mu v^\nu+v^\mu u^\nu-\eta^{\mu\nu}(u\cdot v+M^2)]$,
$$
\operatorname{tr}V_h(P,-P-r)=-4M^2+(D-2)(x+d-r^2).
$$
Thus the $d$ and $r^2$ cancellations in this current, as well as the direct $W$ contacts, multiply vanishing source sums. This argument applies separately to each field and does not require identifying the two off-shell continuations.

**LSZ and scope.** After the source subtraction take the forward limit at fixed virtualities, remove the bridge regulator, then take the external pole limits. The source-induced two-point insertion on each leg vanishes as a function of $x$ in a punctured neighborhood of zero and extends by zero. Both its mass shift and its derivative vanish. The direct vertex insertion also vanishes. In the half-residue convention of this calculation,
$$
\delta\mathcal M_{\rm vac}^{\rm OS}
=\delta V_{\rm vac}+\tfrac12\left[
\Sigma_{H,\rm vac}'(m^2)+2\Sigma_{\phi,\rm vac}'(0)\right]=0 .
$$
This statement concerns only terms explicitly proportional to the subtracted one-point sources. A separate local numerator proportional to $r^2$ can cancel a bridge and produce an ordinary local interaction. Its assignment cannot be fixed by the forward residue. In particular a massive-loop contraction of $H^3\phi^2$ or $H^2(\partial\phi)^2$, or a finite $H\phi^2$ counterterm, needs independent matching. The vacuum condition supplies no compensating finite term for a discrepancy in that matching.

### 5.3 Five-point matching and the three external residues

Here is a separate calculation in a specified local completion. It concerns the massive-loop sector after subtraction of the complete vacuum one-point functions, with no independently fitted one-loop $H\phi^2$ vertex. Write $M=m^2$, $A=A_0(M)$, $B(Q)=B_0(Q;0,M)$, $B=B(M)$, $C=C_0^{\rm B}(M)$. Retain $B$ separately from $A$ in the comparison.

**Rules.** Use reduced vertices with positive scalar denominators and unit $H\phi^2$ vertex. For scalar momenta $u,v$ outgoing and mass squared $n$, use
$$
 T_n^{\mu\nu}=2[u^\mu v^\nu+v^\mu u^\nu-\eta^{\mu\nu}(u\cdot v+n)],\qquad
 L_n=4n/\sqrt{D-2}
$$
for the graviton and dilaton. The insertion contacts with these fields are $-2\eta^{\mu\nu}$ and $4/\sqrt{D-2}$. Contract symmetric tensors by $T:P:R=T:R-\mathrm{tr}(T)\mathrm{tr}(R)/(D-2)$. These are reduced signs throughout, including for contact exchange. For example they follow from taking minus the action vertex, $g=\eta-4h$ to linear order, scalar kinetic terms minimally coupled and the mass and insertion terms $-(M H^2+H\phi^2)e^{4\varphi/\sqrt{D-2}}/2$ times $\sqrt{-g}$, with couplings stripped.

Choose the following scalar vertices at **all** virtualities, keeping $\alpha,\beta$ fixed throughout:
$$
 U_{HH\phi\phi}=(p+p')^2-\beta(p^2+p'^2),\quad
 W_{HHHH}=4M+\alpha\sum_i(k_i^2-M),\quad
 V_{HHH\phi\phi}=V ,
$$
where $p,p'$ are the light momenta. One may set $\alpha=\beta=1$ for the two derivative vertices of the initial proposal. At $\alpha=\beta=0$ the quartic terms in the action are $-\partial_\mu(H^2)\partial^\mu(\phi^2)/4-4M H^4/4!$. To this order the changes follow from $H\mapsto H-\alpha H^3/6$ and $\phi\mapsto\phi+\beta H^2\phi/2$ in the free and insertion terms. The induced insertion contact is included below. Additional powers of the gravitational coupling from transforming interactions are beyond the order considered, and the local Jacobian gives a scaleless integral in dimensional regularization.

**Rematch.** For one pair of on-shell heavy momenta $h_a,h_b$, put $K=h_a+h_b$, $s=K^2$. For each of the three remaining legs $r$ put $n_r=p_r^2$, $d_r=(K+p_r)^2-n_r$, $y_r=(h_a-h_b)\cdot p_r$. The squared cubic numerator is $4y_r^2$. Direct contraction of $T_M(h_a,h_b)$ with $T_{n_r}(p_r,-K-p_r)$, including the dilaton product, gives $4y_r^2-(s-d_r)^2$. At $d_r=0$ the difference divided by $s$ is $s$, giving the mixed on-shell contact and, in the three heavy channels, $\sum s=4M$. The contraction with the insertion contacts is $-4s$. Thus the five-point difference between the cubic squares and these exchanges, for this pair, is
$$
 \sum_r\frac{(s-d_r)^2}{s d_r}+4=\sum_r\frac{s}{d_r}-1,
 \qquad \sum_r d_r=s .
$$
The three choices of heavy pair have common heavy denominator $f=(p_1+p_2)^2-M$ and $\sum_{a<b}s_{ab}=4M+f$. The six light exchanges use $s/d_i-\beta$ each. The heavy exchange uses $4M/f+\alpha$. Subtracting them leaves
$$
 V=-2+6\beta-\alpha .
$$
This agrees with transforming the insertion in the action. In particular the two derivative vertices require $V=3$.

**Loop.** Let $Q=q^2$, $k=\ell-q$, $a=\ell^2$, $b=(\ell+p_1)^2$, $c=k^2-M$. The tensor contractions above give triangle numerator $4M(M-a+b+c)$ and insertion bubble numerator $-4(a-c)$ at $Q=M$. The mixed bubble uses $a-\beta b$. In the common loop measure
$$
 \int\frac{1}{bc}=\frac A M,\qquad
 \int\frac{k^\mu}{bc}=\frac{2p_2^\mu}{D}\frac A M,\qquad
 \int\frac{a}{bc}=(2-2/D)A .
$$
Indeed $b=(k-p_2)^2$, and the Feynman parameter on $c$ has weight $x^{D/2-2}$ with mean of $1-x$ equal to $2/D$. These identities give
$$
 \mathcal V=\int\left[
 \frac{8M(M-a+b+c)}{abc}-\frac{4(a-c)}{ac}
 +\frac{2(a-\beta b)}{bc}+\frac V{2c}\right]
 =8M^2C+8MB+(-9-4/D+\beta-\alpha/2)A .
$$

The heavy exchange numerator at general $Q$ is $16MQ-8Ma+8(M+Q)c$. Its scalar seagull uses $W=4M+2\alpha(Q-M+c)$. The analogous light seagull has $U(p,-p)=-2\beta p^2$. Each closed identical scalar pair has weight $1/2$. Dropping scaleless terms gives
$$
 \Sigma_H(Q)=16MQ B(Q)+[-6M+\alpha(Q-M)]A,\qquad
 \Sigma_\phi(p^2)=-\beta p^2 A .
$$
These are the massive contributions. With the pole subtraction of §3.2, $\delta m_H^2=2(D+1)MA/(D-3)$ and $\delta m_\phi^2=0$. Using $B'(M)=-B/(2M)$, the respective half-residues are $4MB+\alpha A/2$ and $-\beta A/2$ on **each** light leg. Equivalently these three factors enter the insertion through the field counterterms, only once. The sum is
$$
 \mathcal V+\tfrac12\Sigma_H'(M)+2\cdot\tfrac12\Sigma_\phi'(0)
 =8M^2 C+12MB-(9+4/D)A.
$$
The $\alpha,\beta$ dependence cancels. This differs from the §5.1 squared-graph prescription at $\kappa=1$ by $-A/2$. Using $V=-2$ and $\beta=0$ in the vertex graphs while setting $\alpha=1$ in the external leg omitted the change $-\alpha/2$ in $\mathcal V$. A nonlinear redefinition cannot repair that difference. Equality in this comparison would require an additional contribution $+A/2$ on the local-theory side, for example a separately specified matching counterterm in the normalized insertion. A one-loop local multiple of the tree vertex changes neither these tree matches nor the two-particle cuts, so the calculation does not determine such a coefficient. The comparison is before a separate UV prescription for the insertion.

[Exact contraction and reduction check](check_metric.py) uses Python 3 and SymPy.

## 6. Cut checks and limitations

For cut (a) impose $\ell^2=(\ell-q)^2=0$. With $t=2\ell\cdot p_1$ and $u=2\ell\cdot p_2=-s-t$, the two orderings and graph (2) give
$$
\frac12\left[\frac{(-2s-t)^2}{t}+\frac{(-2s-u)^2}{u}+\frac{(u-t)^2}{s}\right]
=-2\left(\frac{tu}{s}+\frac{su}{t}+\frac{st}{u}\right).
$$
For cut (b) put $V=W=0,\Delta=0$. Then $U=-t$ and $N_3=2M+t$ giving $(2M+t)^2/(-t)$. These are checks of the four-scalar exchange expressions in the squared convention. They do not determine the contact terms of `5.

### Cut (c), pole residues and a finite-part diagnostic

 Use the routing $\ell^2=0$, $(\ell-q)^2=m^2$, $q^2=m^2+\Delta$. Put $M=m^2$, $t_i=2\ell\cdot p_i$, $(t_1,t_2)=(t,u)$, so $t+u=-\Delta$. Set $r=2q-\ell$ and $e_i=2p_i+\ell$. The right tree has scalar legs $p_1,p_2,q-\ell$ and massless leg $\ell$. Emission from these three scalar legs gives the stripped double-copy tensor
$$R=\frac{e_1\otimes e_1}{t}+\frac{e_2\otimes e_2}{u}+\frac{r\otimes r}{\Delta}.$$
Indeed the scalar emission vertex is $2p+\ell$ with propagator $1/(2p\cdot\ell)$ for each on-shell scalar $p$. Their sum $e_1+e_2+r=\ell$ vanishes against a transverse polarization, as required for the three tree numerators. Consequently $\ell\cdot R=\ell$ is longitudinal. On the left the bare continuation of the three-point double copy is $r\otimes r$, with $\ell\cdot r=\Delta$.

For a null reference $n$ define $P=\eta-(\ell n+n\ell)/(\ell\cdot n)$, $\chi=r\cdot n/(\ell\cdot n)$ and $b_i=e_i\cdot n/(\ell\cdot n)$. Summing the full tensor product of transverse vector states (graviton, dilaton and antisymmetric tensor) gives a projector in each factor. For this choice of bare continuation the projected product is
$$C_P=\sum_{i=1}^2\frac{(rPe_i)^2}{t_i}+\frac{(rPr)^2}{\Delta},\quad
rPe_i=-2M-\Delta-(1+\chi)t_i-\Delta b_i,\quad rPr=4M+2\Delta(1-\chi).$$
Here $\ell\cdot e_i=t_i$ and $\ell\cdot(2q-\ell)=\Delta-D_{3B}$ even before imposing the cut. The canonical graph expression instead has $N_{3,i}=2M+t_i+3\Delta/2$ and $N_4=4M+2\Delta$.

Both products have residue $16M^2$ at $\Delta=0$ for fixed nonzero $t$. Taking each scalar-channel residue first, at $t=0$ or $u=0$ with $\Delta\ne0$, gives $4M^2$ in the subsequent $\Delta\to0$ limit for regular reference choices. The two scalar divisors coalesce at $\Delta=0$, so these are separately routed residues. For the finite diagnostic take generic complex cut kinematics with fixed $t\ne0$ and regular $n$ as $\Delta\to0$. With $\chi_0=\chi|_{\Delta=0}$, the two scalar terms tend together to $8M(1+\chi_0)$. Subtracting $16M^2/\Delta$ from the last term leaves $16M(1-\chi_0)$. Hence
$$\operatorname{FP}_{\Delta=0} C_P=24M-8M\chi_0,\qquad
\operatorname{FP}_{\Delta=0}\left(\sum_i N_{3,i}^2/t_i+N_4^2/\Delta\right)=24M.$$
This reference dependence is possible because the external massive leg is off shell during the subtraction. The projected product away from the pole is a diagnostic of that continuation. Only the stated residues are independently matched by this cut. Neither a reference-independent finite cut nor a physical LSZ correction follows from subtracting this integrand pole. See [the symbolic check](check_cut_c.py).

## Status

Partial result. The forward polynomial identities, gauge pole subtraction, bleaching, explicit restricted contact comparison and cut residues are retained. The regular part of cut (c) depends on the reference vector for the bare continuation. A unique renormalized gravitational amplitude, a complete off-shell color–kinematics construction and a physical prescription fixing independent finite local terms remain open.

[Review and corrections requested](https://github.com/OpenRSI-Foundation/physics-commons/issues/11225#issuecomment-8149527458) · [Li, Yang and Zhu, Appendix A](https://arxiv.org/abs/2606.27022)
