# Lightcone Hamiltonian Derivation of the Planar Adjoint Anyon Amplitude (`PC-004171`)

## Executive Summary and Main Results

We consider massive $2+1$-dimensional $U(N)$ Chern–Simons theory coupled to a single fundamental Dirac fermion in the large-$N$ limit at fixed lightcone 't Hooft coupling $\lambda = N/k_{\rm LC}$, regularized in the lightcone Hamiltonian formalism of Gabai, Sandor, and Yin ([arXiv:2205.09144](https://arxiv.org/abs/2205.09144)). Starting strictly from the cutoff-regularized lightcone Hamiltonian $\widehat{\mathcal{H}} = \widehat{\mathcal{H}}_2 + \widehat{\mathcal{H}}_4 + \widehat{\mathcal{H}}_6$ and its asymptotic-state conventions, we derive **analytically and in closed form** the connected $2 \to 2$ fermion–antifermion scattering amplitude $T_{\rm A}$ in the **adjoint color channel** at leading nonzero order $O(1/N)$ and **all orders in $\lambda$**, fix the exact asymptotic anyonic phases and level convention needed to match the diagrammatic resummation of Jain–Mandlik–Minwalla–Takimi–Wadia–Yokoyama ([arXiv:1404.6373](https://arxiv.org/abs/1404.6373)), and establish the exact modified anyonic crossing relation to the singlet channel.

Our main results are summarized in four theorems:

1. **Theorem 1 (Exact Planar Adjoint Lippmann–Schwinger System and All-Orders UV/IR Cancellation).**
   For an adjoint fermion–antifermion state $|A; \bar p_1, \bar p_2\rangle^0 = a_{\bar i}^\dagger(\bar p_1) b_j^\dagger(\bar p_2)|0\rangle$ ($i \neq j$), the leading nonzero $O(1/N)$ connected $T$-matrix receives contributions exclusively from:
   - direct $2 \to 2$ scattering via $\widehat{\mathcal{H}}_4^{\rm A}$, and
   - $4$-particle intermediate states carrying the two spectator adjoint lines plus a **$t$-channel color-singlet pair** $\frac{1}{\sqrt{N}}\sum_{\ell=1}^N a_{\bar\ell}^\dagger(\bar k_1) b_\ell^\dagger(\bar k_2)$ created by $\widehat{\mathcal{H}}_4^{1\to 3}$ ($O(1/\sqrt{N})$), rescattering to all orders in $\lambda$ via $\widehat{\mathcal{H}}_4^{\rm S}$ ($O(N^0)$), and absorbed by $\widehat{\mathcal{H}}_4^{3\to 1}$ ($O(1/\sqrt{N})$).
   All iterated 2-particle $\widehat{\mathcal{H}}_4^{\rm A}$ insertions, all normal-ordered $\widehat{\mathcal{H}}_6$ matrix elements, all multi-singlet states, and the $1 \to 3 \to 1$ fermion self-energy are strictly $O(1/N^2)$. Depending on the sign of the lightcone momentum transfer $q^+ \equiv p_1^+ - p_3^+ = (y-x)P^+$, only **Process I** ($q^+ > 0$, particle emission / antiparticle absorption) or **Process II** ($q^+ < 0$, antiparticle emission / particle absorption) is kinematically open. All UV ($\Lambda$) and IR ($\Lambda\ln\delta$) divergences cancel identically against the normal-ordering counterterms $\mathcal{C}_4^{\rm A}, \mathcal{C}_4^{1\to 3}, \mathcal{C}_4^{3\to 1}, \mathcal{C}_4^{\rm S}$. Because the intermediate singlet pair carries spacelike invariant mass squared $s_{\rm pair} = -(p_1 - p_3)^2 = t < 0$, its energy denominator has purely imaginary poles $\ell = \pm \ell_t(w)$ with $\ell_t(w) = i\sqrt{m^2 - t w(1-w)}$, reducing the scattering problem to a manifestly finite 1D Cauchy singular integral equation for the dressed $1 \to 3$ emission amplitude $\mathcal{E}^b(w)$ ($b = \pm$) and a finite projection integral for $\mathcal{T}_{\rm A}$.

2. **Theorem 2 (Exact Closed-Form All-Orders Solution via Rational Uniformization and Cauchy's Residue Theorem on $\mathbb{CP}^1$).**
   Introducing the rational uniformizing coordinate $u = e^{2i\psi} \in \mathbb{CP}^1$ of the two-sheeted energy curve $\ell^2 = t w(1-w) - m^2$ with $a \equiv e^{i\alpha_0}$, $\alpha_0 \equiv \arctan\!\big(\frac{\sqrt{-t}}{2m}\big) \in (0, \tfrac{\pi}{2})$, the two-sheeted domain $\sum_{c=\pm}\int_0^1 \frac{dw}{\kappa(w)}$ maps onto two antipodal unit-circle arcs $\Gamma = \Gamma_+ \cup \Gamma_-$, and the conjugated vertex $F(u) \equiv \mathcal{E}(u)/u^-(u)$ satisfies the pure Cauchy singular integral equation
   $$F(u) = F_0(u) - \frac{\lambda}{2}\dashint_{\Gamma_+ \cup \Gamma_-}\left(\frac{1}{u - u'} + \frac{a^2}{a^2 - 1}\frac{1}{u'}\right) F(u')\,du'.$$
   Using the analytic Carleman function $G(u) = \left(\frac{u^2 - a^4}{a^2(u^2 - 1)}\right)^{\widetilde\lambda/2}$ on $\mathbb{CP}^1 \setminus \Gamma$ with the lightcone-to-dim-red coupling map of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144),
   $$\lambda = \frac{2}{\pi}\tan\!\left(\frac{\pi\widetilde\lambda}{2}\right) \iff \widetilde\lambda = \frac{2}{\pi}\arctan\!\left(\frac{\pi\lambda}{2}\right) \in (-1, 1),$$
   Cauchy's Residue Theorem on a keyhole contour around $\Gamma$ uniquely determines and proves **analytically to all orders in $\lambda$**:
   - the dressed $1 \to 3$ vertex $\mathcal{E}^b(w)$ (prefactor $2\sin\frac{\pi\widetilde\lambda}{2} = \pi\lambda\cos\frac{\pi\widetilde\lambda}{2}$),
   - the exact connected adjoint amplitude of the bare lightcone Hamiltonian $\widehat{H}_{\rm naive}$ (prefactor $\frac{4\pi\lambda}{N} = \frac{4\pi}{k_{\rm LC}}$), and
   - exact $2+1$D Lorentz invariance across Process I ($q^+ > 0$), Process II ($q^+ < 0$), arbitrary longitudinal boosts $P^+ \to e^\eta P^+$, and the $q^+ \to 0^\pm$ limit.

3. **Theorem 3 (Exact Asymptotic Anyonic Phases and Spinor Basis Dictionary).**
   In the covariant rotational basis $|\vec p_1, \vec p_2\rangle^{\rm in} = U(R(\alpha) L_1(v))|\vec 0\rangle$ of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144), the adjoint two-particle lightfront basis states satisfy
   $$|A; x, p\rangle^{\rm in} = |\mathcal{N}(\alpha)|\, e^{i\varphi_{\rm A}(\alpha)}\, |A; \vec p_1, \vec p_2\rangle^{\rm in}, \qquad \varphi_{\rm A}(\alpha) = (1 + \widetilde\lambda)\varphi^{(0)}(\alpha) = 2 h(\lambda)\varphi^{(0)}(\alpha),$$
   where $h(\lambda) = \frac{1+\widetilde\lambda}{2}$ is the single-anyon spin and $\varphi^{(0)}(\alpha) = \arctan_2(\sqrt{s}\sin\alpha,\, 2m\cos\alpha)$ is continuous on $(-\pi, \pi)$ with $\varphi^{(0)}(0) = 0$. Crucially, **$\varphi_{\rm A}(\alpha)$ has no $\pi\widetilde\lambda\Theta(-\alpha)$ discontinuity at $\alpha = 0$**, in contrast to the singlet phase $\varphi_{\rm S}(\alpha) = (1+\widetilde\lambda)\varphi^{(0)}(\alpha) + \pi\widetilde\lambda\Theta(-\alpha)$. This difference is fixed by the $U(N)$ Casimir spin of a two-particle state in representation $R$:
   $$h_{\rm pair}(R) = 2 h(\lambda) - \frac{C_2(F) + C_2(\bar F) - C_2(R)}{k_{\rm dr}} = \begin{cases} 1 \in \mathbb{Z}, & R = \text{singlet}, \\ 1 + \widetilde\lambda \notin \mathbb{Z}, & R = \text{adjoint}. \end{cases}$$
   Comparing the GSY rotational basis, Weinberg's pure-boost basis, and the $q^\pm = 0$ lightcone spinor basis of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) fixes the exact all-orders relative spinor phase between the GSY covariant adjoint amplitude and the [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) amplitude:
   $$T_{\rm A}^{\rm GSY}(s, \theta) = -\,e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\, T_{\rm A}^{\rm JMM}(s, \theta), \qquad e^{2i\varphi^{(0)}(\theta/2)} = \frac{2m\sqrt{-u} + i\operatorname{sgn}(\sin\theta)\sqrt{s(-t)}}{2m\sqrt{-u} - i\operatorname{sgn}(\sin\theta)\sqrt{s(-t)}}.$$

4. **Theorem 4 (Exact Level Convention, Finite $O(1/N)$ Renormalization, Modified Crossing, and Bose–Fermi Duality).**
   - From the **unmodified naive lightcone Hamiltonian** $\widehat{H}_{\rm naive}$ of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144) (with a single bare level $k_{\rm LC} = N/\lambda$ across all quartic channels), the exact connected adjoint amplitude is
     $$T_{\rm A}^{\rm naive\, LC}(s, \theta) = -\,e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\,\frac{4\pi}{k_{\rm LC}}\left[-\frac{i}{2}\frac{s-4m^2}{\sqrt{s}}\sin\theta + \sqrt{-t}\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\right)\right].$$
     Stripping the spinor phase $-e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}$, its exact crossing relation to the connected singlet amplitude $\widetilde T_{\rm S}^{\rm GSY}(s, t, u)$ is
     $$\widetilde T_{\rm S}^{\rm GSY}(s, t, u) = \frac{k_{\rm LC}\sin(\pi\widetilde\lambda)}{\pi}\, T_{\rm A}^{\rm naive\, LC, stripped}(t, s, u) = N\cos^2\!\left(\frac{\pi\widetilde\lambda}{2}\right)\, T_{\rm A}^{\rm naive\, LC, stripped}(t, s, u),$$
     directly reflecting the hierarchy of $\cos(\frac{\pi\widetilde\lambda}{2})$ factors at internal legs of the Cauchy singular integral equation (0 for adjoint, 1 for $1\to 3$, 2 for singlet).
   - **Fixing the level convention at fixed integer $N$:** At fixed physical rank $N$ and physical anyonic coupling $\widetilde\lambda = N/k_{\rm dr}$ (dimensional-reduction level $k_{\rm dr} = \kappa + N\operatorname{sgn}(\kappa)$), the unmodified bare amplitude differs from the physical diagrammatic amplitude of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) by the $s,t$-independent level ratio $\frac{k_{\rm dr}}{k_{\rm LC}} = \frac{\lambda}{\widetilde\lambda} = \frac{2\tan(\pi\widetilde\lambda/2)}{\pi\widetilde\lambda} = 1 + \frac{\pi^2}{12}\widetilde\lambda^2 + O(\widetilde\lambda^4)$, which diverges as $\widetilde\lambda \to \pm 1$ and violates both Witten's modified crossing relation and Bose–Fermi duality to the critical $O(N_B)$ boson as $\widetilde\lambda \to -1^+$. Restoring the physical dim-red level convention $k_{\rm dr}$ in the cutoff lightcone Hamiltonian uniquely requires the Hermitian, UV-consistent, Lorentz-preserving finite $O(1/N)$ coupling renormalization
     $$\widehat{\mathcal{H}}_4^{\rm A} \mapsto Z_{\rm A}(\lambda)\,\widehat{\mathcal{H}}_4^{\rm A}, \qquad \widehat{\mathcal{H}}_4^{1\to 3,\, 3\to 1} \mapsto \sqrt{Z_{\rm A}(\lambda)}\,\widehat{\mathcal{H}}_4^{1\to 3,\, 3\to 1}, \qquad Z_{\rm A}(\lambda) \equiv \frac{k_{\rm LC}}{k_{\rm dr}} = \frac{\widetilde\lambda}{\lambda} = \frac{\arctan(\pi\lambda/2)}{\pi\lambda/2} \in (0, 1],$$
     while leaving $\widehat{\mathcal{H}}_4^{\rm S}$ at $\lambda = \frac{2}{\pi}\tan(\frac{\pi\widetilde\lambda}{2})$ unchanged. With this level convention, the lightcone Hamiltonian yields the exact physical adjoint amplitude
     $$T_{\rm A}^{\rm phys,\, GSY}(s, \theta) = -\,e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\,\frac{4\pi}{k_{\rm dr}}\left[-\frac{i}{2}\frac{s-4m^2}{\sqrt{s}}\sin\theta + \sqrt{-t}\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\right)\right],$$
     matching [arXiv:1404.6373](https://arxiv.org/abs/1404.6373), satisfying $O(1/N)$ unitarity $T_{\rm A}(s, \theta)^* = T_{\rm A}(s, -\theta)$ and $\operatorname{Im} T_{\rm A}(s, 0) = 0$, reproducing the exact Bose–Fermi duality map including the finite critical $O(N_B)$ boson limit $\widetilde\lambda \to -1^+$, and obeying Witten's modified crossing relation
     $$\widetilde T_{\rm S}^{\rm GSY}(s, t, u) = \frac{k_{\rm dr}\sin(\pi\widetilde\lambda)}{\pi}\, T_{\rm A}^{\rm JMM}(t, s, u) = N\frac{\sin(\pi\widetilde\lambda)}{\pi\widetilde\lambda}\, T_{\rm A}^{\rm JMM}(t, s, u).$$

---

## 1. Cutoff-Regularized Lightcone Hamiltonian and Exact Normal Ordering

We follow the exact conventions of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144). Spacetime signature is mostly-plus with lightcone coordinates $x^\pm = \frac{1}{\sqrt{2}}(\pm x^0 + x^1)$ and transverse coordinate $x^\perp = x^2$, so $p^2 = 2p^+ p^- + (p^\perp)^2 = -m^2$ and lightcone energy is $E(\bar p) = -p^- = \frac{(p^\perp)^2 + m^2}{2p^+}$ where $\bar p \equiv (p^+, p^\perp)$. The classical action is
$$S = \int d^3 x \left[-\frac{k}{4\pi}\operatorname{Tr}\!\left(A\wedge dA + \frac{2i}{3}A\wedge A\wedge A\right) - i\bar\psi\gamma^\mu D_\mu\psi - i m_0\bar\psi\psi\right],$$
with $U(N)$ generators normalized to $(t^a)_k{}^\ell (t^a)_j{}^i = \frac{1}{2}\delta_k^i \delta_j^\ell$, $\gamma^+ = \begin{pmatrix}0&\sqrt{2}\\0&0\end{pmatrix}$, $\gamma^- = \begin{pmatrix}0&0\\\sqrt{2}&0\end{pmatrix}$, $\gamma^\perp = \begin{pmatrix}1&0\\0&-1\end{pmatrix}$, $\gamma^0 = \begin{pmatrix}0&1\\-1&0\end{pmatrix}$, and $\psi = 2^{-1/4}(\psi_+, \psi_-)$.

In lightcone gauge $A_- = 0$, the non-dynamical components $A_\perp, A_+, \psi_+$ are eliminated classically, yielding $H = H_2 + H_4 + H_6$ in Fourier space ($\psi_{-,i}(x) = \int \frac{d^2\bar p}{(2\pi)^2} e^{i(p^+ x^- + p^\perp x^\perp)}\widetilde\psi_{-,i}(\bar p)$):
$$H_2 = \int \frac{d^2\bar p}{(2\pi)^2}\, h_2(\bar p; m_0)\,[\psi_-^\dagger(\bar p)\psi_-(\bar p)],$$
$$H_4 = \int \prod_{r=1}^4 \frac{d^2\bar p_r}{(2\pi)^2}\,(2\pi)^2\delta^2(\bar p_{12} + \bar p_{34})\, h_4(\bar p_1, \bar p_4; m_0)\,[\psi_-^\dagger(\bar p_1)\psi_-(\bar p_2)][\psi_-^\dagger(\bar p_3)\psi_-(\bar p_4)],$$
$$H_6 = \int \prod_{r=1}^6 \frac{d^2\bar p_r}{(2\pi)^2}\,(2\pi)^2\delta^2(\bar p_{12} + \bar p_{34} + \bar p_{56})\, h_6(\bar p_2, \bar p_3, \bar p_4, \bar p_5, \bar p_6)\,[\psi_-^\dagger(\bar p_1)\psi_-(\bar p_2)][\psi_-^\dagger(\bar p_3)\psi_-(\bar p_4)][\psi_-^\dagger(\bar p_5)\psi_-(\bar p_6)],$$
where $\bar p_{ab} \equiv \bar p_a - \bar p_b$, brackets denote color contractions $[\psi^\dagger\psi] = \psi_{-,\bar i}^\dagger \psi_{-,i}$, and
$$h_2(\bar p; m_0) = \frac{(p^\perp)^2 + m_0^2}{2p^+}, \qquad h_4(\bar p_1, \bar p_4; m_0) = \frac{\pi}{k}\frac{1}{(p_{14}^+)_\varepsilon}\left(\frac{i p_1^\perp + m_0}{p_1^+} + \frac{i p_4^\perp - m_0}{p_4^+}\right),$$
$$h_6(\bar p_2, \bar p_3, \bar p_4, \bar p_5, \bar p_6) = -\frac{2\pi^2}{k^2}\frac{1}{(p_{23}^+)_\varepsilon (p_{45}^+)_\varepsilon (p_{45}^+ + p_6^+)_\varepsilon}, \qquad \frac{1}{(p^+)_\varepsilon} \equiv \frac{p^+}{(p^+)^2 + \varepsilon^2}.$$
Canonical equal-$x^+$ quantization expands $\widetilde\psi_{-,i}(\bar p) = \Theta(p^+) a_i(\bar p) + \Theta(-p^+) b_i^\dagger(-\bar p)$ and $\widetilde\psi_{-,\bar i}^\dagger(\bar p) = \Theta(p^+) a_{\bar i}^\dagger(\bar p) + \Theta(-p^+) b_{\bar i}(-\bar p)$ with $\{a_{\bar i}^\dagger(\bar p), a_j(\bar q)\} = \{b_j^\dagger(\bar p), b_{\bar i}(\bar q)\} = \delta_{\bar i j}(2\pi)^2\delta^2(\bar p - \bar q)$, subject to the regulators $\delta < p^+ < \widetilde\delta^{-1}$ and $|p^\perp| < \Lambda$.

### Exact Planar Normal Ordering of $H_{\rm naive}$ Across All Quartic Channels

Promoting $H_{\rm naive} = H_2 + H_4 + H_6$ to operators with naive ordering and bringing all terms to normal order via $[\psi_{-,\bar a}^\dagger(\bar q_1)\psi_{-,a}(\bar q_2)] = :\!\psi_{-,\bar a}^\dagger(\bar q_1)\psi_{-,a}(\bar q_2)\!: +\, N\Theta(-q_1^+)(2\pi)^2\delta^2(\bar q_1 - \bar q_2)$ produces:

1. **Quadratic renormalized mass:** Single contractions of $H_4$ and double same-bracket contractions of $H_6$ combine into $\widehat{\mathcal{H}}_2 = \int \frac{d^2\bar p}{(2\pi)^2}\Theta(p^+)\frac{(p^\perp)^2 + m^2}{2p^+}[a_{\bar\ell}^\dagger(\bar p)a_\ell(\bar p) + b_\ell^\dagger(\bar p)b_{\bar\ell}(\bar p)]$ with
   $$m = m_0 + 2\pi\lambda \int_{\delta < p^+ < \widetilde\delta^{-1},\, |p^\perp|<\Lambda}\frac{d^2\bar p}{(2\pi)^2}\,\frac{1}{p^+}, \qquad \lambda \equiv \frac{N}{k}.$$
2. **Quartic counterterm $\mathcal{C}_4$ across all channels:** Planar $O(\lambda^2/N)$ contractions of $H_6$ come exclusively from contracting a single color bracket $[\psi^\dagger\psi]$ (contributing a factor $N$, whereas cross-bracket contractions carry no factor of $N$ and are $O(\lambda^2/N^2)$). Summing the three same-bracket contractions of $H_6$ (with loop momentum $-\bar p$, $p^+ > 0$) together with replacing $m_0 = m - 2\pi\lambda\int \frac{d^2\bar p}{(2\pi)^2}\frac{1}{p^+}$ inside $h_4(\bar q_1, \bar q_4; m_0)$ yields the exact algebraic identity (verified symbolically in Gate 1 of `verify_all.py`):
   $$\sum_{B=1}^3 \Big[h_6\big|_{\text{bracket }B\text{ contracted}}\Big] - \frac{1}{p^+}\left(\frac{1}{q_1^+ q_3^+} + \frac{1}{q_2^+ q_4^+}\right) = \frac{q_1^+ + q_2^+}{p^+}\left[\frac{1}{(p^+ - q_4^+)(q_2^+ - p^+)(q_1^+ + q_2^+ - p^+)} - \frac{1}{(q_1^+ + p^+)(q_3^+ + p^+)(q_1^+ + q_2^+ + p^+)}\right],$$
   multiplying $-2\pi^2\lambda^2/N$, which is precisely $\frac{1}{N}\mathcal{C}_4(\bar q_1, \bar q_2, \bar q_3, \bar q_4; \delta, \Lambda)$ of Eq. (2.19) in [arXiv:2205.09144](https://arxiv.org/abs/2205.09144). Because this normal ordering occurs purely at the level of the two uncontracted brackets $[\psi^\dagger\psi][\psi^\dagger\psi]$, **every** quartic channel in $\widehat{\mathcal{H}}_4 = \widehat{\mathcal{H}}_4^{\rm S} + \widehat{\mathcal{H}}_4^{\rm A} + \widehat{\mathcal{H}}_4^{\rm P\text{-}P} + \widehat{\mathcal{H}}_4^{\rm A\text{-}A} + \widehat{\mathcal{H}}_4^{3\to 1} + \widehat{\mathcal{H}}_4^{1\to 3}$ inherits the exact same function $\frac{1}{N}\mathcal{H}_4^{\rm reg} = \frac{1}{N}(\mathcal{H}_4^{\rm cl} + \mathcal{C}_4)$ with permuted/negated momenta (note that Appendix A of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144) leaves the $\frac{1}{N}$ prefactor implicit in the non-singlet channels while displaying it in $\widehat{\mathcal{H}}_4^{\rm S}$). Specifically, keeping track of the explicit $\frac{1}{N}$ factor:
   $$\widehat{\mathcal{H}}_4^{\rm S} = \int \prod_{r=1}^4 \frac{d^2\bar q_r}{(2\pi)^2}\Theta(q_r^+)(2\pi)^2\delta^2(\bar q_{14}+\bar q_{23})\,\frac{1}{N}\mathcal{H}_4^{\rm reg}(\bar q_1, \bar q_2, \bar q_3, \bar q_4)\, a_{\bar k}^\dagger(\bar q_3) b_k^\dagger(\bar q_4) b_{\bar\ell}(\bar q_2) a_\ell(\bar q_1),$$
   $$\widehat{\mathcal{H}}_4^{\rm A} = \int \prod_{r=1}^4 \frac{d^2\bar q_r}{(2\pi)^2}\Theta(q_r^+)(2\pi)^2\delta^2(\bar q_{14}+\bar q_{23})\,\frac{1}{N}\mathcal{H}_4^{\rm reg}(\bar q_1, -\bar q_3, -\bar q_2, \bar q_4)\, b_k^\dagger(\bar q_4) a_{\bar\ell}^\dagger(\bar q_3) b_{\bar k}(\bar q_2) a_\ell(\bar q_1),$$
   $$\widehat{\mathcal{H}}_4^{1\to 3} = \int \prod_{r=1}^4 \frac{d^2\bar q_r}{(2\pi)^2}\Theta(q_r^+)(2\pi)^2\delta^2(\bar q_4 - \bar q_3 - \bar q_2 - \bar q_1)\,\frac{1}{N}\Big[\mathcal{H}_4^{\rm reg}(-\bar q_2, -\bar q_1, \bar q_3, -\bar q_4)\,a_{\bar\ell}^\dagger(\bar q_1)b_\ell^\dagger(\bar q_2)a_{\bar k}^\dagger(\bar q_3)a_k(\bar q_4)$$
   $$\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad + \mathcal{H}_4^{\rm reg}(-\bar q_1, -\bar q_2, -\bar q_4, \bar q_3)\,b_\ell^\dagger(\bar q_1)a_{\bar\ell}^\dagger(\bar q_2)b_k^\dagger(\bar q_3)b_{\bar k}(\bar q_4)\Big],$$
   $$\widehat{\mathcal{H}}_4^{3\to 1} = \int \prod_{r=1}^4 \frac{d^2\bar q_r}{(2\pi)^2}\Theta(q_r^+)(2\pi)^2\delta^2(\bar q_1 + \bar q_2 + \bar q_3 - \bar q_4)\,\frac{1}{N}\Big[\mathcal{H}_4^{\rm reg}(\bar q_1, \bar q_2, \bar q_4, -\bar q_3)\,a_{\bar\ell}^\dagger(\bar q_4)a_\ell(\bar q_3)b_{\bar k}(\bar q_2)a_k(\bar q_1)$$
   $$\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad + \mathcal{H}_4^{\rm reg}(\bar q_2, \bar q_1, -\bar q_3, \bar q_4)\,b_\ell^\dagger(\bar q_4)b_{\bar\ell}(\bar q_3)a_k(\bar q_2)b_{\bar k}(\bar q_1)\Big],$$
   where $\mathcal{H}_4^{\rm cl}(\bar q_1, \bar q_2, \bar q_3, \bar q_4) = N\,[h_4(\bar q_3, \bar q_1; m) + h_4(-\bar q_2, -\bar q_4; m)]$.

---

## 2. Large-$N$ Fock-Space Power Counting in the Adjoint Sector

In Eq. (1.2) of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144), the $2 \to 2$ particle–antiparticle $S$-matrix is decomposed as
$$S_{i\bar j}^{k\bar\ell}(\vec p_3, \vec p_4 | \vec p_1, \vec p_2) = \delta_i^k \delta_{\bar j}^{\bar\ell}\, I(p_3, p_4 | p_1, p_2) - i(2\pi)^3\delta^3(p_1 + p_2 - p_3 - p_4)\left[\left(\delta_i^k \delta_{\bar j}^{\bar\ell} - \frac{1}{N}\delta_{i\bar j}\delta^{k\bar\ell}\right) T_{\rm A}(s, \theta) + \frac{1}{N}\delta_{i\bar j}\delta^{k\bar\ell}\, T_{\rm S}(s, \theta)\right].$$
Selecting a fixed pair of distinct color indices $i \neq j$ (no sum over $i, j$), the singlet projector $\frac{1}{N}\delta_{i\bar j}\delta^{k\bar\ell}$ vanishes identically while the adjoint projector equals $1$. Thus the free normalized adjoint basis states are simply
$$|A; \bar p_1, \bar p_2\rangle^0 \equiv a_{\bar i}^\dagger(\bar p_1) b_j^\dagger(\bar p_2)|0\rangle, \qquad {}^0\langle A; \bar p_3, \bar p_4 | A; \bar p_1, \bar p_2\rangle^0 = (2\pi)^4\delta^2(\bar p_1 - \bar p_3)\delta^2(\bar p_2 - \bar p_4) \quad (i \neq j).$$
We work in the total momentum sector $\bar P = \bar p_1 + \bar p_2 = \bar p_3 + \bar p_4 = (P^+, 0)$, with
$$\bar p_1 = \big((1-x)P^+, -p\big), \quad \bar p_2 = (x P^+, p), \quad \bar p_3 = \big((1-y)P^+, -q\big), \quad \bar p_4 = (y P^+, q),$$
and $t$-channel momentum transfer
$$\bar q \equiv \bar p_1 - \bar p_3 = \bar p_4 - \bar p_2 = (q^+, q^\perp) = \big((y - x)P^+,\, q - p\big).$$

Consider the exact Lippmann–Schwinger $T$-matrix $\widehat{T} = \widehat{V} + \widehat{V}(E_{\rm in} - \widehat{\mathcal{H}}_2 - \widehat{V} + i\epsilon)^{-1}\widehat{V}$ with $\widehat{V} = \widehat{\mathcal{H}}_4 + \widehat{\mathcal{H}}_6$, evaluated between $|A_{\rm in}\rangle^0 = |A; \bar p_1, \bar p_2\rangle^0$ and ${}^0\langle A_{\rm out}| = {}^0\langle A; \bar p_3, \bar p_4|$ at fixed $\lambda = N/k$ as $N \to \infty$:

1. **Direct $2 \to 2$ term:** $\widehat{\mathcal{H}}_4^{\rm S}$ annihilates $|A_{\rm in}\rangle^0$ because $i \neq j$. Direct action of $\widehat{\mathcal{H}}_4^{\rm A}$ gives (carefully tracking the fermionic Grassmann sign $\langle 0 | b_{\bar j} a_i\, b_j^\dagger a_{\bar i}^\dagger |0\rangle = -1$, verified in Gate 1):
   $${}^0\langle A; \bar p_3, \bar p_4 | \widehat{\mathcal{H}}_4^{\rm A} | A; \bar p_1, \bar p_2\rangle^0 = (2\pi)^2\delta^2(\bar p_1 + \bar p_2 - \bar p_3 - \bar p_4)\left(-\frac{1}{N}\mathcal{H}_4^{\rm reg}(\bar p_1, -\bar p_3, -\bar p_2, \bar p_4)\right) = O\!\left(\frac{1}{N}\right).$$
2. **2-particle intermediate states:** Iterating $\widehat{\mathcal{H}}_4^{\rm A}$ inside the 2-particle adjoint sector creates no color loop, so $\widehat{\mathcal{H}}_4^{\rm A} G_0 \widehat{\mathcal{H}}_4^{\rm A} = O(1/N^2)$ is subleading.
3. **4-particle intermediate states with one color-singlet pair:** Because $p^+ > 0$ for every particle and antiparticle, the operator $\widehat{\mathcal{H}}_4^{1\to 3}$ acting on $|A; \bar p_1, \bar p_2\rangle^0$ produces normalized 4-particle states containing the two adjoint spectators plus a color-singlet $q\bar q$ pair:
   - **Process I ($q^+ = p_1^+ - p_3^+ > 0$, i.e. $y > x$):** Particle $i$ splits ($P_i(\bar p_1) \to P_i(\bar p_3) + S(\bar k_1, \bar k_2)$ with $\bar k_1 + \bar k_2 = \bar q$), producing
     $$|4_{\rm I}; \bar p_3, \bar p_2; \bar k_1, \bar k_2\rangle^0 \equiv a_{\bar i}^\dagger(\bar p_3) b_j^\dagger(\bar p_2)\left(\frac{1}{\sqrt{N}}\sum_{\ell=1}^N a_{\bar\ell}^\dagger(\bar k_1) b_\ell^\dagger(\bar k_2)\right)|0\rangle.$$
     The emission amplitude ${}^0\langle 4_{\rm I} | \widehat{\mathcal{H}}_4^{1\to 3} | A_{\rm in}\rangle^0$ carries $\frac{1}{N} \cdot \sqrt{N} = O(1/\sqrt{N})$. Inside $|4_{\rm I}\rangle^0$, the color-singlet pair interacts with itself via $\widehat{\mathcal{H}}_4^{\rm S}$ at order $\frac{1}{N} \cdot N = O(N^0)$ to **all orders in $\lambda$**, while spectator interactions are $O(1/N)$. Finally, antiparticle $j$ absorbs the singlet pair via $\widehat{\mathcal{H}}_4^{3\to 1}$ ($O(1/\sqrt{N})$) to form $|A; \bar p_3, \bar p_4\rangle^0$. The total contribution is $O(1/\sqrt{N}) \times O(N^0) \times O(1/\sqrt{N}) = O(1/N)$ to all orders in $\lambda$.
   - **Process II ($q^+ = p_1^+ - p_3^+ < 0$, i.e. $y < x$):** Antiparticle $j$ splits ($A^j(\bar p_2) \to A^j(\bar p_4) + S(\bar k_1, \bar k_2)$ with $\bar k_1 + \bar k_2 = -\bar q = \bar p_2 - \bar p_4$, $Q^+ \equiv -q^+ > 0$), producing $|4_{\rm II}; \bar p_1, \bar p_4; \bar k_1, \bar k_2\rangle^0 = a_{\bar i}^\dagger(\bar p_1) b_j^\dagger(\bar p_4)\left(\frac{1}{\sqrt{N}}a_{\bar\ell}^\dagger(\bar k_1) b_\ell^\dagger(\bar k_2)\right)|0\rangle$, which propagates under $\widehat{\mathcal{H}}_2 + \widehat{\mathcal{H}}_4^{\rm S}$ and is absorbed by particle $i$ via $\widehat{\mathcal{H}}_4^{3\to 1}$.
4. **Suppression of all other Fock sectors and normal-ordered $\widehat{\mathcal{H}}_6$:**
   - Normal-ordered $\widehat{\mathcal{H}}_6 \sim \frac{\lambda^2}{N^2}:[\psi^\dagger\psi]^3:$ annihilates 2-particle states in $2\to 2$. For $2\to 4$ ($|A\rangle \to |4_{\rm I,II}\rangle$), distinct indices $i \neq j$ force two brackets to carry fixed colors $i, j$ and only one bracket to create a singlet ($\sqrt{N}$), giving $O(N^{-3/2})$ (total $O(1/N^2)$ with $\widehat{\mathcal{H}}_4^{3\to 1}$). For $4 \to 4$ on $|4_{\rm I,II}\rangle$, one bracket hits a spectator ($1$) and two brackets act on the singlet ($N$), giving $O(1/N)$ inside a $2\to 4\to 4\to 2$ process (total $O(1/N^2)$). For $1 \to 5$ creating two singlets ($O(\lambda^2/N)$), absorbing both singlets costs at least $O(1/N)$ (total $O(1/N^2)$).
   - Creating a second singlet pair via $\widehat{\mathcal{H}}_4^{1\to 3}$ costs an extra $O(1/\sqrt{N})$ to emit and $O(1/\sqrt{N})$ to absorb ($O(1/N^2)$ total).
   - The 1-particle $1 \to 3 \to 1$ self-energy is $O(1/\sqrt{N}) \times O(1) \times O(1/\sqrt{N}) = O(1/N)$, shifting external wave-function normalizations only at $O(1/N)$ and thus modifying $T_{\rm A}$ only at $O(1/N^2)$.
   - Vacuum bubbles ($0 \to 4$) vanish identically because $p^+ > 0$ for all modes.

Consequently, at leading nonzero order $O(1/N)$ and **all orders in $\lambda$**, the exact reduced connected adjoint $T$-matrix is
$$\mathcal{T}_{\rm A}(\bar p_3, \bar p_4 | \bar p_1, \bar p_2) = -\frac{1}{N}\mathcal{H}_4^{\rm reg}(\bar p_1, -\bar p_3, -\bar p_2, \bar p_4) + \langle A_{\rm out} | \widehat{\mathcal{H}}_4^{3\to 1} \frac{1}{E_{\rm in} - \widehat{\mathcal{H}}_2 - \widehat{\mathcal{H}}_4^{\rm S} + i\epsilon} \widehat{\mathcal{H}}_4^{1\to 3} | A_{\rm in}\rangle_{\rm red}.$$

---

## 3. All-Orders Removal of Regulators and Reduction to the Finite 1D Integral Equation

Consider **Process I** ($q^+ = p_1^+ - p_3^+ > 0$; Process II for $q^+ < 0$ is treated identically below). Parameterize the singlet pair momenta $\bar k_1 + \bar k_2 = \bar q = (q^+, q^\perp)$ by
$$\bar k_1 = \big((1-w)q^+,\, (1-w)q^\perp - \ell\big), \qquad \bar k_2 = \big(w q^+,\, w q^\perp + \ell\big), \qquad w \in (0, 1), \quad \ell \in (-\Lambda, \Lambda).$$
The spectator energy $E(\bar p_2)$ cancels identically in the 4-particle energy denominator:
$$E_{\rm in} - E_{4_{\rm I}} = \big(E(\bar p_1) - E(\bar p_3)\big) - \big(E(\bar k_1) + E(\bar k_2)\big).$$
Since $E(\bar p_1) - E(\bar p_3) = -q^- = \frac{t + (q^\perp)^2}{2q^+}$ (using $-q^2 = 2q^+(-q^-) - (q^\perp)^2 = t < 0$) and
$$E(\bar k_1) + E(\bar k_2) = \frac{((1-w)q^\perp - \ell)^2 + m^2}{2(1-w)q^+} + \frac{(w q^\perp + \ell)^2 + m^2}{2 w q^+} = \frac{(q^\perp)^2}{2q^+} + \frac{\ell^2 + m^2}{2 q^+ w(1-w)},$$
the transverse momentum $q^\perp$ drops out identically, yielding
$$E_{\rm in} - E_{4_{\rm I}} = \frac{1}{2q^+}\left[t - \frac{\ell^2 + m^2}{w(1-w)}\right] = -\frac{\ell^2 + \kappa(w)^2}{2 q^+ w(1-w)}, \qquad \kappa(w) \equiv \sqrt{m^2 - t w(1-w)} > 0.$$
Because $t < 0$, $\kappa(w)$ is **strictly real and positive** on the entire interval $w \in [0, 1]$: there are no on-shell poles in $\ell$ and no $i\epsilon$ ambiguity. Moreover, by lightfront Galilean invariance, $q^\perp$ also drops out identically from the singlet kernel $\mathcal{H}_4^{\rm S, cl}(\bar k_1', \bar k_2' \to \bar k_1, \bar k_2)$:
$$\mathcal{H}_4^{\rm S, cl}(w, \ell | w', \ell') = -\frac{\pi\lambda}{(q^+)^2}\left\{m\left[\frac{1}{w w'} + \frac{1}{(1-w)(1-w')}\right] + i\frac{\ell' w(1-w) + \ell w'(1-w')}{w(1-w)w'(1-w')(w' - w)_\varepsilon}\right\}.$$

From the exact Grassmann Wick contractions (verified in Gate 1 of `verify_all.py`), the bare emission and absorption matrix elements (stripped of $1/\sqrt{N}$) are
$$\mathcal{E}^{\rm reg}(w, \ell) = +\mathcal{H}_4^{\rm reg}(-\bar k_2, -\bar k_1, \bar p_3, -\bar p_1) = \mathcal{E}^{\rm cl}(w, \ell) + \mathcal{C}_4^{\rm emit}(w),$$
$$\mathcal{A}^{\rm reg}(w, \ell) = -\mathcal{H}_4^{\rm reg}(\bar k_1, \bar k_2, -\bar p_2, \bar p_4) = \mathcal{A}^{\rm cl}(w, \ell) + \mathcal{C}_4^{\rm abs}(w),$$
where $\mathcal{E}^{\rm cl}(w, \ell) = \pi\lambda\big[h_4(\bar p_3, -\bar k_2; m) + h_4(\bar k_1, \bar p_1; m)\big]$ and $\mathcal{A}^{\rm cl}(w, \ell) = -\pi\lambda\big[h_4(-\bar p_2, \bar k_1; m) + h_4(-\bar k_2, -\bar p_4; m)\big]$. Defining the dressed $1 \to 3$ emission vertex $\mathcal{E}(w, \ell)$ by the regulated Lippmann–Schwinger equation
$$\mathcal{E}(w, \ell) = \mathcal{E}^{\rm reg}(w, \ell) + \frac{q^+}{(2\pi)^2}\int_{\delta/q^+}^{1-\delta/q^+} dw'\int_{-\Lambda}^\Lambda d\ell'\,\frac{\mathcal{H}_4^{\rm S, reg}(w, \ell | w', \ell')}{E_{\rm in} - E_{4_{\rm I}}(w', \ell')}\,\mathcal{E}(w', \ell'),$$
the exact $O(1/N)$ connected adjoint $T$-matrix is
$$N\,\mathcal{T}_{\rm A} = -\mathcal{H}_4^{\rm A, reg} + \frac{q^+}{(2\pi)^2}\int_{\delta/q^+}^{1-\delta/q^+} dw\int_{-\Lambda}^\Lambda d\ell\,\frac{\mathcal{A}^{\rm reg}(w, \ell)}{E_{\rm in} - E_{4_{\rm I}}(w, \ell)}\,\mathcal{E}(w, \ell).$$

### Exact UV ($\Lambda$) and IR ($\delta$) Cancellation to All Orders

At large $|\ell|$, $\mathcal{E}^{\rm cl}(w, \ell) = c_{\rm emit}(w)\,\ell + O(1)$ and $\mathcal{A}^{\rm cl}(w, \ell) = c_{\rm abs}(w)\,\ell + O(1)$ with
$$c_{\rm emit}(w) = \frac{i\pi\lambda}{q^+ w(1-w)(p_3^+ + w q^+)}, \qquad c_{\rm abs}(w) = -\frac{i\pi\lambda}{q^+ w(1-w)(p_2^+ + (1-w)q^+)}.$$
In the 1-loop 4-particle integral, setting $z = w q^+ \in (\delta, q^+ - \delta)$, the linearly $\Lambda$-divergent piece is $\frac{\Lambda\lambda^2}{N}\int_\delta^{q^+-\delta} dz\,\mathcal{D}_{4p}(z)$ with
$$\mathcal{D}_{4p}(z) = \frac{q^+}{z(z + p_3^+)(q^+ - z)(p_4^+ - z)} = -\frac{1}{p_3^+ p_4^+ z} + \frac{1}{p_1^+ p_2^+(z - q^+)} + \frac{q^+}{p_1^+ p_3^+ P^+(z + p_3^+)} - \frac{q^+}{p_2^+ p_4^+ P^+(z - p_4^+)}.$$
Comparing directly with the partial-fraction decomposition of $-\frac{1}{N}\mathcal{C}_4(\bar p_1, -\bar p_3, -\bar p_2, \bar p_4; \delta, \Lambda) = \frac{\Lambda\lambda^2}{N}\dashint_\delta^\infty dz\,\mathcal{D}_{\mathcal{C}_4^{\rm A}}(z)$:
$$\mathcal{D}_{\mathcal{C}_4^{\rm A}}(z) = \left(\frac{1}{p_3^+ p_4^+} + \frac{1}{p_1^+ p_2^+}\right)\frac{1}{z} - \frac{1}{p_3^+ p_4^+(z + q^+)} - \frac{1}{p_1^+ p_2^+(z - q^+)} + \frac{q^+}{p_1^+ p_3^+ P^+}\left(\frac{1}{z + p_1^+} - \frac{1}{z + p_3^+}\right) + \frac{q^+}{p_2^+ p_4^+ P^+}\left(\frac{1}{z - p_4^+} - \frac{1}{z - p_2^+}\right).$$
Integrating $\mathcal{D}_{4p}$ over $(\delta, q^+ - \delta)$ and $\mathcal{D}_{\mathcal{C}_4^{\rm A}}$ (PV) over $(\delta, \infty)$ gives exact term-by-term cancellation of **every** $\Lambda\ln\delta$, $\Lambda\ln q^+$, $\Lambda\ln(p_1^+/p_3^+)$, and $\Lambda\ln(p_2^+/p_4^+)$ term (verified symbolically and numerically to $O(\delta)$ in Gate 2 of `verify_all.py`):
$$\lim_{\Lambda\to\infty}\lim_{\delta\to 0^+}\left[\int_\delta^{q^+-\delta} dz\,\mathcal{D}_{4p}(z) + \dashint_\delta^\infty dz\,\mathcal{D}_{\mathcal{C}_4^{\rm A}}(z)\right] = 0.$$
Identical partial-fraction cancellations hold for $\mathcal{C}_4^{\rm emit}$ against $\mathcal{H}_4^{\rm S, cl} G_0 \mathcal{E}^{\rm cl}$ (verified in Gate 2), for $\mathcal{C}_4^{\rm abs}$ against $\mathcal{A}^{\rm cl} G_0 \mathcal{H}_4^{\rm S, cl}$, and for $\mathcal{C}_4^{\rm S}$ against $\mathcal{H}_4^{\rm S, cl} G_0 \mathcal{H}_4^{\rm S, cl}$ (Appendix D of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144)). Because $\mathcal{H}_4^{\rm S, cl}(w,\ell|w',\ell')$ is linear in $(\ell, \ell')$ with no $\ell\ell'$ cross-term, there are no overlapping UV divergences at any loop order: inductively, $\mathcal{E}(w, \ell)$ remains linear in $\ell$ to all orders in $\lambda$, and all $\mathcal{C}_4$ counterterms simply subtract the constant $\ell \to \infty$ asymptote of each $\ell$-integrand.

Evaluating the resulting manifestly convergent rational $\ell$-integrals via the identity
$$\int_{-\infty}^\infty d\ell\left[\frac{(A_1 + B_1\ell)(A_2 + B_2\ell)}{-(\ell^2 + \kappa^2)} + B_1 B_2\right] = -\frac{\pi}{2\kappa}\sum_{c=\pm}(A_1 + c i\kappa B_1)(A_2 + c i\kappa B_2)$$
with $\ell_t(w) \equiv i\kappa(w) = i\sqrt{m^2 - t w(1-w)}$ and denoting $\mathcal{E}^b(w) \equiv \mathcal{E}(w, b\ell_t(w))$, $\mathcal{E}^{(0),b}(w) \equiv \mathcal{E}^{\rm cl}(w, b\ell_t(w))$, $\mathcal{A}^{(0),c}(w) \equiv \mathcal{A}^{\rm cl}(w, c\ell_t(w))$, and $\mathcal{V}_{\rm S}^{bc}(w|w'; t) \equiv \mathcal{H}_4^{\rm S, cl}(w, b\ell_t(w) | w', c\ell_t(w'))$, we obtain the exact, cutoff-free 1D scattering system:
$$\boxed{\mathcal{E}^b(w) = \mathcal{E}^{(0), b}(w) + \frac{(q^+)^2}{4\pi i}\dashint_0^1 dw'\sum_{c=\pm}\frac{w'(1-w')}{\ell_t(w')}\,\mathcal{V}_{\rm S}^{bc}(w|w'; t)\,\mathcal{E}^c(w')}$$
$$\boxed{N\,\mathcal{T}_{\rm A}(y, q | x, p) = -\mathcal{H}_4^{\rm A, cl}(y, q | x, p) + \frac{(q^+)^2}{4\pi i}\int_0^1 dw\sum_{c=\pm}\frac{w(1-w)}{\ell_t(w)}\,\mathcal{A}^{(0), c}(w)\,\mathcal{E}^c(w).}$$

### Exact Crossing Identification of the External Vertices

Observe that for Process I ($q^+ > 0$), setting the external lightcone fractions and transverse momenta
$$x_e \equiv -\frac{p_3^+}{q^+} < 0, \quad p_e \equiv \frac{p_1^\perp p_3^+ - p_3^\perp p_1^+}{q^+}, \qquad y_e \equiv \frac{p_4^+}{q^+} > 1, \quad q_e \equiv \frac{p_2^\perp p_4^+ - p_4^\perp p_2^+}{q^+},$$
maps $(\bar k_1', \bar k_2') = (\bar p_1, -\bar p_3)$ and $(\bar k_1'', \bar k_2'') = (-\bar p_2, \bar p_4)$ onto on-shell external configurations at $s_{\rm pair} = t < 0$, satisfying $(p_e^2 + m^2)/(x_e(1-x_e)) = (q_e^2 + m^2)/(y_e(1-y_e)) = t$. Remarkably, defining $u_c^\pm(w) \equiv \frac{m(1-2w) \mp i c \ell_t(w)}{w(1-w)}$, the bare singlet potential satisfies the exact algebraic identity
$$\mathcal{V}_{\rm S}^{bc}(w|w'; t) = \frac{\pi\lambda}{(q^+)^2}\,\frac{u_c^+(w') - u_b^-(w)}{w' - w},$$
and **all three** adjoint inputs are identically the singlet potential evaluated at the external points $x_e < 0$ and $y_e > 1$ outside $(0, 1)$:
$$\mathcal{E}^{(0), b}(w) = +\mathcal{V}_{\rm S}^{b}(w | x_e; t), \qquad \mathcal{A}^{(0), c}(w) = -\mathcal{V}_{\rm S}^{c}(y_e | w; t), \qquad -\mathcal{H}_4^{\rm A, cl} = -\mathcal{V}_{\rm S}(y_e | x_e; t).$$
For **Process II** ($q^+ < 0$, $Q^+ \equiv -q^+ = p_2^+ - p_4^+ > 0$), the identical structure holds with
$$x_e = \frac{p_2^+}{Q^+} > 1, \quad p_e = \frac{p_4^\perp p_2^+ - p_2^\perp p_4^+}{Q^+}, \qquad y_e = -\frac{p_1^+}{Q^+} < 0, \quad q_e = \frac{p_3^\perp p_1^+ - p_1^\perp p_3^+}{Q^+},$$
where $\mathcal{E}_{\rm II}^{(0), b}(w) = -\mathcal{V}_{\rm S}^b(w | x_e; t)$, $\mathcal{A}_{\rm II}^{(0), c}(w) = +\mathcal{V}_{\rm S}^c(y_e | w; t)$, and $-\mathcal{H}_4^{\rm A, cl} = -\mathcal{V}_{\rm S}(y_e | x_e; t)$, so the sign of $\mathcal{A}^{(0)}\mathcal{E}^{(0)}$ is identical in both regimes.

---

## 4. Exact All-Orders Analytic Solution via Uniformization and Cauchy's Residue Theorem

We now solve the 1D singular integral equation and evaluate the projection integral **in closed form to all orders in $\lambda$** by elementary complex analysis on $\mathbb{CP}^1$.

### Step 4.1: Rational Uniformization of the Two-Sheeted Energy Curve

Set $\sqrt{-t} = 2m\tan\alpha_0$ with $\alpha_0 \equiv \arctan\!\big(\frac{\sqrt{-t}}{2m}\big) \in (0, \tfrac{\pi}{2})$, and define $a \equiv e^{i\alpha_0}$. Introduce the Euler–trigonometric uniformization of the conic $(c\kappa)^2 = m^2 - t w(1-w)$ via $c\kappa = m + r w$, $r = \sqrt{-t}\tan\psi$, and $u \equiv e^{2i\psi} \in \mathbb{CP}^1$:
$$w(u) = -\frac{(u - a^2)(u + 1)}{2u(a^2 - 1)}, \qquad 1 - w(u) = \frac{(u + a^2)(u - 1)}{2u(a^2 - 1)}, \qquad c\kappa(u) = i\sqrt{-t}\,\frac{u^2 + a^2}{2u(a^2 - 1)}.$$
One verifies algebraically (Gate 3 of `verify_all.py`) that:
1. The conic identity $(c\kappa(u))^2 = m^2 - t w(u)(1-w(u))$ holds identically.
2. The two sheets of $w \in (0, 1)$ map bijectively with **identical orientation** onto two antipodal arcs of the unit circle $|u| = 1$:
   - Sheet $c = +1$ ($w: 0 \to 1$, $\psi: \alpha_0 \to 0$): $\Gamma_+ = \{e^{i\phi} : \phi \in (0, 2\alpha_0)\}$ oriented counterclockwise ($1 \to a^2$), with $\frac{dw}{\kappa} = \frac{du}{i\sqrt{-t}\,u}$.
   - Sheet $c = -1$ ($w: 0 \to 1$, $\psi: -\frac{\pi}{2} \to \alpha_0 - \frac{\pi}{2}$): $\Gamma_- = \{e^{i\phi} : \phi \in (-\pi, 2\alpha_0 - \pi)\}$ oriented counterclockwise ($-1 \to -a^2$), also with $\frac{dw}{\kappa} = \frac{du}{i\sqrt{-t}\,u}$.
   Hence $\sum_{c=\pm}\int_0^1 \frac{dw}{\kappa(w)}(\cdots) = \int_{\Gamma_+ \cup \Gamma_-}\frac{du}{i\sqrt{-t}\,u}(\cdots)$.
3. The functions $u^\pm(u)$ and their ratio become rational functions on $\mathbb{CP}^1$:
   $$u^+(u) = -\frac{4 i a^2\sqrt{-t}\,u}{u^2 - a^4}, \qquad u^-(u) = -\frac{4 i\sqrt{-t}\,u}{u^2 - 1}, \qquad \frac{u^-(u)}{u^+(u)} = \frac{u^2 - a^4}{a^2(u^2 - 1)}.$$
4. Conjugating the integral equation by $u^-(u)$ via $\mathcal{E}(u) \equiv u^-(u)\, F(u)$ and $\mathcal{E}^{(0)}(u) \equiv u^-(u)\, F_0(u)$, the conjugated kernel simplifies miraculously to a **pure Cauchy kernel** plus a pole at $u' = 0$:
   $$K_{\rm conj}(u|u') \equiv w'(1-w')\frac{u^-(u')}{u^-(u)}\frac{u^+(u') - u^-(u)}{w' - w} = 2i\sqrt{-t}\,\frac{a^2 u - u'}{(a^2 - 1)(u - u')},$$
   $$\frac{a^2 u - u'}{u'(a^2 - 1)(u - u')} = \frac{1}{u - u'} + \frac{a^2}{a^2 - 1}\frac{1}{u'}.$$
   Since $\frac{(Q^+)^2}{4\pi i}\cdot\frac{1}{i}\cdot\frac{\pi\lambda}{(Q^+)^2}\cdot\frac{2i\sqrt{-t}}{i\sqrt{-t}} = -\frac{\lambda}{2}$, the entire 2-component adjoint integral equation collapses to the single scalar Cauchy singular integral equation on $\Gamma = \Gamma_+ \cup \Gamma_-$:
   $$\boxed{F(u) = F_0(u) - \frac{\lambda}{2}\dashint_{\Gamma_+ \cup \Gamma_-}\left(\frac{1}{u - u'} + \frac{a^2}{a^2 - 1}\frac{1}{u'}\right) F(u')\,du'.}$$

### Step 4.2: Carleman Function and Exact Cauchy Residue Proof

Define the single-valued analytic function on $\mathbb{CP}^1 \setminus (\Gamma_+ \cup \Gamma_-)$:
$$G(u) \equiv \left(\frac{u - a^2}{a(u - 1)}\right)^{\widetilde\lambda/2}\left(\frac{u + a^2}{a(u + 1)}\right)^{\widetilde\lambda/2} = \left(\frac{u^2 - a^4}{a^2(u^2 - 1)}\right)^{\widetilde\lambda/2}, \qquad \frac{\pi\lambda}{2} \equiv \tan\!\left(\frac{\pi\widetilde\lambda}{2}\right),$$
using the principal branch of the logarithm on $\mathbb{C}\setminus(-\infty, 0]$. For $u = e^{i\phi}$ on the unit circle, $\frac{e^{i\phi} - e^{2i\alpha_0}}{e^{i\alpha_0}(e^{i\phi} - 1)} = \frac{\sin(\phi/2 - \alpha_0)}{\sin(\phi/2)}$ is strictly negative precisely on $\Gamma_+$ and positive on the rest of $|u| = 1$, and identically for $\Gamma_-$. Therefore:
- $G(u)$ is analytic on $\mathbb{CP}^1 \setminus (\Gamma_+ \cup \Gamma_-)$, with exact values $G(0) = a^{+\widetilde\lambda}$ and $G(\infty) = a^{-\widetilde\lambda}$.
- Its boundary values approaching $\Gamma = \Gamma_+ \cup \Gamma_-$ from inside ($|u'| < 1$) and outside ($|u'| > 1$) are
  $$G_{\rm in}(u') = e^{+i\pi\widetilde\lambda/2}|G(u')|, \qquad G_{\rm out}(u') = e^{-i\pi\widetilde\lambda/2}|G(u')|,$$
  giving exact discontinuity and principal-value average:
  $$G_{\rm in}(u') - G_{\rm out}(u') = 2i\sin\!\left(\frac{\pi\widetilde\lambda}{2}\right)|G(u')|, \qquad \frac{G_{\rm in}(u') + G_{\rm out}(u')}{2} = \cos\!\left(\frac{\pi\widetilde\lambda}{2}\right)|G(u')|.$$

Let $u_e, u_o \in \mathbb{CP}^1$ be the images of the external kinematics $(x_e, p_e)$ and $(y_e, q_e)$, obtained from $r = (-i p - m)/x$ via $u = (\sqrt{-t} + ir)/(\sqrt{-t} - ir)$. Because $w(\Gamma) = (0, 1)$ while $x_e, y_e \notin [0, 1]$ for all physical scattering kinematics with $q^+ \neq 0$, both $u_e$ and $u_o$ lie **strictly outside** the branch cuts $\Gamma_+ \cup \Gamma_-$.

Now consider the meromorphic function
$$R(u') \equiv \left(\frac{1}{u - u'} + \frac{a^2}{a^2 - 1}\frac{1}{u'}\right)\left(\frac{u' + u_e}{u' - u_e} + C\right),$$
where $C$ is a constant to be determined. Integrate $G(u') R(u') du'$ around the keyhole contour $\mathcal{C}_\Gamma$ wrapping counterclockwise around $\Gamma_+$ and $\Gamma_-$ (running along the inside $|u'| = 1^-$ in the positive $\Gamma$ direction and returning along $|u'| = 1^+$ in the opposite direction). Since $\mathcal{C}_\Gamma$ bounds the exterior domain $\mathbb{CP}^1 \setminus \Gamma$ with positive orientation relative to the exterior poles $\{0, u_e, \infty\}$ (and half-residue at $u' = u$ when $u \in \Gamma$), Cauchy's Residue Theorem gives:
$$\frac{2i\sin(\pi\widetilde\lambda/2)}{2\pi i}\dashint_{\Gamma} |G(u')| R(u')\,du' = \operatorname{Res}_{u'=0}[G R] + \operatorname{Res}_{u'=\infty}[G R] + \operatorname{Res}_{u'=u_e}[G R] + \begin{cases}\cos\!\big(\frac{\pi\widetilde\lambda}{2}\big)|G(u)|\operatorname{Res}_{u'=u}[R], & u \in \Gamma, \\ G(u)\operatorname{Res}_{u'=u}[R], & u \notin \Gamma.\end{cases}$$

We evaluate the four residues explicitly (all verified symbolically in Gate 3):
1. **Residues at $u' = 0$ and $u' = \infty$:**
   $$\operatorname{Res}_{u'=0}[G R] = a^{\widetilde\lambda}\frac{a^2}{a^2 - 1}(C - 1), \qquad \operatorname{Res}_{u'=\infty}[G R] = -a^{-\widetilde\lambda}\frac{1}{a^2 - 1}(C + 1).$$
   The sum $\operatorname{Res}_{u'=0} + \operatorname{Res}_{u'=\infty} = 0$ vanishes **if and only if**
   $$C = \frac{a^{2(1+\widetilde\lambda)} + 1}{a^{2(1+\widetilde\lambda)} - 1} = -i\cot\!\big((1+\widetilde\lambda)\alpha_0\big) = -i\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\right).$$
2. **Residue at $u' = u_e$:**
   $$\operatorname{Res}_{u'=u_e}[G R] = G(u_e)\cdot 2\,\frac{a^2 u - u_e}{(a^2 - 1)(u - u_e)} = G(u_e)\,\frac{K_{\rm conj}(u|u_e)}{i\sqrt{-t}}.$$
   Recalling $F_0(u) = \sigma_{\rm proc}\frac{\pi\lambda}{(Q^+)^2}\frac{K_{\rm conj}(u|u_e)}{x_e(1-x_e)u^-(u_e)}$ (with $\sigma_{\rm proc} = +1$ for Process I, $-1$ for Process II) and $u^+(u_e)u^-(u_e) = \frac{t - 4m^2}{x_e(1-x_e)}$, this is proportional to the exact inhomogeneous driving term $F_0(u)$!
3. **Residue at $u' = u$:** $\operatorname{Res}_{u'=u}[R] = -\left(\frac{u + u_e}{u - u_e} + C\right)$.

**Proof for the dressed $1 \to 3$ vertex ($u \in \Gamma$):** Set
$$F(u) \equiv \sigma_{\rm proc}\frac{2\sin(\pi\widetilde\lambda/2)}{(Q^+)^2(t - 4m^2)}\,\frac{u^+(u_e)}{G(u_e)}\,|G(u)|\,i\sqrt{-t}\left(\frac{u + u_e}{u - u_e} - i\cot\!\big((1+\widetilde\lambda)\alpha_0\big)\right).$$
Substituting into the integral operator $-\frac{\lambda}{2}\dashint_\Gamma \left(\frac{1}{u-u'} + \frac{a^2}{a^2-1}\frac{1}{u'}\right)F(u')\,du'$ and applying the residue formula above:
- The $\operatorname{Res}_{u'=u_e}$ term carries $-\frac{\lambda}{2}\cdot\frac{\pi}{\sin(\pi\widetilde\lambda/2)}\cdot 2\sin\!\big(\frac{\pi\widetilde\lambda}{2}\big) = -\pi\lambda$ and $G(u_e)/G(u_e) = 1$, giving **$-F_0(u)$** identically.
- The half-residue at $u' = u \in \Gamma$ carries $-\frac{\lambda}{2}\cdot\frac{\pi}{\sin(\pi\widetilde\lambda/2)}\cdot\big(-\cos\frac{\pi\widetilde\lambda}{2}\big) = +\frac{\pi\lambda}{2}\cot\frac{\pi\widetilde\lambda}{2} = +1$, giving **$+F(u)$** identically.

Hence $-\frac{\lambda}{2}\dashint_\Gamma K F = -F_0(u) + F(u) \iff F(u) = F_0(u) - \frac{\lambda}{2}\dashint_\Gamma K F$. Multiplying by $u^-(u)$ yields the **exact closed-form dressed $1 \to 3$ vertex** $\mathcal{E}(u) = u^-(u)F(u)$:
$$\boxed{\mathcal{E}^b(w) = \sigma_{\rm proc}\frac{2\sin(\pi\widetilde\lambda/2)}{(Q^+)^2(t - 4m^2)}\,\frac{u^+(u_e)\,u_b^-(w)}{G(u_e)}\,\left|\frac{u_b^-(w)}{u_b^+(w)}\right|^{\widetilde\lambda/2} i\sqrt{-t}\left(\frac{u(w,b) + u_e}{u(w,b) - u_e} - i\cot\!\big((1+\widetilde\lambda)\alpha_0\big)\right).}$$

**Proof for the connected adjoint amplitude ($u = u_o \notin \Gamma$):** In the projection integral $N\mathcal{T}_{\rm A} = -\mathcal{H}_4^{\rm A, cl} + \frac{(Q^+)^2}{4\pi i}\int_\Gamma \mathcal{A}^{(0)}\mathcal{E}$, replacing $u \in \Gamma$ by the external outgoing point $u_o \notin \Gamma$ gives an extra minus sign relative to $\mathcal{E}^{(0)}$ (since $\mathcal{A}^{(0)}\mathcal{E}^{(0)} = -\mathcal{V}_{\rm S}(y_e|w)\mathcal{V}_{\rm S}(w|x_e)$ in both Process I and Process II) and converts the half-residue $\cos(\frac{\pi\widetilde\lambda}{2})|G(u)|$ into the **full residue** $G(u_o)$! Therefore:
- The $\operatorname{Res}_{u'=u_e}$ term equals $+\mathcal{V}_{\rm S}(y_e|x_e) = +\mathcal{H}_4^{\rm A, cl}$, **cancelling the tree-level term $-\mathcal{H}_4^{\rm A, cl}$ identically**!
- The sole surviving residue at $u' = u_o$ carries $\frac{\lambda}{2}\cdot\frac{\pi}{\sin(\pi\widetilde\lambda/2)}\cdot 2\sin\!\big(\frac{\pi\widetilde\lambda}{2}\big) = \pi\lambda$ (notice $\sin(\frac{\pi\widetilde\lambda}{2})$ cancels identically, leaving the bare lightcone coupling $\lambda = \frac{2}{\pi}\tan\frac{\pi\widetilde\lambda}{2}$ with **zero** factors of $\cos\frac{\pi\widetilde\lambda}{2}$!):
$$\boxed{\mathcal{T}_{\rm A}^{\rm naive\, LC}(y, q | x, p) = -\frac{1}{N}\frac{\pi\lambda}{(Q^+)^2}\,\frac{u^+(u_e)\,u^-(u_o)}{t - 4m^2}\,\frac{G(u_o)}{G(u_e)}\,i\sqrt{-t}\left(\frac{u_o + u_e}{u_o - u_e} - i\cot\!\big((1+\widetilde\lambda)\alpha_0\big)\right).}$$

---

## 5. Exact COM Kinematic Reduction and Lorentz Invariance

Passing to center-of-mass coordinates $\vec p_1 = |\vec p|(\cos\alpha, \sin\alpha) = -\vec p_2$, $\vec p_3 = |\vec p|(\cos\beta, \sin\beta) = -\vec p_4$ with $|\vec p| = \frac{1}{2}\sqrt{s - 4m^2} = m\sinh\chi$, $\sqrt{s} = 2m\cosh\chi$, and scattering angle $\theta \equiv \beta - \alpha$, introduce the rational exponential variables $A = e^{i\alpha/2}$, $B = e^{i\beta/2}$, $C = e^\chi$. For Process I ($q^+ > 0$), direct algebraic simplification yields
$$u_e = -\frac{AB + 1}{AB - 1}\cdot\frac{A(C+1) + B(C-1)}{A(C+1) - B(C-1)}, \qquad u_o = -\frac{AB + 1}{AB - 1}\cdot\frac{A(C-1) - B(C+1)}{A(C-1) + B(C+1)}.$$
The frame-dependent factor $-\frac{AB+1}{AB-1} = i\cot\frac{\alpha+\beta}{4}$ cancels identically in the ratio $u_o/u_e$, and three exact rational identities hold identically (symbolically verified to `0` in Gate 3 of `verify_all.py`):
1. **Kinematic scattering identity:**
   $$i\sqrt{-t}\,\frac{u_o + u_e}{u_o - u_e} = -\frac{i}{2}\,\frac{s - 4m^2}{\sqrt{s}}\sin\theta.$$
2. **Anyonic phase reduction identity:**
   $$\frac{G(u_o)}{G(u_e)} = e^{i\widetilde\lambda\big(\varphi^{(0)}(\alpha) - \varphi^{(0)}(\beta) + 2\varphi^{(0)}(\theta/2)\big)},$$
   where $\varphi^{(0)}(\gamma) = \arctan_2(\sqrt{s}\sin\gamma,\, 2m\cos\gamma)$ satisfies $e^{2i\varphi^{(0)}(\gamma)} = \frac{2m\cos\gamma + i\sqrt{s}\sin\gamma}{2m\cos\gamma - i\sqrt{s}\sin\gamma}$.
3. **Normalization and leading phase identity:**
   $$\frac{1}{(Q^+)^2}\frac{u^+(u_e)\,u^-(u_o)}{t - 4m^2} = \frac{1}{(P^+)^2\sqrt{x(1-x)y(1-y)}}\,e^{i\big(\varphi^{(0)}(\alpha) - \varphi^{(0)}(\beta) + 2\varphi^{(0)}(\theta/2)\big)} = 4\,|\mathcal{N}(\alpha)\mathcal{N}(\beta)|\,e^{i\big(\varphi^{(0)}(\alpha) - \varphi^{(0)}(\beta) + 2\varphi^{(0)}(\theta/2)\big)},$$
   where $|\mathcal{N}(\alpha)| = \frac{1}{2\sqrt{p_1^+ p_2^+}} = \frac{1}{2P^+\sqrt{x(1-x)}}$ is boost-covariant under $P^+ \to e^\eta P^+$.

Under particle–antiparticle exchange $(\alpha, \beta) \mapsto (\alpha + \pi, \beta + \pi)$, i.e. $(A, B) \mapsto (iA, iB)$, Process I maps directly to Process II ($q^+ < 0$) via $u \mapsto -1/u$ with all three identities preserved identically. Substituting these three identities into $\mathcal{T}_{\rm A}^{\rm naive\, LC}$ gives the exact lightfront-basis adjoint amplitude:
$$\mathcal{T}_{\rm A}^{\rm naive\, LC}(y, q | x, p) = |\mathcal{N}(\alpha)\mathcal{N}(\beta)|\, e^{i(1+\widetilde\lambda)(\varphi^{(0)}(\alpha) - \varphi^{(0)}(\beta))}\,\Big(-e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\Big)\,\frac{4\pi\lambda}{N}\left[-\frac{i}{2}\frac{s-4m^2}{\sqrt{s}}\sin\theta + \sqrt{-t}\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\right)\right].$$
Crucially, the factor $|\mathcal{N}(\alpha)\mathcal{N}(\beta)|$ absorbs $P^+$ completely, and the remaining dependence on the individual incoming and outgoing angles $(\alpha, \beta)$ factors cleanly into $e^{i(1+\widetilde\lambda)(\varphi^{(0)}(\alpha) - \varphi^{(0)}(\beta))}$ times a function solely of $(s, \theta)$, proving exact $2+1$D Lorentz invariance across all boosts $\eta$, across both $q^+ > 0$ and $q^+ < 0$, and across the $q^+ \to 0^\pm$ transition (verified numerically to $< 10^{-12}$ in Gate 6 of `verify_all.py`).

---

## 6. Fixing the Asymptotic Anyonic Phases and Spinor Basis Dictionary

### 6.1 Adjoint vs. Singlet Asymptotic State Phases

In [arXiv:2205.09144](https://arxiv.org/abs/2205.09144) (Eqs. (3.11)–(3.13) and (4.22)), the lightfront asymptotic states $|x, p\rangle^{\rm in}$ are related to the covariant rotational states $|\vec p_1, \vec p_2\rangle^{\rm in} = U(R(\alpha) L_1(v))|\vec 0\rangle$ by $|x, p\rangle^{\rm in} = |\mathcal{N}(\alpha)| e^{i\varphi(\alpha)} |\vec p_1, \vec p_2\rangle^{\rm in}$, so that
$$\mathcal{T}(y, q | x, p) = |\mathcal{N}(\alpha)\mathcal{N}(\beta)|\,e^{i(\varphi(\alpha) - \varphi(\beta))}\, T_{\rm cov}(s, \theta).$$
From Section 5, requiring $T_{\rm A}^{\rm GSY}(s, \theta)$ to depend only on $(s, \theta = \beta - \alpha)$ uniquely fixes (up to linear terms in $\alpha$) the adjoint asymptotic phase:
$$\boxed{\varphi_{\rm A}(\alpha) = (1 + \widetilde\lambda)\varphi^{(0)}(\alpha) = 2 h(\lambda)\varphi^{(0)}(\alpha), \qquad h(\lambda) = \frac{1 + \widetilde\lambda}{2}, \qquad \alpha \in (-\pi, \pi).}$$
Compare this with the singlet phase of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144) Eq. (4.22):
$$\varphi_{\rm S}(\alpha) = (1 + \widetilde\lambda)\varphi^{(0)}(\alpha) + \pi\widetilde\lambda\,\Theta(-\alpha), \qquad \alpha \in (-\pi, \pi).$$
**Why $\varphi_{\rm A}(\alpha)$ has no $\pi\widetilde\lambda\,\Theta(-\alpha)$ discontinuity at $\alpha = 0$:**
1. *Analytic origin:* In the singlet channel ($s > 4m^2$), the branch points $y = x_*^\pm$ (corresponding to $\beta = 0, \pi$) lie inside $(0, 1)$, so analytic continuation around $x_*^\pm$ drives the Cauchy pole across the contour and produces the monodromy $\widetilde{\mathcal{T}}^{+,a}(x_*^-|x) = e^{-i\pi\widetilde\lambda}\widetilde{\mathcal{T}}^{-,a}(x_*^-|x)$ and hence the $\pi\widetilde\lambda\Theta(-\alpha)$ jump. In the adjoint channel ($t < 0$), $\mathcal{T}_{\rm A}(y, q | x, p)$ has **no** pinching singularity on $(0, 1)$ and is completely smooth and single-valued across $\alpha, \beta = 0, \pi$.
2. *Physical origin (Wilson lines and $U(N)$ Casimir spin):* In $U(N)$ with $\operatorname{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$, the quadratic Casimirs are $C_2(F) = C_2(\bar F) = \frac{N}{2}$, $C_2(\text{singlet}) = 0$, and $C_2(\text{adjoint}) = N$ (verified explicitly for finite $N = 3, 5, 10, 20$ in Gate 1). The mutual Aharonov–Bohm statistical phase between particle and antiparticle in representation $R$ is $\nu_R = -\frac{C_2(F) + C_2(\bar F) - C_2(R)}{k_{\rm dr}}$, giving $\nu_{\rm singlet} = -\widetilde\lambda$ and $\nu_{\rm adjoint} = 0$ at planar order (in fact, $C_2(F) + C_2(\bar F) - C_2(\text{adj}) = 0$ identically for $U(N)$ at all $N$!). Therefore:
   - In the **singlet** channel, the total spin of the pair is $h_{\rm pair}(\text{singlet}) = 2 h(\lambda) - \widetilde\lambda = 1 \in \mathbb{Z}$ (integer spin): the two $\pi\widetilde\lambda$ Wilson-line overlap jumps at $\alpha = 0, \pi$ cancel the $+2\pi\widetilde\lambda$ single-anyon spin winding of $(1+\widetilde\lambda)\varphi^{(0)}(\alpha)$, making $T_{\rm S}^{\rm GSY}(s, \theta)$ $2\pi$-periodic in $\theta$.
   - In the **adjoint** channel, the two semi-infinite lightcone Wilson lines carry distinct colors $i \neq j$ with zero planar braiding ($\nu_{\rm adj} = 0$), so there is no overlap jump at $\alpha = 0$, and the pair retains its fractional composite spin $h_{\rm pair}(\text{adjoint}) = 2 h(\lambda) = 1 + \widetilde\lambda \notin \mathbb{Z}$. Correspondingly, $T_{\rm A}^{\rm GSY}(s, \theta) \propto -e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}$ picks up the exact composite spin monodromy $e^{+2\pi i(1+\widetilde\lambda)} = e^{+2\pi i\widetilde\lambda}$ under $\theta \to \theta + 2\pi$!

### 6.2 Exact Spinor Basis Dictionary (`2205.09144` vs. Weinberg vs. `1404.6373`)

Any one-particle state phase redefinition $|\vec p\rangle \mapsto e^{i\chi(\vec p)}|\vec p\rangle$ multiplies $T_{\rm S}(s, \theta)$ and $T_{\rm A}(s, \theta)$ by the **identical** phase $e^{i(\chi(\vec p_1)+\chi(\vec p_2)-\chi(\vec p_3)-\chi(\vec p_4))}$, so the ratio $T_{\rm A}(s, \theta)/T_{\rm S}(s, \theta)$ is a basis-independent physical observable. At tree level, direct evaluation of covariant Landau-gauge Feynman diagrams in three independent spinor bases (Gate 7 of `verify_all.py`) establishes:
1. In the **GSY rotational basis** ($U(R(\alpha)L_1(v))|\vec 0\rangle$):
   $$T_{\rm S}^{(0), {\rm GSY}} = \lambda\left(8\pi m - 4\pi i\sqrt{s}\cot\frac{\theta}{2}\right), \qquad T_{\rm A}^{(0), {\rm GSY}} = \frac{\lambda}{N}\left(-8\pi m\cos\theta - 2\pi i\frac{s+4m^2}{\sqrt{s}}\sin\theta\right) = -e^{2i\varphi^{(0)}(\theta/2)}\,\frac{\lambda}{N}\left(8\pi m - 2\pi i\frac{s-4m^2}{\sqrt{s}}\sin\theta\right).$$
2. In **Weinberg's pure-boost basis** ($U(L(\vec p))|\vec 0\rangle$): both amplitudes acquire the common phase $-e^{-i\theta}$, preserving the exact ratio $T_{\rm A}^{(0)}/T_{\rm S}^{(0)}$.
3. In the **lightcone spinor basis** of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) (Eqs. (6.15)–(6.16)): both tree-level amplitudes equal $e^{-i(\varphi^{(0)}(\beta)-\varphi^{(0)}(\alpha))}$ times the GSY amplitudes! When [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) restricts to the special momentum-transfer frame $q^+ = q^- = 0$ (which in COM coordinates is $\beta = -\alpha$, i.e. $\alpha = -\theta/2$, $\beta = +\theta/2$), the lightcone spinor phase evaluates to
   $$e^{-i(\varphi_{\rm A}(\beta) - \varphi_{\rm A}(\alpha))}\Big|_{\beta=\theta/2,\, \alpha=-\theta/2} = e^{-2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)},$$
   which **cancels** the $+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)$ factor identically! This fixes the exact all-orders phase dictionary between the GSY covariant rotational basis and the [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) convention (where $m = -c_F$ and overall $T$-matrix sign is flipped as in Footnote 2 of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144)):
   $$\boxed{T_{\rm A}^{\rm GSY}(s, \theta) = -\,e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\, T_{\rm A}^{\rm JMM}(s, \theta), \qquad e^{2i\varphi^{(0)}(\theta/2)} = \frac{2m\sqrt{-u} + i\operatorname{sgn}(\sin\theta)\sqrt{s(-t)}}{2m\sqrt{-u} - i\operatorname{sgn}(\sin\theta)\sqrt{s(-t)}}.}$$

---

## 7. Fixing the Level Convention, Modified Crossing Relation, Unitarity, and Bose–Fermi Duality

### 7.1 Bare Lightcone Level $k_{\rm LC}$ vs. Dimensional-Reduction Level $k_{\rm dr}$

In the planar singlet sector ($O(N^0)$) studied in [arXiv:2205.09144](https://arxiv.org/abs/2205.09144), $N$ and $k$ enter only through the single ratio $\lambda = N/k_{\rm LC}$, so the smooth principal-value regulator $\frac{1}{(p^+)_\varepsilon}$ produces a finite coupling redefinition
$$\lambda = \frac{N}{k_{\rm LC}} = \frac{2}{\pi}\tan\!\left(\frac{\pi\widetilde\lambda}{2}\right), \qquad \widetilde\lambda = \frac{N}{k_{\rm dr}} = \frac{2}{\pi}\arctan\!\left(\frac{\pi\lambda}{2}\right) \in (-1, 1),$$
where $k_{\rm dr} = \kappa + N\operatorname{sgn}(\kappa)$ is the Chern–Simons level in the dimensional-reduction scheme of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373).

At leading nonzero order $O(1/N)$ in the adjoint sector, however, **$N$ and $k$ decouple**, exposing a sharp, exact distinction between the unmodified naive Hamiltonian $\widehat{H}_{\rm naive}$ and the physical level-$k_{\rm dr}$ theory:

1. **Unmodified $\widehat{H}_{\rm naive}$ (bare level $k_{\rm LC}$ across all quartic sectors):**
   From Sections 4–5, $\widehat{H}_{\rm naive}$ yields
   $$T_{\rm A}^{\rm naive\, LC}(s, \theta) = -\,e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\,\frac{4\pi\lambda}{N}\left[-\frac{i}{2}\frac{s-4m^2}{\sqrt{s}}\sin\theta + \sqrt{-t}\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\right)\right].$$
   Comparing with the diagrammatic result of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) (Eq. (3.11), with $m = -c_F > 0$, so $\operatorname{sgn}(m_F) = -1$ and $\lambda_F - \operatorname{sgn}(m_F) = \widetilde\lambda + 1$, and opposite $T$-matrix sign):
   $$T_{\rm A}^{\rm JMM}(s, \theta) = \frac{4\pi\widetilde\lambda}{N}\left[-\frac{i}{2}\frac{s-4m^2}{\sqrt{s}}\sin\theta + \sqrt{-t}\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\right)\right],$$
   every kinematic function and anyonic spin phase agrees identically, while the overall $s, t$-independent prefactor differs by the exact level ratio
   $$\frac{T_{\rm A}^{\rm naive\, LC}(s, \theta)}{-\,e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)}\,T_{\rm A}^{\rm JMM}(s, \theta)} = \frac{k_{\rm dr}}{k_{\rm LC}} = \frac{\lambda}{\widetilde\lambda} = \frac{2\tan(\pi\widetilde\lambda/2)}{\pi\widetilde\lambda} = 1 + \frac{\pi^2}{12}\widetilde\lambda^2 + O(\widetilde\lambda^4).$$
   This discrepancy first appears at 2-loop order ($O(\lambda^3/N)$, explicitly verified in Gate 7 of `verify_all.py`): in $\widehat{H}_{\rm naive}$, the external tree vertex $\mathcal{H}_4^{\rm A, cl} \propto \lambda/N$ never undergoes Cauchy pinching inside $(0, 1)$, whereas repeated internal singlet rescattering shifts the coupling inside $\cot((1+\widetilde\lambda)\alpha_0)$ to $\widetilde\lambda = \lambda - \frac{\pi^2}{12}\lambda^3 + \dots$.

2. **Why the physical theory at fixed integer $N$ requires the $k_{\rm dr}$ level convention ($Z_{\rm A} = \widetilde\lambda/\lambda$):**
   Three independent physical principles prove that $T_{\rm A}^{\rm phys}$ must carry $\frac{4\pi}{k_{\rm dr}} = \frac{4\pi\widetilde\lambda}{N}$ rather than $\frac{4\pi}{k_{\rm LC}} = \frac{4\pi\lambda}{N}$:
   - **Bose–Fermi duality and the critical $O(N_B)$ boson limit:** Under the level-rank duality of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373) ($k_B = -k_F$, $N_B = |k_F| - N_F$, $\lambda_B = \widetilde\lambda - \operatorname{sgn}(\widetilde\lambda)$; for $m = -c_F > 0$, $\lambda_F m_F > 0$ selects $\widetilde\lambda \in (-1, 0)$ with $\lambda_B = \widetilde\lambda + 1 \in (0, 1)$), the bosonic adjoint amplitude $T_{\rm A}^{B\infty}(s,\theta) = \frac{4\pi}{k_B}\big[+\frac{i}{2}\frac{s-4m^2}{\sqrt{s}}\sin\theta - \sqrt{-t}\cot(\lambda_B\alpha_0)\big]$ matches $T_{\rm A}^{\rm JMM}$ identically if and only if the prefactor is $\frac{4\pi}{k_{\rm dr}}$. In particular, as $\widetilde\lambda \to -1^+$ ($\lambda_B \to 0^+$, $N_B = |k_{\rm dr}|(1 + \widetilde\lambda)$), $N_B T_{\rm A}^{\rm JMM} \to -\frac{4\pi\sqrt{-t}}{\arctan(\sqrt{-t}/(2m))}$ reproduces the exact finite $1/N_B$ $t$-channel $\sigma$-exchange amplitude of the critical $O(N_B)$ vector model, whereas $N_B T_{\rm A}^{\rm naive\, LC} \propto \frac{1}{1+\widetilde\lambda}$ diverges to infinity (Gate 8 of `verify_all.py`).
   - **Witten's modified crossing relation:** The ratio of connected singlet to crossed adjoint amplitudes must equal the circular Wilson loop quantum dimension $\frac{\langle W_\square\rangle}{N} \cdot N = \frac{k_{\rm dr}\sin(\pi\widetilde\lambda)}{\pi} = N\frac{\sin(\pi\widetilde\lambda)}{\pi\widetilde\lambda}$.
   - **Renormalization in the cutoff lightcone Hamiltonian:** As emphasized in Section 2.2 of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144), the non-gauge-invariant cutoff Hamiltonian $\widehat{\mathcal{H}}$ may differ from $\widehat{H}_{\rm naive}$ by finite counterterms fixed by physical symmetries. Keeping $\widehat{\mathcal{H}}_4^{\rm S}$ at $\lambda = \frac{2}{\pi}\tan(\frac{\pi\widetilde\lambda}{2})$ and introducing the finite $O(1/N)$ level-convention renormalization
     $$\widehat{\mathcal{H}}_4^{\rm A} \;\mapsto\; Z_{\rm A}(\lambda)\,\widehat{\mathcal{H}}_4^{\rm A}, \qquad \widehat{\mathcal{H}}_4^{1\to 3,\, 3\to 1} \;\mapsto\; \sqrt{Z_{\rm A}(\lambda)}\,\widehat{\mathcal{H}}_4^{1\to 3,\, 3\to 1}, \qquad Z_{\rm A}(\lambda) \equiv \frac{k_{\rm LC}}{k_{\rm dr}} = \frac{\widetilde\lambda}{\lambda} = \frac{\arctan(\pi\lambda/2)}{\pi\lambda/2} \in (0, 1]$$
     (with $\mathcal{C}_4^{\rm A} \mapsto Z_{\rm A}\mathcal{C}_4^{\rm A}$ and $\mathcal{C}_4^{1\to 3, 3\to 1} \mapsto \sqrt{Z_{\rm A}}\mathcal{C}_4^{1\to 3, 3\to 1}$) preserves:
     - exact **Hermiticity** for all $\lambda \in \mathbb{R}$ (since $Z_{\rm A}(\lambda) > 0$, $\sqrt{Z_{\rm A}(\lambda)} \in \mathbb{R}_{>0}$),
     - exact **UV/IR divergence cancellation** to all orders (since $\mathcal{C}_4^{\rm A}$ and $\mathcal{A}\mathcal{E}$ both scale by $Z_{\rm A}$, while $\mathcal{C}_4^{1\to 3}$ and $\mathcal{H}_4^{\rm S}\mathcal{E}$ both scale by $\sqrt{Z_{\rm A}}$),
     - exact **$2+1$D Lorentz invariance** (since tree and 4-particle terms scale by the same constant $Z_{\rm A}$),
     - the entire **$O(N^0)$ singlet sector** of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144) untouched,
     and yields the exact physical adjoint amplitude $T_{\rm A}^{\rm phys,\, GSY}(s, \theta) = -e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)} T_{\rm A}^{\rm JMM}(s, \theta)$.

### 7.2 Exact Modified Anyonic Crossing Relation and Unitarity

In the conventions of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144), the singlet $S$-matrix is $S_{\rm S} = \cos(\pi\widetilde\lambda)\,I - i(2\pi)^3\delta^3\,\widetilde T_{\rm S}^{\rm GSY}$, where
$$\widetilde T_{\rm S}^{\rm GSY}(s, \theta) = -4i\sqrt{s}\sin(\pi\widetilde\lambda)\left[\cot\frac{\theta}{2} - i\,\frac{1 - e^{i\pi\widetilde\lambda}\left(\frac{\sqrt{s}+2m}{\sqrt{s}-2m}\right)^{\widetilde\lambda+1}}{1 + e^{i\pi\widetilde\lambda}\left(\frac{\sqrt{s}+2m}{\sqrt{s}-2m}\right)^{\widetilde\lambda+1}}\right].$$
*(Note on Eq. (1.7) of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144): the published Eq. (1.7) has a typographical sign flip in the rational factor $R_S(s)$, writing $(1+X)/(1-X)$ instead of $(1-X)/(1+X)$ with $X = e^{i\pi\widetilde\lambda}(\frac{\sqrt{s}+2m}{\sqrt{s}-2m})^{\widetilde\lambda+1}$. With $(1-X)/(1+X)$, $\widetilde T_{\rm S}^{\rm GSY}$ reproduces the tree-level $8\pi m$ term of Eq. (4.5), the 1-loop amplitude of Eq. (4.12), and the exact unitary $s$-wave phase $|S_0(s)| = 1$ of Eq. (4.26), all verified to $10^{-16}$ in Gate 8 of `verify_all.py`.)*

Analytically continuing $T_{\rm A}^{\rm JMM}(s_{\rm arg}, t_{\rm arg}, u_{\rm arg})$ under $s \leftrightarrow t$ by setting $(s_{\rm arg}, t_{\rm arg}, u_{\rm arg}) = (t, s + i0^+, u)$ takes $\sqrt{-t_{\rm arg}} \to -i\sqrt{s}$ and
$$\arctan\!\left(\frac{\sqrt{-t_{\rm arg}}}{2m}\right) \;\longrightarrow\; \frac{1}{2i}\ln\!\left(\frac{2m + \sqrt{s}}{2m - \sqrt{s} - i0^+}\right) = \frac{1}{2i}\left[\ln\!\left(\frac{\sqrt{s}+2m}{\sqrt{s}-2m}\right) + i\pi\right],$$
so $e^{2i(1+\widetilde\lambda)\arctan(\sqrt{-t_{\rm arg}}/(2m))} \to -e^{i\pi\widetilde\lambda}\left(\frac{\sqrt{s}+2m}{\sqrt{s}-2m}\right)^{\widetilde\lambda+1}$, and therefore
$$\sqrt{-t_{\rm arg}}\cot\!\left((1+\widetilde\lambda)\arctan\frac{\sqrt{-t_{\rm arg}}}{2m}\right) \;\longrightarrow\; -\sqrt{s}\,\frac{1 - e^{i\pi\widetilde\lambda}\left(\frac{\sqrt{s}+2m}{\sqrt{s}-2m}\right)^{\widetilde\lambda+1}}{1 + e^{i\pi\widetilde\lambda}\left(\frac{\sqrt{s}+2m}{\sqrt{s}-2m}\right)^{\widetilde\lambda+1}}.$$
Thus we obtain the **exact modified anyonic crossing relation** between the singlet and adjoint amplitudes derived from the lightcone Hamiltonian:
$$\widetilde T_{\rm S}^{\rm GSY}(s, t, u) = \frac{k_{\rm dr}\sin(\pi\widetilde\lambda)}{\pi}\,T_{\rm A}^{\rm JMM}(t, s, u) = N\frac{\sin(\pi\widetilde\lambda)}{\pi\widetilde\lambda}\,T_{\rm A}^{\rm JMM}(t, s, u),$$
with $T_{\rm A}^{\rm JMM}(s, \theta) = -e^{-2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)} T_{\rm A}^{\rm phys,\, GSY}(s, \theta)$ (and, prior to applying $Z_{\rm A} = \widetilde\lambda/\lambda$, $\widetilde T_{\rm S}^{\rm GSY}(s, t, u) = N\cos^2(\frac{\pi\widetilde\lambda}{2})\,T_{\rm A}^{\rm naive\, LC, stripped}(t, s, u)$).

Finally, our exact adjoint amplitude satisfies **all $O(1/N)$ unitarity and non-relativistic checks**:
- **Unitarity:** Since $S_{\rm A} = I - i(2\pi)^3\delta^3 T_{\rm A}$, $S_{\rm A}^\dagger S_{\rm A} = I + O(1/N^2)$ requires Hermiticity $T_{\rm A}(s, \theta)^* = T_{\rm A}(s, -\theta)$ and $\operatorname{Im} T_{\rm A}(s, 0) = 0$ (as the $s$-channel adjoint total cross-section is $O(1/N^2)$). Because $\varphi^{(0)}(-\theta/2) = -\varphi^{(0)}(\theta/2)$, $\sin(-\theta) = -\sin\theta$, and $\sqrt{-t}$ is real and even in $\theta$, both $T_{\rm A}^{\rm JMM}$ and $T_{\rm A}^{\rm phys,\, GSY}$ satisfy $T_{\rm A}(s, \theta)^* = T_{\rm A}(s, -\theta)$ and $\operatorname{Im} T_{\rm A}(s, 0) = 0$ identically to all orders in $\lambda$.
- **Non-relativistic limit ($s \to 4m^2$, $t \to 0$):** $\sqrt{-t}\cot\big((1+\widetilde\lambda)\arctan\frac{\sqrt{-t}}{2m}\big) \to \frac{2m}{1+\widetilde\lambda}$, giving $T_{\rm A}^{\rm JMM}(s \to 4m^2, \theta) = \frac{8\pi m}{N}\frac{\widetilde\lambda}{1+\widetilde\lambda}$ and $T_{\rm A}^{\rm phys,\, GSY}(s \to 4m^2, \theta) = -e^{i(1+\widetilde\lambda)\theta}\frac{8\pi m}{N}\frac{\widetilde\lambda}{1+\widetilde\lambda}$.

---

## 8. Independent Computational Verification Summary

All symbolic identities, finite-$N$ $U(N)$ color-scaling checks, UV/IR cancellations, Cauchy residue steps, COM reduction identities, all-orders integral-equation checks (both Process I $q^+ > 0$ and Process II $q^+ < 0$), blind Nyström linear-system solves (without using the closed-form ansatz), Lorentz/boost/$q^+ \to 0^\pm$ invariance checks, 3-basis tree and 1-/2-loop perturbative checks, modified crossing, unitarity, non-relativistic limits, and Bose–Fermi duality are independently verified in `verify_all.py`, with exact reproducible output recorded in `verification_output.txt`.

## References

- B. Gabai, J. Sandor, and X. Yin, *Anyon Scattering from Lightcone Hamiltonian: the Singlet Channel*, JHEP 09 (2022) 145, https://arxiv.org/abs/2205.09144
- S. Jain, M. Mandlik, S. Minwalla, T. Takimi, S. R. Wadia, and S. Yokoyama, *Unitarity, Crossing Symmetry and Duality of the S-matrix in large $N$ Chern-Simons theories with fundamental matter*, JHEP 04 (2015) 129, https://arxiv.org/abs/1404.6373
