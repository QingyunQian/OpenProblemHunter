# Finite-copy spectral reconstruction of imaginary pseudo-entropy from integer swap moments

## Scope and assumptions (partial result)

This note presents a **partial result** for PC-9208: a regulated, finite-copy auxiliary-register interferometric protocol (together with a calibrated single-fringe synthesis and a contour error certificate) that reconstructs the replica-defined imaginary part of the von Neumann pseudo-entropy from integer swap moments $p_j = \operatorname{Tr}(T^j)$ for general finite-dimensional—including non-normal and non-diagonalizable—transition matrices $T$.

We emphasize up front what this protocol **does** and **does not** establish:

1. **Replica definition vs. independent information-theoretic characterization.** The identity
   $$v_A \equiv \left.\frac{d}{ds}\arg\operatorname{Tr}(T^{1+s})\right|_{s=0} = \operatorname{Im}\sum_{\lambda\ne 0}\lambda\log\lambda = -\operatorname{Im}S_A$$
   is the standard replica definition of $-\operatorname{Im}S_A$. Recovering $v_A$ from integer swap moments via Newton's identities and spectral reconstruction is an algebraic/interferometric extraction protocol for that definition; it does **not** supply a new independent quantum-information-theoretic operational characterization (such as an intrinsic channel-coding, resource, or discrimination task whose optimal value equals $-\operatorname{Im}S_A$ beyond its replica phase-slope definition).
2. **Assumptions sidestepping non-unitarity of the dual CFT.** The protocol does not operate natively within the non-unitary Hilbert space of a dS$_3$/CFT$_2$ dual. Instead, it relies on three explicit external assumptions:
   - **(a) External positive-Hilbert-space amplitude encodings of Euclidean open-index contractions:** access to the regulated Euclidean open-index contraction tensors $u$ and $l$ before gluing (with any indefinite pairing absorbed into the linear functional $l$), together with the ability to prepare normalized amplitude encodings $|u\rangle$ and $|\bar l\rangle$ in an ordinary positive-definite auxiliary quantum register (potentially at exponential preparation cost in system size or UV cutoff).
   - **(b) Externally supplied logarithm branch/sheet:** integer swap moments determine the nonzero eigenvalue multiset of $T$ but cannot determine the $2\pi i m_\lambda$ branch lifts of $\log\lambda$. The logarithm sheet is therefore supplied externally by the path-integral/state preparation (e.g., by specifying a branch cut or continuous homotopy from a reference point), rather than measured by the integer-replica interferometer.
   - **(c) Finite local dimension and $d = \dim A$ copies:** the regulated subsystem $A$ has finite dimension $d = \dim A$, and exact algebraic reconstruction requires coherent integer-swap interferometry up to $j = d = \dim A$ copies (with a common phase reference across copy numbers and nonzero total overlap $w_1 \ne 0$).
3. **Bulk timelike geometry not derived.** The auxiliary interferometer parameter $s$ (or laboratory time) is **not** identified with bulk Lorentzian time. Consequently, this note does **not** derive or account for the timelike part of the bulk dS$_3$ geometry beyond restating the known holographic formula Eq. (9) of Doi et al. ([arXiv:2210.09457](https://arxiv.org/abs/2210.09457)) and observing UV-cutoff cancellation in fixed-regulator interval differences.

## Relation to the calibrated integer-replica interferometer of arXiv:2606.29235

Misumi ([arXiv:2606.29235](https://arxiv.org/abs/2606.29235)) constructs a phase-calibrated $n$-copy replica interferometer for a unitary real-time transition $|\Psi_t\rangle = e^{-iHt}|\Psi_0\rangle$ in a positive-definite bipartite Hilbert space, measuring the calibrated fringe $\mathcal{A}_n^F = e^{-in\alpha}G_n^F = \mathcal{V}_n e^{i\theta_n}$ with $\theta_n = (1-n)\operatorname{Im} S_{A,n}^F$. That work gives a genuine bounded single-shot operational meaning to integer-$n$ pseudo-Rényi phases via the forward-versus-backward ancilla trace distance $\mathcal{D}_n = \mathcal{V}_n|\sin\theta_n|$, Helstrom-optimal $Y$ readout, relative entropy $I_n^{\mathrm{arrow}}$, and Petz recovery under coarse graining. In Section IV (Eqs. (16)–(18)), it further notes that *assuming a smooth analytic continuation $n \to 1$*, the short-time rate $\lim_{n\to 1}\lim_{t\to 0}\mathcal{D}_n(t)/(|n-1||t|)$ recovers the initial von Neumann time derivative $|\partial_t\operatorname{Im}S_A^F|_{t=0} = |\mathcal{C}_{KH}|$ (the modular-Hamiltonian covariance of [arXiv:2606.14208](https://arxiv.org/abs/2606.14208)).

Relative to [arXiv:2606.29235](https://arxiv.org/abs/2606.29235), the finite-copy spectral reconstruction protocol here adds four specific technical elements (while not providing a single-shot discrimination task for $-\operatorname{Im}S_A$ itself):

1. **Finite-copy algebraic extraction at finite separation without analytic continuation in $n$:** collecting $j = 1, \ldots, d = \dim A$ integer swap moments reconstructs the exact characteristic polynomial via Newton's identities and yields $-\operatorname{Im}S_A$ directly at arbitrary finite transitions (away from $t \to 0$) once the log sheet is specified, avoiding an unmeasured continuation $n \to 1$.
2. **Non-normal and non-diagonalizable transition matrices:** under assumption (a), the construction applies to arbitrary complex regulated transition matrices $T$—including nontrivial Jordan blocks, whose nilpotent parts drop out of $\operatorname{Tr}(T^{1+s})$ by triangularization—rather than only unitary real-time evolutions in a positive Hilbert space.
3. **Calibrated single-fringe synthesis:** after spectral calibration of the distinct nonzero eigenvalues, Lagrange interpolation constructs explicit weights $c_j(s)$ for a classical mixture of integer-copy interferometers whose single complex fringe has exact phase $\arg\operatorname{Tr}(T^{1+s})$ (annihilating any zero eigenspace).
4. **Explicit contour error certificate and sheet-ambiguity bound:** finite-precision fringe errors are propagated rigorously into an upper bound on $|v_A - \tilde v_A|$ via a contour integral around the nonzero spectrum, while the unidentifiable branch shift $2\pi\sum m_\lambda \operatorname{Re}\lambda$ is isolated explicitly.

## Finite-copy integer-swap spectral reconstruction

Fix an interval regulator with finite local index space $d = \dim A$ and nonzero total transition overlap. Take the logarithm sheet supplied externally by the replica path integral, and suppose the nonzero spectrum of the normalized transition matrix $T$ ($\operatorname{Tr} T = 1$) avoids a branch cut admitting this logarithm, with zero either absent or semisimple. Define the replica phase slope
$$v_A = \lim_{s\to 0}\frac{\arg\operatorname{Tr}(T^{1+s})}{s},$$
with continuous phase vanishing at $s = 0$.

Represent the regulated boundary preparation on the full cut by two open-index coefficient tensors $u$ (ket) and $l$ (linear bra, absorbing any indefinite pairing). Under assumption (a), prepare normalized amplitude encodings $|u\rangle$ and $|\bar l\rangle$ in an ordinary positive-definite auxiliary register. For each integer copy number $j = 1, \ldots, d = \dim A$, coherently condition on an ancilla qubit to prepare $|\bar l\rangle^{\otimes j}$ in one branch and $V_A^{(j)}|u\rangle^{\otimes j}$ (where $V_A^{(j)}$ cyclically permutes the $A$ indices across the $j$ copies) in the other branch. Measuring both equatorial ancilla quadratures yields the complex fringe $w_j$ (oriented so that the overlap contracts bra with ket). Index contraction gives
$$p_j \equiv \operatorname{Tr}(T^j) = \frac{w_j}{w_1^j}, \qquad j = 1, \ldots, d,$$
provided the phase reference between the two state preparations is shared across copy numbers; the ratio cancels both state norms and their relative preparation phase, with $p_1 = 1$ identically.

Define the elementary symmetric polynomials recursively via Newton's identities:
$$e_0 = 1, \qquad k e_k = \sum_{j=1}^k (-1)^{j-1} e_{k-j} p_j \quad (k = 1, \ldots, d).$$
The roots (with algebraic multiplicity) of the characteristic polynomial
$$P(z) = \sum_{k=0}^d (-1)^k e_k z^{d-k}$$
are the eigenvalues $\{\lambda\}$ of $T$. By Schur/Jordan triangularization, for any holomorphic branch of $z^{1+s} = z\exp(s\log z)$ defined on a neighborhood of the nonzero spectrum, the nilpotent parts of Jordan blocks contribute strictly off-diagonal entries to $T^{1+s}$ and drop out of the trace:
$$\operatorname{Tr}(T^{1+s}) = \sum_{\lambda \ne 0} \lambda \exp(s\log\lambda).$$
Because $\sum_{\lambda \ne 0} \lambda = p_1 = 1$, differentiating the phase at $s = 0$ yields
$$v_A = \operatorname{Im}\sum_{\lambda \ne 0} \lambda \log\lambda = -\operatorname{Im} S_A.$$

**Sheet non-identifiability.** Shifting the externally supplied branch lift by $\log\lambda \mapsto \log\lambda + 2\pi i m_\lambda$ ($m_\lambda \in \mathbb{Z}$) leaves all integer swap moments $p_j = \sum \lambda^j$ strictly invariant while shifting
$$\Delta v_A = 2\pi \sum_{\lambda \ne 0} m_\lambda \operatorname{Re}\lambda.$$
No finite or infinite collection of integer-replica measurements alone fixes this sheet data; it must be supplied externally (by a branch cut or continuous path tracking from a reference preparation without ambiguous eigenvalue collisions).

## Direct single-fringe phase readout after calibration

Once $w_1$ and the distinct nonzero eigenvalues $\{\lambda_r\}_{r=1}^m$ ($m \le d$) have been calibrated, one can synthesize a single physical interference fringe whose phase is exactly $\arg\operatorname{Tr}(T^{1+s})$ for small real $s$, without implementing a fractional swap. Let $Q_s(z)$ be the Lagrange interpolating polynomial of degree strictly less than $m$ satisfying $Q_s(\lambda_r) = \exp(s\log\lambda_r)$ for each distinct nonzero eigenvalue $\lambda_r$, and expand
$$z Q_s(z) = \sum_{j=1}^m c_j(s)\, z^j.$$
Because $\operatorname{Tr}(T^j)$ depends only on the eigenvalue multiset (not on Jordan nilpotents) and the overall factor $z$ annihilates the zero eigenspace, value interpolation at the distinct nonzero roots suffices even when $T$ has repeated roots or nontrivial Jordan blocks:
$$\sum_{j=1}^m c_j(s)\, p_j = \sum_{\lambda \ne 0} \lambda Q_s(\lambda) = \sum_{\lambda \ne 0} \lambda \exp(s\log\lambda) = \operatorname{Tr}(T^{1+s}).$$
Sample a classical register $j \in \{1, \ldots, m\}$ with probabilities proportional to $|c_j(s)/w_1^j|$, execute the $j$-copy interferometer (padded with identical dummy registers) with phase $\arg(c_j(s)/w_1^j)$ applied to the ket arm, and trace out the classical label. The resulting ancilla fringe is
$$\mathcal{F}(s) = \frac{\sum_{j=1}^m c_j(s)\, p_j}{\sum_{j=1}^m |c_j(s)/w_1^j|}.$$
Since the denominator is strictly positive real, $\arg\mathcal{F}(s) = \arg\operatorname{Tr}(T^{1+s})$ exactly. (If coincident eigenvalues were assigned distinct branch lifts, additional data beyond $z Q_s(z)$ would be required.)

## Contour error certificate

Let $\Gamma$ be a positively oriented closed contour (or union of disjoint closed contours) lying inside the holomorphic domain of the chosen logarithm branch and enclosing all nonzero roots of both the true monic characteristic polynomial $P$ and the reconstructed polynomial $\tilde P$ (with $\tilde p_1 = 1$), while excluding any known zero eigenvalues. Suppose coefficient bounds satisfy $|P(z) - \tilde P(z)| \le \delta < |\tilde P(z)|$ on $\Gamma$, and set
$$\rho = \sup_{z\in\Gamma} \frac{|P(z) - \tilde P(z)|}{|\tilde P(z)|} < 1.$$
By the argument principle with weight $z\log z$ and integration by parts,
$$\sum_{\lambda \ne 0} \lambda\log\lambda - \sum_{\tilde\lambda \ne 0} \tilde\lambda\log\tilde\lambda = \frac{1}{2\pi i}\oint_\Gamma z\log z\,\frac{d}{dz}\log\!\left(\frac{P(z)}{\tilde P(z)}\right)dz = -\frac{1}{2\pi i}\oint_\Gamma (1+\log z)\log\!\left(1 + \frac{P(z)-\tilde P(z)}{\tilde P(z)}\right)dz.$$
Since $|\log(1+u)| \le -\log(1-|u|) \le -\log(1-\rho)$ uniformly on $\Gamma$, taking imaginary parts gives the explicit stability bound
$$|v_A - \tilde v_A| \le \frac{|\Gamma|}{2\pi}\sup_{z\in\Gamma}|1+\log z|\,[-\log(1-\rho)],$$
with additive bounds across disjoint contours. Coefficient error intervals follow from interval arithmetic on the measured fringes $w_j$ and Newton's recurrence whenever the error disk for $w_1$ excludes zero. As expected, conditioning degrades at small overlap $|w_1|$ or when eigenvalues approach the branch cut.

## Holographic dictionary remark (dS$_3$/CFT$_2$)

In global dS$_3$/CFT$_2$, Doi et al. ([arXiv:2210.09457](https://arxiv.org/abs/2210.09457), Eq. (9)) obtain for an arc $A$ of angular size $\theta_A$ on the future $\mathbb{S}^2$ boundary at UV cutoff $\epsilon$ the complex holographic pseudo-entropy
$$S_A = \frac{L_A}{4G_N} = -i\frac{c_{\mathrm{dS}}}{3}\log\!\left[\frac{2}{\epsilon}\sin\!\left(\frac{\theta_A}{2}\right)\right] + \frac{\pi c_{\mathrm{dS}}}{6}, \qquad c_{\mathrm{dS}} = \frac{3R_{\mathrm{dS}}}{2G_N},$$
whose imaginary part comes from the timelike Lorentzian geodesic segment and whose real part comes from the Euclidean hemispherical cap. Restating this known holographic dictionary in terms of $v_A = -\operatorname{Im}S_A$ gives
$$4G_N v_A = 2R_{\mathrm{dS}}\log\!\left[\frac{2}{\epsilon}\sin\!\left(\frac{\theta_A}{2}\right)\right],$$
while the real Euclidean cap contributes zero phase slope. At fixed UV regulator $\epsilon$, taking the difference between two boundary arcs $\theta_A$ and $\theta_B$ cancels both the real cap and the common UV cutoff:
$$4G_N(v_A - v_B) = 2R_{\mathrm{dS}}\log\!\left[\frac{\sin(\theta_A/2)}{\sin(\theta_B/2)}\right]$$
at leading semiclassical order. We reiterate that this comparison merely applies Eq. (9) of [arXiv:2210.09457](https://arxiv.org/abs/2210.09457) and does **not** identify the auxiliary interferometer parameter with bulk Lorentzian time or explain the emergence of timelike bulk geometry from boundary quantum information.

## Numerical checks

`check.py` (standard library only) verifies:
1. A non-normal $2\times 2$ complex transition matrix ($\operatorname{Tr} T = 1$): exact Newton moment recovery, convergence of central finite-difference phase slopes to $v_A = 0.407917089$, and exact calibrated single-fringe phase agreement at $s = \pm 0.003$.
2. A non-diagonalizable $3\times 3$ complex transition matrix containing a $2\times 2$ Jordan block (confirmed non-diagonalizable with $\|(T-\lambda_1 I)(T-\lambda_2 I)\|_\infty = 0.408$): exact Newton reconstruction from $p_1, p_2, p_3$, insensitivity of $\operatorname{Tr}(T^{1+s})$ to the Jordan nilpotent, phase-slope agreement ($0.015371335$), and exact calibrated single-fringe synthesis using only $p_1$ and $p_2$ via value interpolation at the two distinct roots.
3. Exact sheet-shift non-identifiability ($\Delta v_A = 2\pi(2\operatorname{Re}\lambda_1) = 4.398229715$ at unchanged integer moments).
4. The disjoint-contour error certificate on a perturbed $2\times 2$ moment reconstruction ($\max\rho = 0.001457$, actual error $1.12153\times 10^{-4} \le 5.64523\times 10^{-4}$ certified bound).
