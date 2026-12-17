# Unconditional Resolution of PC-90145: One Ebit Is Necessary for the Exact Deterministic LOCC and SEP Implementation of the Elegant Joint Measurement

## Main Result

Let $\{|\Phi_k\rangle\}_{k=1}^4 \subset \mathbb{C}^2_A \otimes \mathbb{C}^2_B$ be the two-qubit **elegant joint measurement** (EJM), defined from the four regular-tetrahedron Bloch unit vectors
$$\mathbf{n}_1 = \frac{(1,1,1)}{\sqrt{3}}, \quad \mathbf{n}_2 = \frac{(1,-1,-1)}{\sqrt{3}}, \quad \mathbf{n}_3 = \frac{(-1,1,-1)}{\sqrt{3}}, \quad \mathbf{n}_4 = \frac{(-1,-1,1)}{\sqrt{3}},$$
by
$$|\Phi_k\rangle := c_+ \, |+\mathbf{n}_k\rangle_A \otimes |-\mathbf{n}_k\rangle_B + c_- \, |-\mathbf{n}_k\rangle_A \otimes |+\mathbf{n}_k\rangle_B \qquad (k = 1, 2, 3, 4),$$
where $c_{\pm} := \frac{\sqrt{3} \pm 1}{2\sqrt{2}}$, $|+\mathbf{n}_k\rangle$ is the $+1$ eigenstate of $\mathbf{n}_k \cdot \boldsymbol{\sigma}$, and $|-\mathbf{n}_k\rangle := i\sigma_y |+\mathbf{n}_k\rangle^*$.

**Main Theorem.** *The exact deterministic LOCC entanglement cost — and, more strongly, the exact deterministic separable (SEP) entanglement cost — of implementing the two-qubit elegant joint measurement over all finite-dimensional pure bipartite resource states $|\tau\rangle_{R_A R_B} \in \mathbb{C}^{D_A}_{R_A} \otimes \mathbb{C}^{D_B}_{R_B}$ (of arbitrary finite Schmidt rank $D \ge 1$) is exactly $1$ ebit:*
$$E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM}) = E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) = 1 \text{ ebit}.$$
*Moreover, every pure resource state $|\tau\rangle_{R_A R_B}$ enabling an exact deterministic SEP (in particular, any finite-round LOCC or $\overline{\mathrm{LOCC}}$) realization of EJM satisfies*
$$S\!\left(\operatorname{Tr}_{R_B} |\tau\rangle\langle\tau|\right) \ge 1 \text{ ebit},$$
*with equality if and only if $|\tau\rangle_{R_A R_B}$ has Schmidt rank $D = 2$ and Schmidt eigenvalues $(\frac{1}{2}, \frac{1}{2})$ (i.e., is locally unitarily equivalent to a two-qubit maximally entangled Bell state). In particular, no higher-Schmidt-rank ($D \ge 3$) pure state can even match $1$ ebit: every exact deterministic SEP/LOCC implementation using a resource of Schmidt rank $D \ge 3$ requires strictly more than $1$ ebit.*

Along the way, we also establish a universal analytical upper bound for **PPT** measurements valid for arbitrary finite $D \ge 1$:
$$E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) \ge \log_2 3 - \frac{2}{3} \approx 0.91829583 \text{ ebits},$$
and certify that a two-qubit resource with $\lambda = (0.65, 0.35)$ ($S \approx 0.9341 < 1$ ebit) enables exact deterministic PPT implementation, proving a strict separation $E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) < 1 = E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) = E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM})$.

---

## 1. Preliminaries and Reductions

### 1.1 Equivalence with Separable State Discrimination

Since Alice and Bob may apply local unitaries on $R_A$ and $R_B$ without changing LOCC/SEP/PPT feasibility or entanglement entropy, we write the Schmidt decomposition of an arbitrary finite-dimensional pure resource state $|\tau\rangle_{R_A R_B}$ (discarding zero Schmidt coefficients) as
$$|\tau\rangle = \sum_{j=1}^D \sqrt{\lambda_j} \, |j\rangle_{R_A} \otimes |j\rangle_{R_B}, \qquad \lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_D > 0, \qquad \sum_{j=1}^D \lambda_j = 1.$$
Any finite-round deterministic LOCC protocol on $(A R_A):(B R_B)$ (even allowing arbitrary finite-dimensional local ancillas, shared randomness, or limits in $\overline{\mathrm{LOCC}}$) induces a four-outcome **separable POVM** $\{M_k\}_{k=1}^4$ on $\mathcal{H}_{A R_A} \otimes \mathcal{H}_{B R_B} \cong \mathbb{C}^{2D} \otimes \mathbb{C}^{2D}$, meaning:
1. $M_k \in \mathrm{SEP}(A R_A : B R_B)$, i.e., $M_k = \sum_\alpha A_{k,\alpha} \otimes B_{k,\alpha}$ with $A_{k,\alpha} \succeq 0$ on $A R_A$ and $B_{k,\alpha} \succeq 0$ on $B R_B$;
2. $\sum_{k=1}^4 M_k = I_{2D} \otimes I_{2D} = I_{4D^2}$;
3. $\operatorname{Tr}\!\big[M_k (\rho_{AB} \otimes |\tau\rangle\langle\tau|)\big] = \langle \Phi_k | \rho_{AB} | \Phi_k \rangle$ for every input density matrix $\rho_{AB}$ and every $k \in \{1, 2, 3, 4\}$.

Setting $\rho_{AB} = |\Phi_k\rangle\langle\Phi_k|$ yields $\langle \Phi_k, \tau | M_k | \Phi_k, \tau \rangle = 1$ for all $k \in \{1, 2, 3, 4\}$. Since $0 \preceq M_k \preceq I_{4D^2}$, this implies $(I_{4D^2} - M_k)|\Phi_k, \tau\rangle = 0$ and $M_k |\Phi_j, \tau\rangle = \delta_{jk} |\Phi_j, \tau\rangle$. Conversely, if a POVM $\{M_k\}_{k=1}^4$ satisfies $\langle \Phi_j, \tau | M_k | \Phi_j, \tau \rangle = \delta_{jk}$, then $P_k := \langle \tau | M_k | \tau \rangle \succeq 0$ satisfies $P_k |\Phi_j\rangle = 0$ for $j \ne k$ and $\langle \Phi_k | P_k | \Phi_k \rangle = 1$, forcing $P_k = |\Phi_k\rangle\langle\Phi_k|$.

For $\mathcal{C} \in \{\mathrm{PPT}, \mathrm{SEP}\}$, define the optimal average discrimination probability
$$P_{\mathcal{C}}(\mathrm{EJM}, |\tau\rangle) := \sup \left\{ \frac{1}{4}\sum_{k=1}^4 \langle \Phi_k, \tau | M_k | \Phi_k, \tau \rangle : M_k \in \mathcal{C}(A R_A : B R_B), \; \sum_{k=1}^4 M_k = I_{4D^2} \right\}.$$
Every exact deterministic LOCC (or SEP) realization of EJM with $|\tau\rangle$ therefore satisfies
$$P_{\mathrm{PPT}}(\mathrm{EJM}, |\tau\rangle) = P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau\rangle) = 1.$$
Since teleporting qubit $A$ to Bob using a single maximally entangled pair $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|11\rangle + |22\rangle)$ followed by a local EJM on Bob's lab implements EJM deterministically, we immediately have $E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) \le E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM}) \le 1$ ebit.

### 1.2 $\mathrm{SU}(2)$ Local Unitary Equivalence of the Four EJM States

**Lemma 1.** *Let $|\Phi_0\rangle := c_+ |01\rangle + c_- |10\rangle = \frac{1}{2}|\psi^-\rangle + \frac{\sqrt{3}}{2}|\psi^+\rangle \in \mathbb{C}^2_A \otimes \mathbb{C}^2_B$, where $|\psi^\pm\rangle := \frac{1}{\sqrt{2}}(|01\rangle \pm |10\rangle)$. For every $k \in \{1, 2, 3, 4\}$, there exists $U_k \in \mathrm{SU}(2)$ such that*
$$(U_k \otimes U_k) |\Phi_k\rangle = -|\Phi_0\rangle, \qquad \text{hence} \qquad (U_k \otimes U_k) |\Phi_k\rangle\langle\Phi_k| (U_k^\dagger \otimes U_k^\dagger) = |\Phi_0\rangle\langle\Phi_0|.$$
*Moreover, the singlet projector $P_{\mathrm{sing}} := |\psi^-\rangle\langle\psi^-|$ and triplet projector $P_{\mathrm{trip}} := I_4 - P_{\mathrm{sing}}$ are invariant under $U \otimes U$ for every $U \in \mathrm{SU}(2)$.*

*Proof.* Every $U \in \mathrm{SU}(2)$ satisfies $U (i\sigma_y) = (i\sigma_y) U^*$. Choose $U_k \in \mathrm{SU}(2)$ such that $U_k |+\mathbf{n}_k\rangle = |0\rangle$ (explicitly, the rows of $U_k$ are $\langle +\mathbf{n}_k|$ and $-\langle -\mathbf{n}_k|$). Then
$$U_k |-\mathbf{n}_k\rangle = U_k (i\sigma_y) |+\mathbf{n}_k\rangle^* = (i\sigma_y)(U_k |+\mathbf{n}_k\rangle)^* = (i\sigma_y)|0\rangle^* = -|1\rangle.$$
Hence $(U_k \otimes U_k)|\Phi_k\rangle = -c_+ |01\rangle - c_- |10\rangle = -|\Phi_0\rangle$. Since $c_+ + c_- = \sqrt{\frac{3}{2}}$ and $c_+ - c_- = \frac{1}{\sqrt{2}}$, we have $|\Phi_0\rangle = \frac{1}{2}|\psi^-\rangle + \frac{\sqrt{3}}{2}|\psi^+\rangle$. Finally, $(U \otimes U)|\psi^-\rangle = \det(U)|\psi^-\rangle = |\psi^-\rangle$ for all $U \in \mathrm{SU}(2)$, leaving $P_{\mathrm{sing}}$ and $P_{\mathrm{trip}}$ invariant. $\square$

---

## 2. Theorem 1: Universal Closed-Form PPT Bound for Arbitrary $D \ge 1$

**Theorem 1.** *For any finite Schmidt rank $D \ge 1$ and any pure resource state $|\tau\rangle = \sum_{j=1}^D \sqrt{\lambda_j}|jj\rangle$ with largest Schmidt eigenvalue $x := \lambda_1 \in [\frac{2}{3}, 1]$,*
$$P_{\mathrm{PPT}}(\mathrm{EJM}, |\tau\rangle) \le \frac{1}{16}\Big(1 + \sqrt{3}\big(\sqrt{2x} + \sqrt{1 - x}\big)\Big)^2.$$
*In particular, for every $x \in (\frac{2}{3}, 1]$, $P_{\mathrm{PPT}}(\mathrm{EJM}, |\tau\rangle) < 1$ strictly. Consequently, every exact deterministic PPT (hence SEP or LOCC) realization of EJM for arbitrary finite $D \ge 1$ satisfies $\lambda_1 \le \frac{2}{3}$, and therefore*
$$E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) \ge h_2\!\left(\frac{2}{3}\right) = \log_2 3 - \frac{2}{3} \approx 0.9182958341 \text{ ebits}.$$

*Proof.* First observe that $f(x) := \sqrt{2x} + \sqrt{1-x}$ has derivative $f'(x) = \frac{\sqrt{2(1-x)} - \sqrt{x}}{2\sqrt{2x(1-x)}} < 0$ on $(\frac{2}{3}, 1)$, so $f(x) < f(\frac{2}{3}) = \sqrt{3}$ for all $x \in (\frac{2}{3}, 1]$, making $\frac{1}{16}(1 + \sqrt{3}f(x))^2 < \frac{(1+3)^2}{16} = 1$. At $x = \frac{2}{3}$ the upper bound equals $1$ trivially. Thus it suffices to establish the stated upper bound for $x \in (\frac{2}{3}, 1]$.

We construct an explicit dual certificate $(Y, B_0)$ on $\mathcal{H}_{AB} \otimes \mathcal{H}_{R_A R_B}$ with $Y = P_{\mathrm{sing}} \otimes M_S + P_{\mathrm{trip}} \otimes M_T$ and $B_0 \succeq 0$ such that
$$Y - |\Phi_0\rangle\langle\Phi_0| \otimes |\tau\rangle\langle\tau| - B_0^{T_{B R_B}} \succeq 0 \qquad \text{and} \qquad \frac{1}{4}\operatorname{Tr}(Y) = \frac{1}{16}\big(1 + \sqrt{3}f(x)\big)^2.$$
Given such $(Y, B_0)$, for each $k \in \{1, 2, 3, 4\}$ let $U_k \in \mathrm{SU}(2)$ be as in Lemma 1 and define $B_k := (U_k^\dagger \otimes I_{R_A} \otimes U_k^T \otimes I_{R_B}) B_0 (U_k \otimes I_{R_A} \otimes U_k^* \otimes I_{R_B}) \succeq 0$. Because partial transposition on $B$ satisfies $(U_k^\dagger \otimes U_k^\dagger) X^{T_B} (U_k \otimes U_k) = ((U_k^\dagger \otimes U_k^T) X (U_k \otimes U_k^*))^{T_B}$, conjugating $Y - |\Phi_0, \tau\rangle\langle\Phi_0, \tau| - B_0^{T_{B R_B}} \succeq 0$ by $(U_k^\dagger \otimes I_{R_A}) \otimes (U_k^\dagger \otimes I_{R_B})$ and using $(U_k^\dagger \otimes U_k^\dagger) Y (U_k \otimes U_k) = Y$ gives
$$Y - |\Phi_k, \tau\rangle\langle\Phi_k, \tau| - B_k^{T_{B R_B}} \succeq 0 \qquad \forall k \in \{1, 2, 3, 4\}.$$
Therefore, for any PPT POVM $\{M_k\}_{k=1}^4$ ($M_k \succeq 0$, $M_k^{T_{B R_B}} \succeq 0$, $\sum_{k=1}^4 M_k = I_{4D^2}$),
$$\frac{1}{4}\sum_{k=1}^4 \langle \Phi_k, \tau | M_k | \Phi_k, \tau \rangle \le \frac{1}{4}\sum_{k=1}^4 \operatorname{Tr}(M_k Y) - \frac{1}{4}\sum_{k=1}^4 \underbrace{\operatorname{Tr}\!\big(M_k^{T_{B R_B}} B_k\big)}_{\ge \, 0} \le \frac{1}{4}\operatorname{Tr}\!\left(\left(\sum_{k=1}^4 M_k\right) Y\right) = \frac{1}{4}\operatorname{Tr}(Y).$$

To construct $(Y, B_0)$ explicitly, define the unit vector $|e_0\rangle := |11\rangle \in \mathcal{H}_{R_A R_B}$ and the Bell state $|\phi^-\rangle := \frac{1}{\sqrt{2}}(|00\rangle - |11\rangle) \in \mathcal{H}_{AB}$. Direct computation in the Bell basis $\{|\psi^-\rangle, |\psi^+\rangle, |\phi^+\rangle, |\phi^-\rangle\}$ gives
$$|\phi^-\rangle\langle\phi^-|^{T_B} = \frac{1}{2}\Big(|\psi^-\rangle\langle\psi^-| - |\psi^+\rangle\langle\psi^+| + |\phi^+\rangle\langle\phi^+| + |\phi^-\rangle\langle\phi^-|\Big).$$
Because $|e_0\rangle\langle e_0| = |11\rangle\langle 11|$ is invariant under $T_{R_B}$, setting
$$B_0 := g \, |\phi^-\rangle\langle\phi^-|_{AB} \otimes |e_0\rangle\langle e_0|_{R_A R_B} \succeq 0 \qquad (g > 0)$$
yields
$$B_0^{T_{B R_B}} = \frac{g}{2}\Big(|\psi^-\rangle\langle\psi^-| - |\psi^+\rangle\langle\psi^+| + |\phi^+\rangle\langle\phi^+| + |\phi^-\rangle\langle\phi^-|\Big) \otimes |e_0\rangle\langle e_0|.$$
In the Bell basis of $\mathcal{H}_{AB}$, the operator $Y - |\Phi_0, \tau\rangle\langle\Phi_0, \tau| - B_0^{T_{B R_B}}$ decomposes into three orthogonal blocks:
- On $|\phi^+\rangle$ and $|\phi^-\rangle$ (each 1D on $AB$): $M_T - \frac{g}{2}|e_0\rangle\langle e_0|$.
- On $\operatorname{span}\{|\psi^-\rangle, |\psi^+\rangle\}$ (2D on $AB$):
  $$\begin{pmatrix} M_S - \frac{g}{2}|e_0\rangle\langle e_0| & 0 \\ 0 & M_T + \frac{g}{2}|e_0\rangle\langle e_0| \end{pmatrix} - \begin{pmatrix} \frac{1}{2}|\tau\rangle \\ \frac{\sqrt{3}}{2}|\tau\rangle \end{pmatrix} \begin{pmatrix} \frac{1}{2}\langle\tau| & \frac{\sqrt{3}}{2}\langle\tau| \end{pmatrix}.$$

Let $A_S := M_S - \frac{g}{2}|e_0\rangle\langle e_0|$ and $A_T := M_T + \frac{g}{2}|e_0\rangle\langle e_0|$. Then $\operatorname{Tr}(M_S) + 3\operatorname{Tr}(M_T) = \operatorname{Tr}(A_S) + 3\operatorname{Tr}(A_T) - g$, and the block-PSD conditions become:
$$(i)\; A_T \succeq g |e_0\rangle\langle e_0|, \qquad (ii)\; \begin{pmatrix} A_S & 0 \\ 0 & A_T \end{pmatrix} \succeq \begin{pmatrix} \frac{1}{2}|\tau\rangle \\ \frac{\sqrt{3}}{2}|\tau\rangle \end{pmatrix}\begin{pmatrix} \frac{1}{2}\langle\tau| & \frac{\sqrt{3}}{2}\langle\tau| \end{pmatrix}.$$
Choose $s := \frac{1}{1 + \sqrt{3}f(x)} \in (0, 1)$ and $A_S := \frac{1}{4s}|\tau\rangle\langle\tau|$. Then
$$\begin{pmatrix} A_S & 0 \\ 0 & A_T \end{pmatrix} - \begin{pmatrix} \frac{1}{2}|\tau\rangle \\ \frac{\sqrt{3}}{2}|\tau\rangle \end{pmatrix}\begin{pmatrix} \frac{1}{2}\langle\tau| & \frac{\sqrt{3}}{2}\langle\tau| \end{pmatrix} = \left|\chi\right\rangle\left\langle\chi\right| + \begin{pmatrix} 0 & 0 \\ 0 & A_T - \frac{3}{4(1-s)}|\tau\rangle\langle\tau| \end{pmatrix},$$
where $|\chi\rangle := \sqrt{\frac{1-s}{4s}}|\psi^-\rangle|\tau\rangle - \sqrt{\frac{3s}{4(1-s)}}|\psi^+\rangle|\tau\rangle$. Hence $(ii)$ reduces to $A_T \succeq \frac{3}{4(1-s)}|\tau\rangle\langle\tau|$.

- **Subcase $x \in (\frac{2}{3}, 1)$:** Define the unit vector $|e_1\rangle := \frac{1}{\sqrt{1-x}}\sum_{j=2}^D \sqrt{\lambda_j}|jj\rangle \perp |e_0\rangle$, so $|\tau\rangle = \sqrt{x}|e_0\rangle + \sqrt{1-x}|e_1\rangle$. Set
  $$t := \sqrt{x} - \sqrt{2(1-x)} > 0, \qquad |u\rangle := |\tau\rangle - t |e_0\rangle = \sqrt{2(1-x)}|e_0\rangle + \sqrt{1-x}|e_1\rangle,$$
  so $\|u\| = \sqrt{3(1-x)} > 0$ and $\sqrt{2}t + \sqrt{3}\|u\| = \sqrt{2x} + \sqrt{1-x} = f(x)$. Set
  $$g := \frac{3 f(x) t}{4(1-s)\sqrt{2}} > 0, \qquad r := \frac{3 f(x)}{4(1-s)\sqrt{3}\|u\|} > 0, \qquad A_T := g |e_0\rangle\langle e_0| + r |u\rangle\langle u|.$$
  Then $A_T - g|e_0\rangle\langle e_0| = r|u\rangle\langle u| \succeq 0$, establishing $(i)$. On the 2D subspace $\mathcal{V} = \operatorname{span}\{|e_0\rangle, |e_1\rangle\}$, the vectors $|e_0\rangle$ and $|u\rangle$ form a basis ($W = [|e_0\rangle, |u\rangle]$ is invertible), $A_T|_{\mathcal{V}} = W \operatorname{diag}(g, r) W^\dagger \succ 0$, and $|\tau\rangle = W (t, 1)^T$, so
  $$\langle \tau | (A_T|_{\mathcal{V}})^{-1} | \tau \rangle = \frac{t^2}{g} + \frac{1}{r} = \frac{4(1-s)}{3 f(x)}\big(\sqrt{2}t + \sqrt{3}\|u\|\big) = \frac{4(1-s)}{3}.$$
  Hence $A_T \succeq \frac{3}{4(1-s)}|\tau\rangle\langle\tau|$, establishing $(ii)$. (On $\mathcal{V}^\perp$, all operators vanish identically.) Finally,
  $$\frac{1}{4}\operatorname{Tr}(Y) = \frac{1}{4}\left(\frac{1}{4s} + 2g + 3r\|u\|^2\right) = \frac{1}{4}\left(\frac{1}{4s} + \frac{3 f(x)^2}{4(1-s)}\right) = \frac{\big(1 + \sqrt{3}f(x)\big)^2}{16}.$$

- **Subcase $x = 1$:** Here $|\tau\rangle = |e_0\rangle$, $f(1) = \sqrt{2}$, $s = \frac{1}{1+\sqrt{6}}$. Set $g := \frac{3}{4(1-s)}$ and $A_T := g |e_0\rangle\langle e_0| = \frac{3}{4(1-s)}|\tau\rangle\langle\tau|$, so $(i)$ and $(ii)$ hold with equality, and $\frac{1}{4}\operatorname{Tr}(Y) = \frac{1}{4}\big(\frac{1}{4s} + 2g\big) = \frac{(1+\sqrt{6})^2}{16} = \frac{7+2\sqrt{6}}{16} < 1$.

Finally, if $\lambda_1 \le \frac{2}{3}$, then either $\lambda_1 \le \frac{1}{2}$ (giving $S(\tau) = \sum_{j=1}^D \lambda_j \log_2(1/\lambda_j) \ge 1 > h_2(\frac{2}{3})$) or $\lambda_1 \in (\frac{1}{2}, \frac{2}{3}]$, in which case grouping $\lambda_2, \dots, \lambda_D$ into $1 - \lambda_1$ gives $S(\tau) \ge h_2(\lambda_1) \ge h_2(\frac{2}{3}) = \log_2 3 - \frac{2}{3}$. $\square$

---

## 3. Theorem 2: Closed-Form Block-Positive Witness and Universal SEP Bound

**Theorem 2.** *For every finite Schmidt rank $D \ge 1$ and every pure resource state $|\tau\rangle = \sum_{j=1}^D \sqrt{\lambda_j}|jj\rangle$ ($\lambda_j \ge 0$, $\sum_{j=1}^D \lambda_j = 1$),*
$$P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau\rangle) \le \frac{2 + \left(\sum_{j=1}^D \sqrt{\lambda_j}\right)^2}{4}.$$
*In particular, for every two-qubit pure resource state $|\tau_0\rangle = \sqrt{p}|11\rangle + \sqrt{1-p}|22\rangle$ ($p \in [0, 1]$),*
$$P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau_0\rangle) \le \frac{3 + 2\sqrt{p(1-p)}}{4}.$$

*Proof.* Define the positive diagonal operator on $\mathcal{H}_{R_A} \otimes \mathcal{H}_{R_B}$:
$$K_\tau := \sum_{i, j = 1}^D \sqrt{\lambda_i \lambda_j} \, |ij\rangle\langle ij| = \left(\sum_{i=1}^D \sqrt{\lambda_i}|i\rangle\langle i|\right)_{R_A} \otimes \left(\sum_{j=1}^D \sqrt{\lambda_j}|j\rangle\langle j|\right)_{R_B},$$
and define the Hermitian operator on $\mathcal{H}_{AB} \otimes \mathcal{H}_{R_A R_B}$:
$$Y_{\mathrm{magic}}(\tau) := P_{\mathrm{sing}}^{(AB)} \otimes K_\tau + \frac{1}{2} I_4^{(AB)} \otimes |\tau\rangle\langle\tau|.$$
Its normalized trace is
$$\frac{1}{4}\operatorname{Tr}\!\big(Y_{\mathrm{magic}}(\tau)\big) = \frac{1}{4}\left(1 \cdot \left(\sum_{j=1}^D \sqrt{\lambda_j}\right)^2 + \frac{1}{2} \cdot 4 \cdot 1\right) = \frac{2 + \left(\sum_{j=1}^D \sqrt{\lambda_j}\right)^2}{4}.$$
For $D = 2$ with $(\lambda_1, \lambda_2) = (p, 1-p)$, this equals $\frac{2 + (\sqrt{p}+\sqrt{1-p})^2}{4} = \frac{3 + 2\sqrt{p(1-p)}}{4}$.

By Lemma 1, $Y_{\mathrm{magic}}(\tau)$ is invariant under $(U_k \otimes I_{R_A}) \otimes (U_k \otimes I_{R_B})$ for every $k \in \{1, 2, 3, 4\}$. Since local unitaries preserve block-positivity across $(A R_A):(B R_B)$, proving that
$$W_0 := Y_{\mathrm{magic}}(\tau) - |\Phi_0\rangle\langle\Phi_0| \otimes |\tau\rangle\langle\tau|$$
is block-positive immediately implies that $W_k := Y_{\mathrm{magic}}(\tau) - |\Phi_k\rangle\langle\Phi_k| \otimes |\tau\rangle\langle\tau|$ is block-positive for all $k = 1, 2, 3, 4$. Then, for any separable POVM $\{M_k\}_{k=1}^4$ ($\sum_{k=1}^4 M_k = I_{4D^2}$, $M_k \in \mathrm{SEP}$), $\operatorname{Tr}(M_k W_k) \ge 0$ for each $k$, and summing over $k = 1, \dots, 4$ gives
$$\frac{1}{4}\sum_{k=1}^4 \langle \Phi_k, \tau | M_k | \Phi_k, \tau \rangle \le \frac{1}{4}\sum_{k=1}^4 \operatorname{Tr}\!\big(M_k Y_{\mathrm{magic}}(\tau)\big) = \frac{1}{4}\operatorname{Tr}\!\big(Y_{\mathrm{magic}}(\tau)\big).$$

It remains to prove $\langle a, b | W_0 | a, b \rangle \ge 0$ for every product vector $|a\rangle \otimes |b\rangle \in (\mathbb{C}^2_A \otimes \mathbb{C}^D_{R_A}) \otimes (\mathbb{C}^2_B \otimes \mathbb{C}^D_{R_B})$. Expand
$$|a\rangle = \sum_{j=1}^D \big(a_{0,j}|0\rangle_A + a_{1,j}|1\rangle_A\big) |j\rangle_{R_A}, \qquad |b\rangle = \sum_{j=1}^D \big(b_{0,j}|0\rangle_B + b_{1,j}|1\rangle_B\big) |j\rangle_{R_B},$$
and define the four vectors $x_0, x_1, z_0, z_1 \in \mathbb{C}^D$ with entries
$$(x_p)_j := \lambda_j^{1/4} a_{p, j}, \qquad (z_q)_j := \lambda_j^{1/4} b_{q, j}^* \qquad (p, q \in \{0, 1\}, \; j = 1, \dots, D).$$
Note that this requires no division by $\lambda_j$ and holds even if some $\lambda_j = 0$. Define the four scalars $m_{pq} := \langle z_q | x_p \rangle = \sum_{j=1}^D \sqrt{\lambda_j} a_{p,j} b_{q,j}$. We evaluate the two terms of $\langle a, b | W_0 | a, b \rangle$:

1. For the singlet term,
   $$\langle a, b | \big(P_{\mathrm{sing}} \otimes K_\tau\big) | a, b \rangle = \frac{1}{2}\sum_{i,j=1}^D \big|(x_0)_i (z_1)_j^* - (x_1)_i (z_0)_j^*\big|^2$$
   $$= \frac{1}{2}\Big(\|x_0\|^2 \|z_1\|^2 + \|x_1\|^2 \|z_0\|^2 - 2\operatorname{Re}\big(\langle x_0 | x_1 \rangle \langle z_0 | z_1 \rangle\big)\Big) = \frac{1}{2}\big\| |x_0\rangle\langle z_1| - |x_1\rangle\langle z_0| \big\|_F^2.$$
2. For the $|\tau\rangle\langle\tau|$ term, $\langle \tau | (|a\rangle \otimes |b\rangle) = \sum_{p,q \in \{0,1\}} m_{pq} |pq\rangle_{AB}$, so
   $$\langle a, b | \left[\left(\frac{1}{2} I_4 - |\Phi_0\rangle\langle\Phi_0|\right) \otimes |\tau\rangle\langle\tau|\right] | a, b \rangle = \frac{1}{2}\big(|m_{00}|^2 + |m_{01}|^2 + |m_{10}|^2 + |m_{11}|^2\big) - |c_+ m_{01} + c_- m_{10}|^2.$$

Hence $\langle a, b | W_0 | a, b \rangle = F(x_0, x_1, z_0, z_1)$, where
$$F(x_0, x_1, z_0, z_1) := \frac{1}{2}\big\| |x_0\rangle\langle z_1| - |x_1\rangle\langle z_0| \big\|_F^2 + \frac{1}{2}\sum_{p,q=0}^1 |\langle z_q | x_p \rangle|^2 - \big|c_+ \langle z_1 | x_0 \rangle + c_- \langle z_0 | x_1 \rangle\big|^2.$$

**Step 1 (Reduction from $\mathbb{C}^D$ to $\mathbb{C}^2$).** Let $V := \operatorname{span}\{z_0, z_1\} \subseteq \mathbb{C}^D$ (so $\dim V \le 2$), and decompose $x_p = x_p^{\parallel} + x_p^{\perp}$ with $x_p^{\parallel} \in V$ and $x_p^{\perp} \in V^\perp$. Then $\langle z_q | x_p \rangle = \langle z_q | x_p^\parallel \rangle$, while orthogonality $x_p^\parallel \perp x_q^\perp$ splits the Frobenius-norm term additively:
$$\big\| |x_0\rangle\langle z_1| - |x_1\rangle\langle z_0| \big\|_F^2 = \big\| |x_0^\parallel\rangle\langle z_1| - |x_1^\parallel\rangle\langle z_0| \big\|_F^2 + \big\| |x_0^\perp\rangle\langle z_1| - |x_1^\perp\rangle\langle z_0| \big\|_F^2.$$
Thus $F(x_0, x_1, z_0, z_1) \ge F(x_0^\parallel, x_1^\parallel, z_0, z_1)$, reducing the problem to $x_0, x_1, z_0, z_1 \in \mathbb{C}^2$.

**Step 2 (Exact Phase and Unitary Reduction).** Applying a common unitary $U \in \mathrm{U}(2)$ to $(x_0, x_1, z_0, z_1)$ leaves $F$ invariant, so we may choose an orthonormal basis of $\mathbb{C}^2$ in which $z_0 = (a, 0)^T$ and $z_1 = (b e^{i\phi}, c)^T$ with $a, b, c \in \mathbb{R}_{\ge 0}$ and $\phi \in \mathbb{R}$. Next, the phase transformation $(x_0, x_1, z_0, z_1) \mapsto (e^{-i\phi} x_0, x_1, z_0, e^{-i\phi} z_1)$ leaves $\|x_p\|, \|z_q\|$, $|\langle z_q | x_p \rangle|$, $\langle x_0 | x_1 \rangle \langle z_0 | z_1 \rangle$, $\langle z_1 | x_0 \rangle$, and $\langle z_0 | x_1 \rangle$ all strictly invariant, bringing $z_1$ to $(b, c e^{-i\phi})^T$. Finally, applying $\operatorname{diag}(1, e^{i\phi}) \in \mathrm{U}(2)$ to all four vectors yields $z_0 = (a, 0)^T$ and $z_1 = (b, c)^T$ with $a, b, c \in \mathbb{R}_{\ge 0}$.

**Step 3 (Exact $4 \times 4$ Positive Semidefiniteness).** Writing $x_0 = (X_{01}, X_{02})^T$, $x_1 = (X_{11}, X_{12})^T$, and $X := (X_{01}, X_{02}, X_{11}, X_{12})^T \in \mathbb{C}^4$, direct algebraic expansion (using $c_\pm^2 = \frac{2 \pm \sqrt{3}}{4}$ and $c_+ c_- = \frac{1}{4}$) gives $F(x_0, x_1, z_0, z_1) = X^\dagger Q(a, b, c) X$, where $Q(a, b, c)$ is the real symmetric $4 \times 4$ matrix
$$Q(a, b, c) = \begin{pmatrix}
\frac{2a^2 + (2-\sqrt{3})b^2 + 2c^2}{4} & -\frac{\sqrt{3}bc}{4} & -\frac{3ab}{4} & 0 \\[4pt]
-\frac{\sqrt{3}bc}{4} & \frac{2b^2 + (2-\sqrt{3})c^2}{4} & -\frac{ac}{4} & -\frac{ab}{2} \\[4pt]
-\frac{3ab}{4} & -\frac{ac}{4} & \frac{(2+\sqrt{3})a^2 + 2b^2}{4} & \frac{bc}{2} \\[4pt]
0 & -\frac{ab}{2} & \frac{bc}{2} & \frac{a^2 + c^2}{2}
\end{pmatrix}.$$
Permuting rows and columns into the order $(4, 1, 2, 3)$ (0-indexed: $(3, 0, 1, 2)$), the leading principal minors of the permuted matrix $Q_{\mathrm{perm}}$ are exact polynomials:
$$\Delta_1 = \frac{a^2 + c^2}{2}, \qquad \Delta_2 = \frac{(a^2 + c^2)\big(2a^2 + (2-\sqrt{3})b^2 + 2c^2\big)}{8},$$
$$\Delta_3 = \frac{2 - \sqrt{3}}{16} \, c^2 \, (a^2 + b^2 + c^2)^2, \qquad \Delta_4 = \det Q(a, b, c) = 0.$$
For every $a, b \in \mathbb{R}$ and $c > 0$, all three leading minors $\Delta_1, \Delta_2, \Delta_3$ are strictly positive (since $2 - \sqrt{3} > 0$). By Sylvester's criterion, the leading $3 \times 3$ principal submatrix is strictly positive definite, so by Cauchy's eigenvalue interlacing theorem $Q(a, b, c)$ has at least three strictly positive eigenvalues. Since $\det Q(a, b, c) = 0$, the fourth eigenvalue is identically $0$, whence $Q(a, b, c) \succeq 0$ for all $a, b \in \mathbb{R}$ and $c > 0$. By continuity of eigenvalues as $c \to 0^+$, $Q(a, b, c) \succeq 0$ for all $a, b, c \in \mathbb{R}_{\ge 0}$. Therefore $F(x_0, x_1, z_0, z_1) \ge 0$, proving that $W_0$ is block-positive and completing the proof of Theorem 2. $\square$

*(Remark: Theorem 2 alone already gives an elementary, algebraic-geometry-free proof that $D = 2$ requires $1$ ebit, since for $D = 2$, $1 = P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau_0\rangle) \le \frac{3 + 2\sqrt{p(1-p)}}{4}$ forces $2\sqrt{p(1-p)} = 1$, i.e., $p = \frac{1}{2}$.)*

---

## 4. Theorem 3: Exact Tail-Truncation Lemma

**Theorem 3.** *Let $|\tau\rangle = \sum_{j=1}^D \sqrt{\lambda_j}|jj\rangle$ ($D \ge 2$, $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_D > 0$, $\sum_{j=1}^D \lambda_j = 1$) enable an exact deterministic SEP implementation of EJM. Define the tail weight $\epsilon := \sum_{j=3}^D \lambda_j = 1 - \lambda_1 - \lambda_2$ (with $\epsilon = 0$ if $D = 2$) and the normalized two-qubit truncation*
$$|\tau_0\rangle := \sqrt{\frac{\lambda_1}{1 - \epsilon}} \, |11\rangle + \sqrt{\frac{\lambda_2}{1 - \epsilon}} \, |22\rangle \in \mathbb{C}^2_{R_A} \otimes \mathbb{C}^2_{R_B}.$$
*Then:*
$$1 - P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau_0\rangle) \le \frac{\epsilon}{1 - \epsilon}, \qquad \text{and consequently} \qquad \epsilon \ge \frac{(\sqrt{\lambda_1} - \sqrt{\lambda_2})^2}{4}.$$

*Proof.* Let $\{M_k\}_{k=1}^4$ be a separable POVM on $(A R_A):(B R_B)$ with $\sum_{k=1}^4 M_k = I_{4D^2}$ and $\langle \Phi_k, \tau | M_k | \Phi_k, \tau \rangle = 1$ for all $k \in \{1, 2, 3, 4\}$. If $\epsilon = 0$ (i.e., $D = 2$), then $|\tau_0\rangle = |\tau\rangle$ and $P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau_0\rangle) = 1$, so the first inequality holds trivially.

Suppose $\epsilon > 0$. Define the local orthogonal projectors $\Pi_{R_A}^{(2)} := |1\rangle\langle 1| + |2\rangle\langle 2|$ on $\mathcal{H}_{R_A}$ and $\Pi_{R_B}^{(2)} := |1\rangle\langle 1| + |2\rangle\langle 2|$ on $\mathcal{H}_{R_B}$, and set $\Pi_2 := (I_A \otimes \Pi_{R_A}^{(2)}) \otimes (I_B \otimes \Pi_{R_B}^{(2)})$. The compressed operators $\widetilde{M}_k := \Pi_2 M_k \Pi_2$ ($k = 1, 2, 3, 4$) form a valid separable POVM on the two-qubit-assisted space $\mathcal{H}_2 := (\mathbb{C}^2_A \otimes \mathbb{C}^2_{R_A}) \otimes (\mathbb{C}^2_B \otimes \mathbb{C}^2_{R_B})$, because local compression preserves separability and $\sum_{k=1}^4 \widetilde{M}_k = \Pi_2 I_{4D^2} \Pi_2 = I_{\mathcal{H}_2}$.

Define the normalized tail state $|\tau_\perp\rangle := \frac{1}{\sqrt{\epsilon}} \sum_{j=3}^D \sqrt{\lambda_j} |jj\rangle$, so $|\tau\rangle = \sqrt{1 - \epsilon}|\tau_0\rangle + \sqrt{\epsilon}|\tau_\perp\rangle$, or equivalently
$$|\tau_0\rangle = \frac{1}{\sqrt{1 - \epsilon}} |\tau\rangle - \sqrt{\frac{\epsilon}{1 - \epsilon}} |\tau_\perp\rangle.$$
For every $k \in \{1, 2, 3, 4\}$, since $0 \preceq M_k \preceq I_{4D^2}$ and $\langle \Phi_k, \tau | (I_{4D^2} - M_k) | \Phi_k, \tau \rangle = 0$, we have $(I_{4D^2} - M_k)^{1/2} |\Phi_k, \tau\rangle = 0$. Since $\Pi_2 |\Phi_k, \tau_0\rangle = |\Phi_k, \tau_0\rangle$,
$$1 - \langle \Phi_k, \tau_0 | \widetilde{M}_k | \Phi_k, \tau_0 \rangle = \langle \Phi_k, \tau_0 | (I_{4D^2} - M_k) | \Phi_k, \tau_0 \rangle = \big\|(I_{4D^2} - M_k)^{1/2} |\Phi_k, \tau_0\rangle\big\|^2$$
$$= \left\| (I_{4D^2} - M_k)^{1/2} \left(-\sqrt{\frac{\epsilon}{1 - \epsilon}} |\Phi_k, \tau_\perp\rangle\right) \right\|^2 = \frac{\epsilon}{1 - \epsilon} \langle \Phi_k, \tau_\perp | (I_{4D^2} - M_k) | \Phi_k, \tau_\perp \rangle \le \frac{\epsilon}{1 - \epsilon}.$$
Averaging over $k = 1, 2, 3, 4$ yields $1 - P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau_0\rangle) \le 1 - \frac{1}{4}\sum_{k=1}^4 \langle \Phi_k, \tau_0 | \widetilde{M}_k | \Phi_k, \tau_0 \rangle \le \frac{\epsilon}{1 - \epsilon}$.

Now apply Theorem 2 to $|\tau_0\rangle$ with $p = \frac{\lambda_1}{1 - \epsilon}$ and $1 - p = \frac{\lambda_2}{1 - \epsilon}$ (noting $\lambda_1 + \lambda_2 = 1 - \epsilon$):
$$\frac{(\sqrt{\lambda_1} - \sqrt{\lambda_2})^2}{4(1 - \epsilon)} = \frac{(1 - \epsilon) - 2\sqrt{\lambda_1 \lambda_2}}{4(1 - \epsilon)} = \frac{1 - 2\sqrt{p(1-p)}}{4} \le 1 - P_{\mathrm{SEP}}(\mathrm{EJM}, |\tau_0\rangle) \le \frac{\epsilon}{1 - \epsilon}.$$
Multiplying both sides by $4(1 - \epsilon) > 0$ yields $\epsilon \ge \frac{(\sqrt{\lambda_1} - \sqrt{\lambda_2})^2}{4}$. $\square$

---

## 5. Proof of the Main Theorem: Exact Rational Entropy Analysis

We first prove a completely self-contained one-variable entropy lemma.

**Lemma 2.** *For $r \in [\frac{2}{3}, 1)$, define $D(r) := 5r^2 - 2r + 5$ and the probability distribution*
$$x(r) := \frac{4}{D(r)}, \qquad y(r) := \frac{4r^2}{D(r)}, \qquad \epsilon(r) := \frac{(1 - r)^2}{D(r)}.$$
*Then the binary Shannon entropy $H(x(r), y(r), \epsilon(r)) := -x(r)\log_2 x(r) - y(r)\log_2 y(r) - \epsilon(r)\log_2 \epsilon(r)$ satisfies*
$$H\!\big(x(r), y(r), \epsilon(r)\big) > 1 \qquad \forall r \in \left[\frac{2}{3}, 1\right).$$

*Proof.* Define the scaled nat-entropy deficit
$$G(r) := D(r)\Big(\ln 2 \cdot \big(H(x(r), y(r), \epsilon(r)) - 1\big)\Big)$$
$$= D(r)\ln\!\left(\frac{D(r)}{2}\right) - 4(1 + r^2)\ln 4 - 8r^2 \ln r - 2(1 - r)^2 \ln(1 - r).$$
Since $D(r) = 5(r - \frac{1}{5})^2 + \frac{24}{5} > 0$, it suffices to prove $G(r) > 0$ on $[\frac{2}{3}, 1)$. Differentiating three times yields the exact rational function
$$G'''(r) = \frac{16(r + 1)(25 r^2 - 58 r + 25)}{r(r - 1)(5r^2 - 2r + 5)^2}.$$
The quadratic $q(r) := 25r^2 - 58r + 25$ is convex with $q(\frac{2}{3}) = -\frac{23}{9} < 0$ and $q(1) = -8 < 0$, so $q(r) < 0$ for all $r \in [\frac{2}{3}, 1]$. Since $r - 1 < 0$ on $[\frac{2}{3}, 1)$, every factor in the numerator and denominator has a fixed sign, giving
$$G'''(r) > 0 \qquad \forall r \in \left[\frac{2}{3}, 1\right).$$
Next we evaluate $G$, $G'$, and $G''$ at the two endpoints $r = \frac{2}{3}$ and $r \to 1^-$:
- At $r \to 1^-$: $D(1) = 8$, so $\lim_{r \to 1^-} G(r) = 8\ln 4 - 8\ln 4 = 0$, $\lim_{r \to 1^-} G'(r) = 0$, and $\lim_{r \to 1^-} G''(r) = +\infty$ (from the $-4\ln(1-r)$ term in $G''(r)$).
- At $r = \frac{2}{3}$: $D(\frac{2}{3}) = \frac{53}{9}$ and $(x, y, \epsilon) = (\frac{36}{53}, \frac{16}{53}, \frac{1}{53})$. Direct substitution gives:
  - $G(\frac{2}{3}) = \frac{1}{9}\ln\!\left(\frac{53^{53}}{2^{53}\cdot 36^{36}\cdot 16^{16}}\right) > 0$, because $53^{53} > 2^{53}\cdot 36^{36}\cdot 16^{16}$ (ratio $\approx 1.3779 > 1$);
  - $G'(\frac{2}{3}) = \frac{1}{3}\ln\!\left(\frac{53^{14}}{2^{78}}\right) > 0$, because $53^{14} > 2^{78}$ (ratio $\approx 4.565 > 1$);
  - $G''(\frac{2}{3}) = -\frac{864}{53} + \ln\!\left(\frac{53^{10}}{2^{42}}\right) < 0$, because $\frac{53^{10}}{2^{42}} < 40000 < e^{11} < e^{864/53}$ (since $\frac{864}{53} > 16 > 11$).

Now apply Rolle's theorem / monotonicity three times:
1. Since $G''' > 0$ on $[\frac{2}{3}, 1)$, $G''$ is strictly increasing from $G''(\frac{2}{3}) < 0$ to $+\infty$, so $G''$ has a unique zero $r_2 \in (\frac{2}{3}, 1)$, with $G'' < 0$ on $[\frac{2}{3}, r_2)$ and $G'' > 0$ on $(r_2, 1)$.
2. Hence $G'$ is strictly decreasing on $[\frac{2}{3}, r_2]$ and strictly increasing on $[r_2, 1)$. Since $\lim_{r \to 1^-} G'(r) = 0$, we must have $G'(r) < 0$ for all $r \in [r_2, 1)$. Since $G'(\frac{2}{3}) > 0 > G'(r_2)$, $G'$ has a unique zero $r_1 \in (\frac{2}{3}, r_2)$, with $G' > 0$ on $[\frac{2}{3}, r_1)$ and $G' < 0$ on $(r_1, 1)$.
3. Hence $G$ is strictly increasing on $[\frac{2}{3}, r_1]$ and strictly decreasing on $[r_1, 1)$. Therefore, for every $r \in [\frac{2}{3}, 1)$,
   $$G(r) > \min\!\big\{G(\tfrac{2}{3}), \; \lim_{s \to 1^-} G(s)\big\} = \min\!\big\{G(\tfrac{2}{3}), \; 0\big\} = 0.$$
   (At $r = \frac{2}{3}$, $G(\frac{2}{3}) > 0$ strictly as shown above.) Thus $H(x(r), y(r), \epsilon(r)) > 1$ for all $r \in [\frac{2}{3}, 1)$. $\square$

### Proof of the Main Theorem

Suppose $|\tau\rangle = \sum_{j=1}^D \sqrt{\lambda_j}|jj\rangle$ ($\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_D > 0$, $\sum_{j=1}^D \lambda_j = 1$) enables an exact deterministic SEP (in particular, any finite-round LOCC) implementation of EJM. By Theorem 1, $x := \lambda_1 \le \frac{2}{3}$ (which immediately excludes $D = 1$, where $\lambda_1 = 1$). We partition the range $x \in (0, \frac{2}{3}]$ into three exhaustive cases:

- **Case 0 ($x \le \frac{1}{2}$):** Every Schmidt eigenvalue satisfies $\lambda_j \le \lambda_1 \le \frac{1}{2}$, so
  $$S(\tau) = \sum_{j=1}^D \lambda_j \log_2\!\left(\frac{1}{\lambda_j}\right) \ge \sum_{j=1}^D \lambda_j \log_2 2 = 1 \text{ ebit},$$
  with equality if and only if $\lambda_j = \frac{1}{2}$ for every $j \in \{1, \dots, D\}$, i.e., $D = 2$ and $(\lambda_1, \lambda_2) = (\frac{1}{2}, \frac{1}{2})$.

Now suppose $x \in (\frac{1}{2}, \frac{2}{3}]$. Let $y := \lambda_2$ and $\epsilon := \sum_{j=3}^D \lambda_j = 1 - x - y \ge 0$. We show $S(\tau) > 1$ strictly in both remaining cases.

- **Case 1 ($y \le \epsilon$):** Since $\lambda_j \le y$ for all $j \ge 2$ and $y \le \epsilon = 1 - x - y$ implies $y \le \frac{1 - x}{2}$, we have $\lambda_j \le \frac{1 - x}{2}$ for all $j \ge 2$. Therefore
  $$S(\tau) = x\log_2\!\frac{1}{x} + \sum_{j=2}^D \lambda_j \log_2\!\frac{1}{\lambda_j} \ge x\log_2\!\frac{1}{x} + (1 - x)\log_2\!\frac{2}{1 - x} = h_2(x) + (1 - x).$$
  The derivative of $h_2(x) + (1 - x)$ is $\log_2\!\left(\frac{1-x}{x}\right) - 1 < 0$ on $(\frac{1}{2}, \frac{2}{3}]$, so
  $$S(\tau) \ge h_2\!\left(\frac{2}{3}\right) + \frac{1}{3} = \log_2 3 - \frac{1}{3} > 1,$$
  since $3^3 = 27 > 16 = 2^4$.

- **Case 2 ($y > \epsilon$, equivalently $0 \le \epsilon < \frac{1 - x}{2}$):** For fixed $x \in (\frac{1}{2}, \frac{2}{3}]$, consider the two functions on $\eta \in [0, \frac{1 - x}{2}]$:
  $$g(\eta) := H(x, 1 - x - \eta, \eta), \qquad f(\eta) := 4\eta - \big(\sqrt{x} - \sqrt{1 - x - \eta}\big)^2.$$
  1. $g'(\eta) = \log_2\!\left(\frac{1 - x - \eta}{\eta}\right) > 0$ on $(0, \frac{1 - x}{2})$, so $g$ is strictly increasing on $[0, \frac{1 - x}{2}]$.
  2. $f'(\eta) = 5 - \sqrt{\frac{x}{1 - x - \eta}}$. Because $x \le \frac{2}{3}$ and $1 - x - \eta \ge \frac{1 - x}{2} \ge \frac{1}{6}$, we have $\frac{x}{1 - x - \eta} \le 4$, so $f'(\eta) \ge 3 > 0$, making $f$ strictly increasing on $[0, \frac{1 - x}{2}]$.
  3. At the endpoints, $f(0) = -(\sqrt{x} - \sqrt{1 - x})^2 < 0$ (since $x > \frac{1}{2}$), while
     $$f\!\left(\frac{1 - x}{2}\right) = \frac{3 - 5x}{2} + \sqrt{2x(1 - x)} \ge \frac{3 - 10/3}{2} + \sqrt{2 \cdot \frac{2}{3} \cdot \frac{1}{3}} = -\frac{1}{6} + \frac{2}{3} = \frac{1}{2} > 0.$$
     Hence $f$ has a unique zero $\epsilon_*(x) \in (0, \frac{1 - x}{2})$.

  By Theorem 3, $f(\epsilon) = 4\epsilon - (\sqrt{x} - \sqrt{y})^2 \ge 0 = f(\epsilon_*(x))$. Since $f$ is strictly increasing, $\epsilon \ge \epsilon_*(x)$. By the grouping property of Shannon entropy ($-\sum_{j=3}^D \lambda_j \log_2 \lambda_j \ge -\epsilon \log_2 \epsilon$) and strict monotonicity of $g$,
  $$S(\tau) \ge H(x, 1 - x - \epsilon, \epsilon) = g(\epsilon) \ge g(\epsilon_*(x)) = H\big(x, y_*(x), \epsilon_*(x)\big),$$
  where $y_*(x) := 1 - x - \epsilon_*(x) \in (0, x)$. Set $r := \sqrt{\frac{y_*(x)}{x}} \in (0, 1)$. Then $y_*(x) = r^2 x$ and $\epsilon_*(x) = \frac{(\sqrt{x}-\sqrt{y_*(x)})^2}{4} = \frac{(1-r)^2}{4} x$, so $x + y_*(x) + \epsilon_*(x) = 1$ yields
  $$x = \frac{4}{5r^2 - 2r + 5}, \qquad y_*(x) = \frac{4r^2}{5r^2 - 2r + 5}, \qquad \epsilon_*(x) = \frac{(1 - r)^2}{5r^2 - 2r + 5}.$$
  The condition $x \le \frac{2}{3}$ is equivalent to $5r^2 - 2r - 1 \ge 0$, which for $r \in (0, 1)$ gives
  $$r \ge \frac{1 + \sqrt{6}}{5} > \frac{2}{3} \qquad \text{(since } 3(1+\sqrt{6}) > 10 \iff 54 > 49\text{)}.$$
  Thus $r \in [\frac{2}{3}, 1)$, and Lemma 2 gives $S(\tau) \ge H(x(r), y(r), \epsilon(r)) > 1$ ebit strictly.

Combining Cases 0, 1, and 2 proves $S(\tau) \ge 1$ ebit for every finite $D \ge 1$, with equality if and only if $D = 2$ and $(\lambda_1, \lambda_2) = (\frac{1}{2}, \frac{1}{2})$. Together with the 1-ebit teleportation upper bound, this proves $E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM}) = E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) = 1$ ebit. $\square$

---

## 6. Remarks: Direct 1-Way LOCC Min-Entropy Bound and Strict PPT–SEP Separation

1. **Direct 1-Way LOCC Min-Entropy Bound ($H_\infty(\tau) \ge 1$ for all $D \ge 2$):** In the special case of 1-way LOCC (Alice measures $\{K_m\}$ on $A R_A$ and communicates $m$ to Bob, who finishes on $B R_B$), a direct 5-line proof shows the even stronger min-entropy bound $\lambda_1 \le \frac{1}{2}$ (i.e., $H_\infty(\tau) \ge 1$ ebit) for arbitrary finite $D \ge 2$. Indeed, pairwise orthogonality of the four post-measurement states after Alice's outcome $m$ forces $\operatorname{Tr}_A[G_m (\Phi_k \Phi_j^\dagger)] = 0$ for all $j \ne k$, where $G_m := \operatorname{Tr}_{R_A}[K_m^\dagger K_m (I_A \otimes \rho_\tau)]$. Because $\{\Phi_k \Phi_j^\dagger : j \ne k\}$ spans the full 3D traceless space $\mathfrak{sl}_2(\mathbb{C})$, this forces $G_m = c_m I_2$, so $V_m |\psi\rangle_A := c_m^{-1/2}(K_m \otimes I_{R_B})(|\psi\rangle_A \otimes |\tau\rangle_{R_A R_B})$ is an isometry $\mathbb{C}^2_A \to \mathcal{H}_{A'} \otimes \mathcal{H}_{R_B}$. For Bob to perfectly distinguish $\{(\mathcal{C}_m \otimes \mathrm{id}_B)(|\Phi_k\rangle\langle\Phi_k|)\}_{k=1}^4$ where $\mathcal{C}_m(\rho) = \operatorname{Tr}_{A'}(V_m \rho V_m^\dagger) = \sum_r C_{m,r} \rho C_{m,r}^\dagger$, the supports must be mutually orthogonal, forcing $\langle \Phi_j | (C_{m,r}^\dagger C_{m,s} \otimes I_B) | \Phi_k \rangle = 0$ for all $j \ne k$ and all $r, s$. Again using $\operatorname{span}\{\Phi_k \Phi_j^\dagger : j \ne k\} = \mathfrak{sl}_2(\mathbb{C})$, this yields the Knill–Laflamme condition $C_{m,r}^\dagger C_{m,s} = \gamma_{rs} I_2$, so $\mathcal{C}_m(\rho) = \sum_r p_{m,r} U_{m,r} \rho U_{m,r}^\dagger$ for mutually orthogonal isometries $U_{m,r}: \mathbb{C}^2 \to \mathcal{H}_{R_B}$. Consequently $\rho_{R_B}^{(m)} := \mathcal{C}_m(I_2/2) = \bigoplus_r \frac{p_{m,r}}{2} U_{m,r} U_{m,r}^\dagger$ satisfies $\|\rho_{R_B}^{(m)}\|_{\mathrm{op}} \le \frac{1}{2}$ for every $m$. Averaging over $m$ gives $\lambda_1 = \|\rho_{R_B}\|_{\mathrm{op}} = \|\sum_m c_m \rho_{R_B}^{(m)}\|_{\mathrm{op}} \le \frac{1}{2}$.
2. **Exact Closed-Form Strict PPT–SEP Separation for EJM:** While Theorem 1 proves $E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) \ge \log_2 3 - \frac{2}{3} \approx 0.91829583$ ebits, at $x = \frac{13}{20}$ ($|\tau\rangle = \sqrt{\frac{13}{20}}|11\rangle + \sqrt{\frac{7}{20}}|22\rangle$, $|\tau_\perp\rangle = \sqrt{\frac{7}{20}}|11\rangle - \sqrt{\frac{13}{20}}|22\rangle$, $S(\tau) = h_2(\frac{13}{20}) \approx 0.934068 < 1$ ebit) an **exact closed-form** $4$-outcome PPT POVM is given by $M_k := (U_k^\dagger \otimes I_2 \otimes U_k^\dagger \otimes I_2) M_0 (U_k \otimes I_2 \otimes U_k \otimes I_2)$, where
   $$M_0 := P_{\mathrm{sing}} \otimes \frac{1}{4} I_4 + \big(|\psi^-\rangle\langle\psi^+| + |\psi^+\rangle\langle\psi^-|\big) \otimes C + |\psi^+\rangle\langle\psi^+| \otimes T + \big(P_{\mathrm{trip}} - |\psi^+\rangle\langle\psi^+|\big) \otimes \left(\frac{3}{8} I_4 - \frac{1}{2} T\right),$$
   with $C := \frac{\sqrt{3}}{4}|\tau\rangle\langle\tau| + \frac{1}{20}|\tau_\perp\rangle\langle\tau_\perp| + \frac{17}{100}(|12\rangle\langle 12| + |21\rangle\langle 21|)$ and $T := \frac{3}{4}|\tau\rangle\langle\tau| + \frac{1}{50}|\tau_\perp\rangle\langle\tau_\perp| + \frac{3}{20}(|12\rangle\langle 12| + |21\rangle\langle 21|)$. Writing $|\psi_k^+\rangle := (U_k^\dagger \otimes U_k^\dagger)|\psi^+\rangle$, the completeness identity $\sum_{k=1}^4 |\Phi_k\rangle\langle\Phi_k| = P_{\mathrm{sing}} + P_{\mathrm{trip}}$ implies $\sum_{k=1}^4 |\psi_k^+\rangle = 0$ and $\sum_{k=1}^4 |\psi_k^+\rangle\langle\psi_k^+| = \frac{4}{3} P_{\mathrm{trip}}$, so $\sum_{k=1}^4 M_k = I_{16}$ identically; $M_0 |\Phi_0, \tau\rangle = |\Phi_0, \tau\rangle$ gives exact Born probabilities $\langle \Phi_j, \tau | M_k | \Phi_j, \tau \rangle = \delta_{jk}$; exact $2\times 2$ determinants ($\frac{1}{4}\cdot\frac{1}{50} - (\frac{1}{20})^2 = \frac{1}{400} > 0$, $\frac{1}{4}\cdot\frac{3}{20} - (\frac{17}{100})^2 = \frac{43}{5000} > 0$) certify $M_0 \succeq 0$; and exact $50$-digit interval-arithmetic Cholesky / $LDL^T$ in `verify_all.py` (Check 5) certifies $M_0^{T_{B R_B}} \succ 0$ ($\lambda_{\min} \approx 1.812 \times 10^{-3} > 0$). Hence $\log_2 3 - \frac{2}{3} \le E_{\mathrm{PPT}}^{\mathrm{exact}}(\mathrm{EJM}) \le h_2(\frac{13}{20}) < 1 = E_{\mathrm{SEP}}^{\mathrm{exact}}(\mathrm{EJM}) = E_{\mathrm{LOCC}}^{\mathrm{exact}}(\mathrm{EJM})$.
3. **Relation to Akibue–Miyazaki–Osaka (2026):** In `arXiv:2501.17394v4`, Theorem 2 (and Corollary 1) established analytically via MFLC that any minimal-Schmidt-rank ($D = 2$) deterministic SEP realization requires $1$ ebit, while Section 5 explicitly left open whether higher Schmidt rank ($D \ge 3$) can beat $1$ ebit. The Main Theorem above resolves this open problem completely in the negative, without invoking algebraic-geometric MFLC decompositions.
