# Bare logical band protection and conditional thermal drift for Gibbs-preserving baths

The band statement uses no bath. Section 5 item 2 assumes a semigroup preserving the perturbed Gibbs state and contractive in its symmetric KMS norm, as for KMS detailed balance with a commuting Hamiltonian part. I do not infer either condition from range or norm bounds. Independent site flips can violate Gibbs preservation even without perturbations.

## Result and conventions

I use the code and decoder of Hayden, [arXiv:2611.21749](https://arxiv.org/pdf/2611.21749), in particular Lemma 5.4(ii), Definition 5.6, Proposition 5.7, Sections 6–7 and Theorem 7.5. The perturbation is an arbitrary Hermitian fixed-range interaction of sufficiently small local strength $J$. The threshold below depends on this range. There is no commutation, CSS or sign condition on the perturbation.

Let $M$ be the number of checks including pins, $w=w_k$ the minimum guaranteed witness size, and $P$ the perturbed two-level spectral band. Both $M$ and the number of physical sites grow at most polynomially with linear size $L$. The witness parameter grows at least as $(3/2)^k$ with $L=\Lambda^{2k+4}$. For either original, **undressed** decoded involution $O$ I obtain, with size-independent positive constants,
$$
 \|[H,O]P\|\le e^{-cw},\qquad
 \|(e^{itH}Oe^{-itH}-O)P\|\le |t|e^{-cw}.
$$
On the two-dimensional band the two compressions give an approximate Pauli pair with eigenvalues near both signs. This solves the closed-system endpoint under the stability results cited above.

At positive temperature I get a cold wedge $\beta\ge C\log(2+M)$ for the drift and, when the band splitting is thermally unresolved, order-one centered KMS contrast. I give the precise bath conditions below. This leaves an interval of positive temperatures in the question.

## 1. An energy price for forcing arbitrary *bare* defects

Write $H_0=\sum_i Q_i$ with mutually commuting violation projectors. Put $W_S=\prod_{i\in S}Q_i$ and $E_g=\min\operatorname{spec}H$. Two inputs from the stability proof are important.

* By the full-space form estimate of Theorem 7.5(IV)(a), with its scalar center replaced by $E_g$,
$$
 H-E_g\ \ge\ (3/4)\sum_i UQ_i U^\dagger-\delta_L I,
$$
where $\delta_L$ tends to zero superpolynomially. The rank-two band has gap at least $1/2$ to the rest. A fixed finite range fits the interaction class there by a constant rescaling of $J$.
* For the spectral-flow unitary in this estimate, $\|UQ_iU^\dagger-Q_i\|\le C_0 J$ uniformly in $i,L$. Here is the smallness argument, since spatial decay of the final automorphism alone would not suffice. Along $H_s=H_0+sV$ the flow generator integrates $\tau_t^{H_s}(V)$ against the fixed quasi-adiabatic filter of Section 6, with finite absolute moments of all orders. The path gap is uniform by Theorem 7.3. In the commutator with $Q_i$, terms within distance $2v|t|+O(1)$ contribute at most $C J(1+|t|)^3$ by bounded density and range. Outside, the finite-range Lieb–Robinson estimate gives a summable exponential tail $C J\sum_{r>2v|t|+O(1)}(1+r)^2 e^{-a(r-v|t|)}$. Integration bounds the generator commutator by $C_0J$. Integrate the derivative of $U_s^\dagger Q_iU_s$ and use unitary invariance.

For a unit vector in the range of $W_S$, $m=|S|\ge1$, we can discard **all** the positive dressed projectors outside $S$. Taking $C_0J\le1/4$ and large size gives
$$
 W_S(H-E_g)W_S\ \ge\ (m/2) W_S .                       \tag{1}
$$
The range may be zero. No approximation to $U$ in global operator norm is used.

## 2. Recursive suppression in an eigenstate

Normalize $H\psi=(E_g+E)\psi$. For $E\le m/4$, apply (1) to $W_S\psi$. Since $H_0$ commutes with $W_S$,
$$
 (m/4)\|W_S\psi\|\le\|W_S[H,W_S]\psi\|
 \le \sum_{R:D_R\ne\varnothing} 2\|V_R\|\ \|W_{S\setminus D_R}\psi\|,
$$
where $D_R$ consists of the checks of $S$ touching $R$. Indeed $W_{S\setminus D_R}$ factors to the right of each commutator. Bounded range gives $|D_R|\le b$ and the sum of touching strengths is at most $a J m$ by bounded check size. At each step the bound costs at most $q=8aJ$ times the maximum remaining norm.

In particular, if the starting size is at least $w-b_0$ for fixed $b_0$, and $E\le w/16$, one can perform $\lfloor w/(2b)\rfloor$ steps for all sufficiently large $w$ (stop with a zero bound if the sum is empty). Thus the norm is at most $q^{\lfloor w/(2b)\rfloor}$. The recursion uses the energy of the **same** eigenstate throughout.

## 3. From pinched immunity to one-sided control

For a fixed local support $D$, erase from each of the two witness pools' witnesses all checks meeting $D$ (at most $b_0$). Let $B_D$ be the join of the corresponding $W_S$. Definition 5.6 gives at most $2 B_{\rm step}^{8w}$ witnesses. Because the projectors commute, their join is bounded by their sum. Choose $J_*>0$ so small that $B_{\rm step}^8 q^{1/b}<1$ with slack, in addition to the earlier restrictions. Then
$$
 \|B_D\psi\|^2\le 2 B_{\rm step}^{8w}q^{2\lfloor w/(2b)\rfloor}
 \le e^{-c_1 w}\qquad(E\le w/16).
$$
$1-B_D$ is contained in the safe projector and commutes with any $A$ on $D$ and with $O$. A state in its range has a missing violation in each witness **outside** $D$. Hence Proposition 5.7's two-sided identity implies $[A,O](1-B_D)=0$. This erosion step is needed because the unmodified safe projector need not be invariant under $A$.

Consequently $\|[A,O]\psi\|\le 2\|A\|e^{-c_1w/2}$. Summing over $V_R$ absorbs only a volume prefactor. Taking the two eigenvectors of $P$ costs at most $\sqrt2$ in operator norm. Integrating in time proves the advertised endpoint bounds.

## 4. Contrast of the bare readouts

For each band eigenvector the norm of its image under $(1-P)O$ is at most twice its commutator norm by the gap. Thus $\|(1-P)OP\|\le\eta$ with $\eta=e^{-\Omega(w)}$. The compressions $X',Z'$ square to within $\eta^2$ of the band identity and their anticommutator has norm at most $2\eta^2$. This uses exact global anticommutation from (54), since the syndrome signs commute with the two Pauli representatives. If either compression had only one sign, evaluate the anticommutator in an eigenvector of the other. Its absolute expectation would be at least $2(1-\eta^2)$, impossible. Each readout therefore has band contrast at least $2\sqrt{1-\eta^2}$.

## 5. A uniform positive-temperature wedge

Order the eigenvalues of $H-E_g$ and $H_0$ with multiplicity, calling the latter $m_j$. Min-max in Section 1 gives $E_j\ge 3m_j/4-\delta_L$. There are at most $2\binom{M}{m}$ indices of weight $m$, since every realizable syndrome space has the same dimension two. For $m_j\ge1$, $E_j\ge m_j/2$. With $\rho$ the Gibbs state, for $\beta\ge 8\log(2+M)$,
$$
 \Pr_\rho(E>w/16)\le e^{-\beta w/32}\sum_j e^{-\beta E_j/2}
 \le 2 e^{-\beta w/32}(1+e^{-\beta/4})^M.
$$
The shifted partition function is at least one. This uses eigenvalue counting, never operator monotonicity of the exponential. Averaging Section 3 now bounds $\operatorname{Tr}\rho B_D$ exponentially, as well as both weighted mean squares of $[A,O]$ and its adjoint for bounded local $A$. By the scalar arithmetic-geometric mean in the energy basis the symmetric KMS norm $\|Y\|_s^2=\operatorname{Tr}(\sqrt\rho\,Y^\dagger\sqrt\rho\,Y)$ is bounded by the average of those two squares. In particular $\|[H,O]\|_s=e^{-\Omega(w)}$.

Here are two precise dynamics consequences. Set $\mathcal G=i[H,\cdot]+\mathcal D$ in the Heisenberg picture.

1. Suppose $\mathcal D$ is KMS symmetric dissipative and its form on $O$ is bounded by a sum of local $\|[A,O]\|_s^2$ with polynomial total coefficient and bounded couplings. This includes the local form (58) when used as a form and any Markov dynamics satisfying that comparison. Write $F_t=e^{t\mathcal G}O$. Contractivity gives $\|F_t\|_s\le1$ and $\int_0^t\mathcal E(F_u)du\le1/2$, where $\mathcal E(F)=-\langle F,\mathcal DF\rangle_s$. Differentiate the real correlation with $O$, use skewness and form Cauchy–Schwarz, then contractivity again, to obtain
$$
 \|F_t-O\|_s^2\le 2t\|[H,O]\|_s+\sqrt{2t\mathcal E(O)}.
$$
2. Assume the evolution preserves the Gibbs state of H including its perturbation and contracts the associated symmetric KMS norm. For genuinely local GKLS jumps $A$ of bounded range with polynomial sum of squared norms, the summand $A^\dagger O A-\{A^\dagger A,O\}/2$ annihilates $1-B_D$ by the invariant-subspace argument, and is Hermitian. Thus its KMS norm is at most $2\|A\|^2\sqrt{\operatorname{Tr}\rho B_D}$. KMS contraction and integration give $\|F_t-O\|_s\le t e^{-\Omega(w)}$. Any added local coherent terms must preserve both conditions and obey the same summed commutator control. No construction for a generic noncommuting perturbation is claimed.

Both estimates give exponentially long small drift in $w$. Frequency projections of local couplings for a noncommuting Hamiltonian need not be local jumps. I do not assert the comparison for all such projections or positivity of arbitrary pre-Dirichlet evolutions.

The band occupation outside $P$ is bounded by $2[(1+e^{-\beta/2})^M-1]=o(1)$. If the actual band splitting $\Delta$ satisfies $\beta\Delta\le K$ for fixed $K$, both populations are at least $(1-o(1))/(1+e^K)$. Restricting the energy-basis KMS sum for $O-xI$ to the band and minimizing over real $x$ gives a centered squared norm at least $2(1-\eta^2)(1-o(1))/(1+e^K)$ by Section 4. This covers every polynomial $\beta$ in the wedge by the superpolynomial splitting estimate. Band readout contrast itself is temperature independent. For a resolved splitting at extreme $\beta$ the centered equilibrium norm need not stay large, and I make no such assertion.

The unresolved step at constant positive temperature is to control prescribed bare violations in eigenstates or ensembles at extensive energy. Equation (1) only starts the recurrence below a linear fraction of the witness energy.
