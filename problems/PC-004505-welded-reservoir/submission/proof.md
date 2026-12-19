# PC-4505 · Hamiltonian memory bounds for a multiscale welded qubit

Qingyun Qian ([https://github.com/QingyunQian](https://github.com/QingyunQian)) and Huai-Ming Yu ([https://github.com/hmyuuu](https://github.com/hmyuuu))

## Question and answer

The [statement of PC-4505](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/95f58999b1ead74c479e5d8ab19e7bd1d5e588a0/data/commons/p/225.json) asks for existence with a specified microscopic reservoir. We give two affirmative constructions with different tradeoffs. Neither establishes stability against arbitrary environments.

* **A.** A local spin reservoir allows single-qubit Pauli errors on every syndrome background. For $M=O(L^3)$ contacts of strength $g$, at fixed sufficiently low positive temperature the entanglement infidelity is at most
  $$3 M g^2 t^2 \exp[-c_F(\beta-\beta_c)(L^3)^\eta].$$
  The free reservoir is resonant, with persistent correlations. Exact conservation of the sum of the two bare energies is essential to this proof.
* **B.** Independent semi-infinite spin chains have integrable contact correlations. We also give a version with exponentially decaying contact correlations. Local kinetic constraints permit genuine energy exchange and make decoded fidelity exactly one. The extra protection in B comes from engineered constraints. In particular B would work for much less protective codes as well.

Both reduced dynamics exhibit information backflow. All couplings, temperatures and bath parameters are independent of size. No intermediate recovery, resetting, measurements, time-dependent control or weak-coupling limit is used. We set $\hbar=k_B=1$ and a check violation costs one.

## 1. Input about the memory

Use the three-layer multiscale welded CSS family in P. Hayden, [arXiv:2611.21749v1](https://arxiv.org/pdf/2611.21749v1#page=48), 16 November 2026, §§1.2, 5, especially Proposition 5.7, Eqs. (55)–(56), pp. 48–49. We use the **static** safe-space result as a theorem from that preprint. No claim is made to reprove its hierarchy estimates. Theorem 5.8 treats Markovian generators. The open direction is discussed on p. 74.

Write $H_S=\sum_i (1-Q_i)/2$ with commuting local check Paulis $Q_i$, including any pins. The number of checks touching a qubit and the check diameters and weights are bounded. At level $k$, $L=\Lambda^{2k+4}$. Each realizable syndrome $s$ has a two-dimensional sector with energy $|s|$. In the notation below $\tau$ denotes the system Gibbs state at fixed finite $\beta>\beta_c$.

The input is a projection $P$ and decoded Pauli operators $O_X,O_Z$. They all commute with each check and $H_S$, the two Pauli operators anticommute and square to identity, and
$$
 p=\operatorname{Tr}\tau(1-P)\le e^{-c_F(\beta-\beta_c)(L^3)^\eta},\qquad
 P[A,O_a]P=0
$$
for $a=X,Z$ and every operator in an allowed local cube (side at most $37\Lambda^k$). Constants $c_F,\eta$ are positive. Set $O_Y=iO_X O_Z$. It obeys the same relation because the two factors commute with $P$. We use sufficiently large levels throughout.

For each sector choose a basis by taking an $O_Z$ positive vector and its $O_X$ image. This defines a unitary identification $W$ from qubit times syndrome to the physical Hilbert space, with $O_a=W(\sigma_a\otimes I)W^\dagger$. The encoding and terminal readout are
$$
 E(\rho)=W(\rho\otimes\mu)W^\dagger,\quad
 \mu_s=e^{-\beta|s|}/\sum_{s'\ {\rm realizable}}e^{-\beta|s'|},
 \qquad D(\rho)=\operatorname{Tr}_{s}(W^\dagger\rho W).
$$
In particular $E(I/2)=\tau$ and $E(\sigma_a)=2\tau O_a$. Prepare the bath independently in its free thermal state. The test input is half of a maximally entangled pair and the reference is untouched. This is a specified preparation of a thermal syndrome, with no demand for fast passive encoding.

## 2. Resonant, unconstrained spin contacts

For every physical single-qubit Pauli $R$ of types $X,Y,Z$, let $S_R$ list the checks it anticommutes with. On a sector $s$ the energy change is $\Delta_R(s)=|S_R|-2|s\cap S_R|$. Define
$$
 A_{R,d}= R\,{\bf1}_{\Delta_R=d}.
$$
The projector depends only on the incident checks. Hence this is a bounded local system operator even though the energy spectrum is extensive. We have $[H_S,A_{R,d}]=dA_{R,d}$ and $A_{R,d}^\dagger=A_{R,-d}$. Retain only nonzero components. For each positive $d$ assign a separate two-level bath spin with Hamiltonian $d n$, $n=|1\rangle\langle1|$, and interaction
$$
 V_j=g_j (A_{R,d}\otimes b_j+A_{R,d}^\dagger\otimes b_j^\dagger),\qquad b_j=|0\rangle\langle1|.
$$
For $d=0$ use a distinct zero-field spin with interaction $g_j A_{R,0}\otimes X_j$. All $g_j=g>0$ may be taken equal and arbitrarily weak. Each contact has norm at most $g$. There are $M\le 3N(w+1)$ of them for $N$ physical qubits and maximal incidence $w$. Each site has bounded bath occupancy. Sites can be assigned independent spins throughout an infinite lattice and only the finite sample's contacts need to be retained in the dynamics.

Put $H_B=\sum_j d_j n_j$, $H_0=H_S+H_B$, $V=\sum_j V_j$. Every term conserves $H_0$. Thus **the product reference state** $\omega=\tau\otimes\tau_B$ is stationary under $H_0+V$. No assumption that the encoded qubit itself is thermal is involved.

For the free bath the contact means are zero, different spins have zero connected two-point function, and with $f_d=(1+e^{\beta d})^{-1}$ the only nonzero ladder pairings are
$$
 \langle b_j(t)b_j^\dagger\rangle=(1-f_d)e^{-idt},\qquad
 \langle b_j^\dagger(t)b_j\rangle=f_de^{idt}.
$$
The zero-field $X$ autocorrelation is one. These are exact size-independent bounds without temporal decay. All Bohr components have a positive thermal probability for the required bath orientation, at least $(1+e^{\beta w})^{-1}$. For a definite input syndrome the probability of the specified nonempty syndrome change has a quadratic short-time coefficient at least $g^2/(1+e^{\beta w})$. Indeed the corresponding first-order amplitude is a Pauli isometry on the sector and distinct bath flips have zero thermal cross terms. This is true for all input syndromes. Degenerate zero-syndrome Paulis need not change a syndrome. No error path is excluded by a neighborhood veto. In fact the algebra generated by the system contact operators and their adjoints contains every single-qubit Pauli, since summing all its signed components recovers that Pauli. Its commutant on the spins is scalar. This rules out protection in A by a fixed spin observable commuting with every contact.

## 3. Joint-unitary bound

Extend $P,O_a$ trivially over the bath, put $Q=1-P$, and use $\|C\|_\omega^2=\operatorname{Tr}(\omega C^\dagger C)$. For $C_j=[V_j,O_a]$, locality gives $PC_jP=0$ and $\|C_j\|\le2g$. The input-$Q$ part has squared weighted norm at most $4g^2p$. On input $P$ only output $Q$ is possible. Since $C_j$ commutes with $\omega$,
$$
 \|C_jP\|_\omega^2=\|QC_jP\|_\omega^2
 \le\|QC_j\|_\omega^2
 =\operatorname{Tr}(\omega Q C_j C_j^\dagger Q)\le4g^2p.
$$
Here $P,Q$ commute with $\omega$ and the two input pieces are orthogonal in the weighted inner product. Distinct $C_j$ are orthogonal as well, since their bath factors are centered on independent spins. Therefore
$$\|[H_0+V,O_a]\|_\omega^2\le 8 M g^2 p.$$
Conjugation by the exact evolution is isometric for this norm. Integration of the Heisenberg equation gives $\|O_a(t)-O_a\|_\omega^2\le8 M g^2 p t^2$ without summing a perturbation series.

For $\Phi_t=D\circ\operatorname{Tr}_B\circ\operatorname{Ad}_{U_t}\circ(E\otimes\tau_B)$, the diagonal Pauli transfer coefficients are
$$
 r_a=\tfrac12\operatorname{Tr}[\sigma_a\Phi_t(\sigma_a)]
 =\operatorname{Tr}[\omega O_a(t)O_a]
 =1-\tfrac12\|O_a(t)-O_a\|_\omega^2 .
$$
The middle trace is real since $\omega$ commutes with $O_a$. Expanding the maximally entangled projector in the transposed Pauli basis gives $F_e=(1+\sum_a r_a)/4$. This proves the claimed bound. For any fixed $0<\delta<1$, the first time with $F_e\le1-\delta$ is at least
$$
 \frac{\sqrt{\delta}}{g\sqrt{3M}}\exp\!\left[\tfrac12 c_F(\beta-\beta_c)(L^3)^\eta\right].
$$
An empty hitting set gives infinite lifetime.

## 4. A is genuinely non-Markovian

Consider the physical reduced maps on arbitrary spin inputs with the same bath preparation. An initial ground state has strictly positive probability to leave its syndrome at small positive times. The system Gibbs state is stationary. For an explicit trace-distance drop, compare a pure ground state $\rho_0$ with $\rho_1=R\rho_0R$ for a Pauli of nonempty syndrome. In the mixture over bath energy strings the evolved output of $\rho_0$ has a positive diagonal contribution from a one-spin bath flip, proportional to $g^2 f_d t^2\rho_1+O(t^3)$, whereas the output of $\rho_1$ tends to $\rho_1$. More precisely, their Hilbert-Schmidt overlap is a sum of nonnegative squared Kraus-vector overlaps, one strictly positive at small $t>0$. Their trace distance is then strictly less than one. At each finite size the interacting Hilbert space is finite. Simultaneous approximation of its finitely many eigenphases gives unbounded times when the joint unitary returns arbitrarily close to identity. Thus the distance increases again, contradicting even positive trace-preserving divisibility. This argument establishes memory without equating a slow decay of free correlations with non-Markovianity. The recurrence time need not be a useful storage time. The bound in §3 holds at every time.



### A size-independent revival window

One can also get a uniform time window by fixing two nonzero coupling strengths. Mark one contact that raises the ground sector by $d=|S_R|>0$. Use strength $g$ there. Count all other contacts intersecting its nominal support (include the full supports of the checks in $S_R$) and let $D$ bound this count over the family, possible by bounded local density. Use $g_{\min}=g/[1000(1+D)]$ for the others. The upper bounds in §3 still use $g$ and the short-time error lower bound uses $g_{\min}$.

Delete just those intersecting contacts for comparison. In the interaction picture all surviving interactions are constant and commute with the marked exchange. Apply that exchange first to the two inputs in §4. On their span it swaps the excitation with the bath spin, up to phases. The two output populations of the excited system vector at time $t$ are $f_d\sin^2(gt)$ and $f_d+(1-f_d)\cos^2(gt)$ respectively, with zero coherence. At $t_1=\pi/(2g)$ the reduced inputs to the remaining interactions therefore coincide. At $t_2=\pi/g$ they are again perfectly distinguished by a check in $S_R$, untouched by the remaining interactions. Free evolution preserves these conclusions. The deleted norm is at most $g/1000$, so Duhamel's formula and contractivity under partial trace change either output by at most $gt/1000$ in trace distance. Hence the distance increases from $t_1$ to $t_2$ by at least $1-3\pi/1000$, uniformly in size.

[Construction B](decaying.md) uses similar backflow estimates with infinite chains and decaying free correlations.
