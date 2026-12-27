# An entropic check Hamiltonian with a ground-space encoding and a three-dimensional thermal memory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Claim and quantifiers

Yes for the construction problem [PC-4239](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4239) as stated. At a fixed positive temperature I give a bounded-density 3D commuting-projector Hamiltonian, an isometry into its exact ground space and a time-independent Davies bath. Every physical qubit has independent $X,Y,Z$ couplings with rates uniformly positive, including at zero frequency. The additional couplings act on bounded neighborhoods and satisfy the same detailed balance. The storage time can be stretched exponential, at vanishing worst-case error, with a polynomial-time decoder at readout.

Two features delimit this answer. The ground space is extensively degenerate. The bath is a particular admissible bath, with extra local terms chosen to give exact marginal dynamics. I do not prove stability against arbitrary changes of the bath, or cold initialization of the **original** stabilizer Hamiltonian. Neither a noiseless spin nor a protected microscopic symmetry is used. See the [clarification of the bath requirement](https://github.com/OpenRSI-Foundation/physics-commons/issues/6229).

## 1. Memory input

Use the 3D CSS family of [Balasubramanian, Davydova and Lin, ``3–5](https://arxiv.org/pdf/2605.10943) (BDL), with its substitution parameters fixed. Denote its $n$ data spins, local Pauli checks $S_a$, and legal binary joint syndromes by $i,a,s$ respectively. Let $V_0$ encode the one logical qubit with all checks positive. Let $R_s$ be the sector-wise Pauli decoder, also used in reverse, and $V_s=R_s V_0$. The phases may be chosen arbitrarily. The $V_s$ are isometries onto mutually orthogonal syndrome spaces. A single data Pauli $P$ flips a bounded set $A=A(P)$ of checks. Put $s'=s\oplus 1_A$. In these frames it acts by a logical Pauli up to phase,
$$
P V_s=V_{s'} L(P,s).
$$
For $s$ outside a bad set $D$, **all** the $L(P,s)$ are scalar. The input from BDL is that for sufficiently small fixed $z>0$ there is $\nu>0$ with
$$
 \pi(s)=z^{|s|}/\sum_{r\ {\rm legal}}z^{|r|},\qquad
 \pi(D)\le e^{-\Omega(n^\nu)}. \tag{1}
$$
Specifically, apply Definition 5.1, Lemma 5.2 and Theorem 5.13 to the two sectors with inverse temperature $-\ln z$ per violated check. Take the union of the sector failures. For a $Y$ flip, reordering the CSS corrections and the two Pauli factors gives only a phase, since the two kinds of syndrome change independently. This uses a *static* estimate. No assumption about convergence to equilibrium from the vacuum enters (1). The decoder is efficient by the bounded-size local rules at each of $O(\log n)$ levels, lifting the corrections back through the levels, and terminating on a bounded code (BDL ``4–5). Ground-space Clifford encoding and its inverse can also be computed by binary symplectic elimination.

## 2. Put the syndrome cost in the multiplicity

Replace the original Hamiltonian. Attach $m$ binary flag spins to each check, where $m$ is a large **constant**. The new Hamiltonian, in energy units of one, is
$$
H=\sum_{a,j}\frac{I-S_a}{2}\otimes |1\rangle\langle1|_{a,j},
\qquad 1\le j\le m. \tag{2}
$$
Every term is a projector, they commute, and every state with flags zero is in the common kernel. This is a local Hamiltonian of controlled check penalties, not the Pauli check sum of BDL. A fixed refinement of the 3D cells accommodates the flags, with constant range and degree. Padding by spectator spins, if needed, uses the same mandatory baths.

Write $b_a$ for the flag string at check $a$. In a joint sector the energy is $\sum_a s_a |b_a|$. Tracing the flags out of a Gibbs weight gives $2^m$ at $s_a=0$ and $(1+e^{-\beta})^m$ at $s_a=1$. All legal data sectors have equal rank. Thus the data syndrome marginal is precisely (1) with
$$
z=\left(\frac{1+e^{-\beta}}{2}\right)^m .
$$
For example fix any $\beta\ge\ln 2$ and take $m$ large enough to reach the BDL regime. The flags will **start at zero**, far from their conditional thermal law. Merely computing this marginal would not suffice. We now obtain a closed equation for it, valid for every initial flag string.

## 3. Complete single-site noise and local detailed balance

For each qubit and each Pauli use an independent Davies coupling with positive rate function $g(d)=1/(1+e^{\beta d})$ for an energy **increase** $d$. Thus $g(d)/g(-d)=e^{-\beta d}$ and $g(0)=1/2$. The possible changes are uniformly bounded. For each transition the Pauli maps a definite joint sector to one other sector. Its frequency components are just restrictions to source sectors of a given energy difference. For a flag Pauli the data label stays fixed.

For each data Pauli $P$ with $A\ne\varnothing$, use the following finite local table. Write $x=s_A$, $y=1-x$ and let $u,v$ range over the flag strings on $A$. Define
$$
 e_x(u)=\sum_{a\in A}x_a |u_a|,\quad
 Z_x=\sum_u e^{-\beta e_x(u)},\quad
 \mu_x(u)=e^{-\beta e_x(u)}/Z_x .
$$
The desired total transition rate from $(x,u)$ to $(y,v)$, applying the **same** data Pauli, is
$$
 T_{xu,yv}=\lambda\frac{Z_y}{Z_x+Z_y}\mu_y(v).
$$
The mandatory coupling already contributes
$$
 B_{xu,yv}={\bf1}_{u=v}g(e_y(v)-e_x(u)).
$$
Both tables have detailed balance with weights $e^{-\beta e_x(u)}$. Choose one constant $\lambda$ so large that $T>B$ entrywise, for example one plus the maximum of $B_{xu,yv}(Z_x+Z_y)/(Z_y\mu_y(v))$ over the finite list of local types and entries. In particular there is no negative rate. Denote $T-B$ by $F$.

To implement $F$, use one independent bath for each **unordered** local pair. Let $D_x$ project onto local check labels $x$ and put
$$
 A_{xu,yv}=P D_x\otimes |v\rangle\langle u|,\qquad
 d=e_y(v)-e_x(u).
$$
The unlisted registers carry identities. Checks outside $A$ commute with $P$, so $[H,A_{xu,yv}]=d A_{xu,yv}$. Use the Hermitian interaction
$$
 \sqrt{F_{xu,yv}/g(d)}\,\big(A_{xu,yv}+A_{xu,yv}^\dagger\big).
$$
The reverse amplitude is the same by detailed balance. For $d=0$ there is a single Hermitian frequency component. Its two directions have orthogonal initial and final labels, so no cross term is produced from a block-diagonal state. All additional couplings fit inside the union of the checks incident in $A$ and their flags. The number per spin and operator norms may be large, but are bounded independently of size. All rates can use the same function $g$, or any regular thermal spectrum agreeing at these finitely many frequencies with a positive lower bound on the whole required compact interval. For instance multiply $g$ by a smooth positive even cutoff equal to one there and rapidly decaying outside. With independent bath channels the Lamb shifts are linear combinations of frequency-component squares $S_d^\dagger S_d$ and are scalar on each joint label. No time-dependent driving or feedback is present.

## 4. Exact marginal dynamics

On block-diagonal states, write $\rho_{s,b}$ for the logical and reference matrix on each label, with its probability included. Every jump just described transfers this matrix by a logical Pauli conjugation and a scalar rate. The loss term on that label is scalar as well. This includes the zero-frequency case. For a Pauli with $A=\varnothing$ the action within a label may be kept as a self-loop with rate $g(0)$. In particular, (1) covers such a step too.

Summing the master equation over flags gives a marked continuous-time chain on $s$. Each $P$ with $A\ne\varnothing$ jumps to $s'$ at rate
$$
 \sum_v T_{xu,yv}=\lambda\frac{Z_y}{Z_x+Z_y}
                  =\lambda\frac{\pi(s')}{\pi(s)+\pi(s')}. \tag{3}
$$
The equality uses only the local ratio, even for dependent checks. The law of the flag register need never be approximated by a product measure. Conditional on a jump, the logical update is $L(P,s)$ independently of $u,v$. Rates do not depend on the logical input. Equation (3) is reversible for $\pi$.

## 5. A pure ground-space input and a uniform lifetime

First imagine drawing $s$ from $\pi$ once and starting in the range of $V_s$ with all flags zero. Equation (3) keeps the syndrome stationary, although the full state is not stationary. Until a marked data jump leaves a label in $D$ (including self-loops there), the decoded logical state is unchanged. The probability of at least one such jump by time $t$ is bounded by its expected count,
$$
 p_{\rm bad}(t)\le 3n\max(1,\lambda)t\,\pi(D). \tag{4}
$$
This is a bound on a whole time interval. In particular, for $t_n=\exp(c n^\nu)$ with $c>0$ sufficiently small, there is a **single** legal label $s_*$ at each size for which the conditional probability up to $t_n$ is no larger than the right hand side of (4). It works for every logical input including arbitrary reference entanglement. Use the ground-space isometry
$$
 W:\ |\psi\rangle\longmapsto V_{s_*}|\psi\rangle\otimes |0\cdots0\rangle .
$$
Every actual term in (2) has eigenvalue zero. If it is desired that also every *original* data check be positive at initialization, conjugate the entire construction by the fixed data Pauli $R_{s_*}^\dagger$, and undo that relabeling at readout. Single-site Pauli couplings change at most by sign. The encoded state then uses $V_0$ and zero flags. Neither version has a nonzero excitation of its storage Hamiltonian.

Readout discards flags, measures the original data checks, applies the decoder and unencodes. On good paths it returns the input including its reference. On the other paths the half trace distance is at most one. This proves the uniform worst-case error bound (4) through $t_n$. Selection of $s_*$ is existential, with only a polynomial-length Pauli description. There is also an explicit isometry without this selection,
$$
 W_{\rm coh}=\left(\sum_{s\ {\rm legal}}\sqrt{\pi(s)}\,V_s\right)\otimes |0\cdots0\rangle.
$$
The summands have orthogonal ranges. Dephasing in the joint labels commutes with the evolution because every frequency component acts by an injective partial permutation of labels with a unitary logical block times a scalar. This includes a pair plus its reverse at frequency zero. Readout already discards off-diagonal blocks. Thus the same bound holds for this exact pure encoding. No efficient preparation of a general coherent Gibbs state is assumed. The question requires efficient **recovery**.

For intervening lattice sizes the recursive code may be placed in the largest fitting box, with the remaining spins also subject to the stated single-site noise. The recursive scale ratio is bounded. The construction solves the existence problem with allowed local extra couplings. It makes no claim for a stabilizer-only Hamiltonian, arbitrary additional bath channels, or uniform robustness under perturbations of the transition table.
