# Low-barrier dephasing rules out a passive quantum memory on broad sequences of periodic bicycle codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement for PC-10670

Consider a periodic trivariate bicycle stabilizer Hamiltonian with any two fixed binary Laurent polynomials $f,g$. Take $L=Q s$, where $Q=2^a$ and $s$ is odd. Suppose

* $s\mid 2^m-1$ for some positive $m=O(\log L)$.
* If $Q>1$, at each common zero of $f,g$ in the grid of triples of $s$-th roots of unity over $\overline{\mathbb F}_2$, at least one of the two gradients is nonzero. The choice can vary with the zero.

At any fixed finite inverse temperature $\beta\geq0$, for every fixed $\epsilon>0$, the entanglement fidelity for storing one qubit is at most $1/2+\epsilon$ by a time polynomial in $L$ and $\epsilon^{-1}$. This holds for **any** initial encoding channel and final recovery. In particular it allows encoding across all logical qubits and syndrome sectors. The bath includes independent single-site Pauli Davies dissipators with uniformly positive rates as in the question. One may add **any Gibbs-preserving Lindblad generator**, without a symmetry assumption on its jumps. Coupling strengths in the Hamiltonian are uniformly bounded.

This excludes every polynomial pair on $L=2^m-1$ with no smoothness condition, and every pair with one nonzero gradient at $(1,1,1)$ on $L=2^a$. It includes the family $f=1+x+y,\ g=1+z+x^b$ for any fixed positive integer $b$ on the stated mixed periods. No bound on ground-space degeneracy is imposed. A version for matrices of checks appears below. This is a partial negative result. Other periods, other periodic check patterns and open boundary constructions remain available in PC-10670.

## 1. A sufficient test using only a commuting set of Paulis

Use the binary Pauli space on $n$ qubits, ignoring phases. Let $H$ be a sum of $O(n)$ bounded commuting Pauli terms with bounded participation. Suppose there is a maximal commuting Pauli group $M$ of binary dimension $n$ commuting with every term. It suffices that a generating set for $M$ can be built by single-site Pauli paths of length at most $\ell$, on which each partial product $V$ obeys

$$
\|V^\dagger HV-H\|\le B.
$$

The bound holds if at most $b$ terms of norm at most $J$ anticommute with $V$ at any step and $B=2Jb$. Paths may revisit sites. The resulting time upper bound is

$$
T=C(n+1)n^2\ell^2 e^{\beta B}\epsilon^{-2}
$$

for a size-independent $C$ depending on the rate lower bound, temperature and local bounds. In particular one never needs a bound on the barrier for all logical operators or all possible errors.

### Entropy estimate

Include an untouched reference qubit. Write $\sigma=e^{-\beta H}/Z\otimes I/2$, with system operators implicitly tensored by the identity. First take $\rho$ full rank. Let $\mathcal E=-dD(\rho\Vert\sigma)/dt$ along the evolution, using natural logarithms. Every extra Gibbs-preserving generator contributes nonnegatively by relative entropy contraction. The Hamiltonian part commuting with $\sigma$ contributes zero.

For a single Pauli $P$ let $P_\omega$ be its component raising energy by $\omega$, so $P_{-\omega}=P_\omega^\dagger$, and let $r_{-\omega}=e^{\beta\omega}r_\omega$. Use the jump convention $r_\omega(P_\omega\rho P_\omega^\dagger-\{P_\omega^\dagger P_\omega,\rho\}/2)$. With $\rho=\sum_i p_i |i\rangle\langle i|$, the contribution of this Pauli to $\mathcal E$ is

$$
\sum_{\omega,i,j} r_\omega |\langle j|P_\omega|i\rangle|^2
p_i \log\frac{p_i}{e^{\beta\omega}p_j}.
$$

Indeed the $\log\rho$ part gives the log probability ratio, while the energy change follows from $[H,P_\omega]=\omega P_\omega$ even if $\rho$ has energy coherences. Pairing the two directions and applying $(u-v)\log(u/v)\ge4(\sqrt u-\sqrt v)^2$ bounds this below by

$$
2\sum_\omega r_\omega
\|P_\omega\sqrt\rho-e^{\beta\omega/2}\sqrt\rho P_\omega\|_2^2 .
$$

The subscript 2 denotes the Hilbert–Schmidt norm. There are at most $d=O(1)$ frequencies per Pauli because only the incident terms can change eigenvalue. Put $\tau(A)=e^{\beta H/2} A e^{-\beta H/2}$ and $D_A=A\sqrt\rho-\sqrt\rho\,\tau(A)$. Cauchy–Schwarz gives

$$
\|D_P\|_2\le \sqrt{d\mathcal E/(2r_{\min})}.
$$

The identity $D_{AB}=A D_B+D_A\tau(B)$ expands a path $P_h\cdots P_1$ into a sum with the earlier partial products on the right under $\tau$. Since $V^\dagger HV$ commutes with $H$ for every Pauli, $\|\tau(V)\|\le e^{\beta B/2}$ for all those partial products. Thus for a finished generator $U$ of $M$,

$$
\|[U,\sqrt\rho]\|_2\le \ell e^{\beta B/2}\sqrt{d\mathcal E/(2r_{\min})}.
$$

### Loss of the quantum information

The trace norm of $U\rho U^\dagger-\rho$ is at most twice the last bound, by factoring the difference through $\sqrt\rho$ and using Hölder's inequality. Choose $n$ independent generators. By a telescoping sum, averaging conjugation over $M$ changes the state by at most $2n\ell e^{\beta B/2}\sqrt{d\mathcal E/(2r_{\min})}$ in trace norm. The average is a complete dephasing of the system in a rank-one basis, hence separable across system and reference.

Initially $D(\rho\Vert\sigma)\le(n+1)\log 2+2\beta\|H\|=O(n+1)$. Some time in $[0,T]$ has $\mathcal E\le D(\rho(0)\Vert\sigma)/T$. At this time the state is within $\epsilon$ in trace norm of a separable state for sufficiently large $C$. Subsequent evolution and final decoding on the system preserve that conclusion. Full rank can be enforced by mixing an arbitrarily small amount of the invariant $\sigma$ into the input and then taking the limit at the common final time $T$. Applying the result to one half of a Bell pair after encoding proves the fidelity bound, since any separable state has Bell overlap at most $1/2$.

## 2. Sparse paths on the periodic lattice

Write

$$
R_L=\mathbb F_2[x^{\pm1},y^{\pm1},z^{\pm1}]/(x^L-1,y^L-1,z^L-1).
$$

A bar inverts all variables. A column of polynomials describes a Pauli pattern, whose translates are its monomial multiples. For a fixed local pattern $v$ suppose its syndrome is $h w$ for a fixed Laurent polynomial $h$ and a fixed finite syndrome pattern $w$. If $h=0$, $v$ itself has a constant-size path. Otherwise define

$$
v_j=h^{2^j-1}v,\qquad
b_h=h^{Q-1}+h^{Q2^m-1}.
$$

The syndrome of $v_j$ is $h^{2^j}w$, with bounded weight by the characteristic-two Frobenius identity. The recursion $v_{j+1}=h^{2^j}v_j$ builds it by concatenating at most $p=\max(1,|\operatorname{supp} h|)$ translated paths for $v_j$. Completed copies have at most $p|\operatorname{supp}w|$ defects each. Thus path length is $O(p^j)$ and the peak number of defects is $O(j+1)$, starting with any on-site decomposition of $v$. Cancellations in the torus only decrease these upper bounds.

Because $Q2^m\equiv Q\pmod L$, $h b_h=h^Q+h^{Q2^m}=0$ on the torus. Concatenating the paths for $j=a$ and $j=a+m$ builds the centralizing pattern $b_hv$. Its length is polynomial and its peak defect count logarithmic. The same holds for any linear combination of translates of a fixed number of such patterns. At most $O(L^3)$ translated paths are needed and each ends with zero syndrome. Local checks themselves also have bounded paths.

## 3. Why there are enough commuting patterns

Use two qubits per cell. In our convention the translates of $(g,f)$ are the X checks and those of $(\bar f,\bar g)$ the Z checks. Thus an X error $(u,v)$ has syndrome $fu+gv$, and a Z error $(u',v')$ has syndrome $\bar g u'+\bar f v'$. This convention can be reached by relabeling the two polynomials.

Let $S$ be the binary span of all checks. For any Lagrangian subspace $D$ of the physical Pauli space, meaning $D=D^\perp$ under commutation,

$$
M=S+(D\cap S^\perp)
$$

is Lagrangian. Indeed $M^\perp=S^\perp\cap(D+S)=M$. The task is therefore to choose $D$ whose commuting part admits the paths in Section 2.

### Local rings and annihilators

After extending scalars to $K=\overline{\mathbb F}_2$, the Chinese remainder decomposition is a product over triples $\lambda$ of $s$-th roots of unity. Each factor is

$$
A_\lambda=K[u,v,w]/(u^Q,v^Q,w^Q),
$$

with coordinates given by the differences of $x,y,z$ from the components of $\lambda$. If $h(\lambda)\ne0$ then $h$ is a unit and $b_h=0$ there. If $h(\lambda)=0$, $h^Q=0$ in the factor and $b_h=h^{Q-1}$ there. For $Q=1$ this is $1$. For $Q>1$ and $\nabla h(\lambda)\ne0$,

$$
\operatorname{Ann}_{A_\lambda}(h)=h^{Q-1}A_\lambda .
$$

Indeed one can replace a coordinate with $h$ by completing its linear part to a basis. Substitution respects the truncation because the $Q$-th power of every element of the maximal ideal vanishes. The invertible linear part generates the whole ring by successive lifting along powers of the nilpotent maximal ideal. The assertion is now just the annihilator of the first coordinate. An identically zero $h$ is handled directly using the unrestricted single-site pattern.

### The choice of $D$

Choose $f$ at a factor where it is a unit, or where it vanishes with nonzero gradient, or whenever $Q=1$. At any remaining factor choose $g$, which is a unit or has nonzero gradient by hypothesis. This rule is invariant under simultaneous squaring of the components of $\lambda$. Hence the sum of the factor idempotents chosen for $f$ is a binary idempotent $e\in R_L$ (the coefficients are fixed by Frobenius). Put $e'=1-e$.

Take $D$ to consist of independent X and Z patterns in the following subspaces:

$$
D_X=(eR_L,e'R_L),\qquad D_Z=(\bar e'R_L,\bar eR_L).
$$

They commute because the pairing between two polynomials $u,v$ is the constant coefficient of $u\bar v$ and $ee'=0$. Each has dimension $L^3$, so $D$ is Lagrangian. On $D_X$, the two summands $fu$ and $gv$ of the syndrome lie in complementary ideals. Both must vanish separately. Similarly on $D_Z$. By the annihilator computation, the allowed X patterns are generated over $R_L$ by

$$
(e b_f,0),\qquad (0,e'b_g),
$$

and the allowed Z patterns by $(\bar e'\overline{b_g},0)$ and $(0,\bar e\overline{b_f})$. For an identically zero polynomial use $1$ for its annihilator generator. Equality of these binary subspaces can be checked after scalar extension since matrix ranks do not change. Each idempotent multiplier simply selects a sum of translations of a zero-syndrome pattern. This proves the path bounds for $M$ and completes the theorem.

## 4. A matrix extension on odd periods

For $Q=1$ the following test also applies to non-bicycle Hamiltonians. Choose one Pauli direction per qubit type, generating an on-site Lagrangian $D$. Suppose the syndrome map on these directions is a square fixed Laurent matrix $A$ of size $q$ and has rank at least $q-1$ at every grid point. Write $h=\det A$. The columns of $\operatorname{adj}A$ have syndromes $h$ times unit patterns. At every zero of $h$ these columns span the kernel, since at least one cofactor is nonzero and the nullity is one. Multiplying by $b_h=1+h^{2^m-1}$ keeps those columns at the zeros and kills them elsewhere. If $h$ vanishes identically simply keep the columns. The product-of-fields decomposition therefore proves generation of $D\cap S^\perp$. Section 1 applies unchanged.

## 5. An infinite-period consequence beyond logarithmic order

The same argument at fixed target accuracy gives $T\le L^{O(1)}\exp(O(m))$ without assuming logarithmic $m$, keeping the smoothness condition if $Q>1$. Indeed each recursive generator has path length at most $O(p^{a+m})$, the number of translations is at most polynomial and $B=O(a+m+1)$. Thus $m=L^{o(1)}$ still excludes every target $\exp(cL^\alpha)$ with fixed $c,\alpha>0$. In particular an architecture using the same fixed polynomials with the claimed lifetime at **every** sufficiently large periodic side length is impossible, even if it could switch between a fixed finite list of pairs depending on the size. The odd subsequence $L=2^m-1$ alone rules it out. Selecting only other periods is a distinct possibility.

## Limits

The argument proves a time upper bound for quantum information. It does not prove complete equilibration of classical degrees of freedom. The period condition controls the cost of the recursion. An odd part of large multiplicative order, paired singularities on repeated-root periods and arbitrary boundary checks require other arguments. The dissipative hypothesis is a positive independent Davies component plus a Gibbs-preserving remainder. A correlated bath lacking such a decomposition is outside the theorem.
