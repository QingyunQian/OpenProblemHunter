# Linear lower bounds at fixed Pauli period

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

## Statement and comparison

We use the strict four-phase Pauli convention of [PC-90447, proposal #3552](https://github.com/OpenRSI-Foundation/physics-commons/issues/3552). Write $D(U)=\operatorname{diag}(I,U)$ and $m(U)=\min\{j\ge0:U^{2^j}\in\mathcal P\}$. The quantity $L(n,k,m)$ maximizes the finite level of $D(U)$ over $n$-qubit $U\in\mathcal C_k$ of periodicity $m$. The parameter $k$ is a ceiling.

[Y. Zhang, Theorem 1](https://yuxuanzhang1995.github.io/assets/pdf/agentic/controlled-hierarchy-fixed-period-v1.pdf) already proves unboundedness at every fixed $k\ge3,m\ge2$, with a logarithmic lower bound. That work also gives a terminating determination for finite parameters. We address growth in the width. Our essential change is to generate a long orbit on **bit strings** by reversible computation, and to expose that orbit only after control. A permutation of the individual wires would need exponentially many wires for an orbit of this power-of-two length.

**Theorem.** Let $r\ge2$, $g=3r-4$, $M=2^{\lceil\log_2(2g)\rceil}$, $w=2M+8r-9$ and $e=r+\log_2 M$. Then

$$
\begin{aligned}
 L(n,k,m)&\ge e+4 &&(k\ge4,\ m\ge2,\ n\ge 4w+1),\\
 L(n,k,m)&\ge e+5 &&(k\ge3,\ m\ge3,\ n\ge16w+1).
\end{aligned}
$$

In particular $w<32r$. For all sufficiently large $n$ one can take $r=\lfloor(n-1)/128\rfloor$ or $\lfloor(n-1)/512\rfloor$ respectively. This proves $\Omega(n)$ in both regimes. The targets at the base periods are permutation gates. All registers count towards $n$, including clocks, samples and scratch space. Nothing in the hierarchy arguments assumes initialized ancillas. Initialization only selects a point of a permutation orbit. We do not settle sharp growth or improve the logarithmic bound here for $(k,m)=(3,2)$.

## 1. Two involutions that count

Products act right to left. We construct two involutions $A,B$ on $w$ bits whose product $P=AB$ has a point of period $2^e$. Each involution will be a quadratic shear after its own linear change of coordinates.

**Program.** Use $2r-1$ memory bits, consisting of an enable bit $u$, bits $b_0,\ldots,b_{r-1}$ in increasing significance, and carries $c_2,\ldots,c_{r-1}$. Set $c_1=b_0$ as an alias. All additions below are XOR. Use the following list of $g$ gates, each of the form $y_d\gets y_d+y_i y_j$ with neither source equal to the destination.

1. For $i=2,\ldots,r-1$ in increasing order, add $c_{i-1}b_{i-1}$ to $c_i$.
2. For $i=r-1,\ldots,1$ in decreasing order, add $u c_i$ to $b_i$, then, if $i\ge2$, add $c_{i-1}b_{i-1}$ to $c_i$.
3. Add $u^2$ to $b_0$.

With $u=1$ and zero carries this increments modulo $2^r$ and restores the carries. Each uncomputation precedes modification of its sources. In the order $u,b_0,b_1,c_2,b_2,\ldots,c_{r-1},b_{r-1}$ every gate uses only earlier sources. This last property is independent of initialization.

**Clock.** Take two rings $h=0,1$ of $M$ bits, indexed modulo $M$. Let $B$ permute clock positions by $j\mapsto-j$ and $A$ by $j\mapsto1-j$. Thus $P$ advances both rings by one. Follow the orbit with one mark on each ring at $t+h$ before tick $t$.

Any Boolean function of $t\bmod M$ on that orbit is the restriction of a linear form in the clock bits invariant under the reflection of $B$. In fact on ring $h$ the invariant forms realize singleton indicators at the fixed points of $t\mapsto-t-2h$, and the sum of the two singleton indicators on each two-point orbit. The two reflections generate translation by 2. Their graph therefore has the even and odd classes as connected components. The vertices $0$ and $-1$ are fixed by the respective reflections. Adding edge sums along a path from one of them yields each desired singleton. In particular choose an invariant form $\lambda_j$ for ticks $2j,2j+1$ for each program gate $0\le j<g$.

**Sample and write.** Give gate $j$ two distinct private sample bits $x_j,x'_j$. For its sources $i,i'$ and destination $d$, simultaneously over the list, define
$$
 B:\quad x_j\gets x_j+\lambda_j y_i,\qquad x'_j\gets x'_j+\lambda_j y_{i'},
 \qquad
 A:\quad y_d\gets y_d+\sum_{j:\,d_j=d} x_jx'_j .
$$
The memory assignment is once per destination. Each operation also performs its own clock reflection. Other coordinates stay fixed. $B$ is involutive by invariance of the forms and $A$ is involutive because it fixes the samples. On the selected orbit start with zero samples. Tick $2j$ samples the two sources and executes gate $j$. Tick $2j+1$ clears both samples before the write because neither source was changed. The remaining ticks only advance the clock. Thus a full clock revolution realizes one increment. Returning the clock requires a multiple of $M$ ticks, and then returning the memory requires a multiple of $2^r$ revolutions. The width is $2M+(2r-1)+2g=w$.

## 2. Level accounting

An update $(v,z)\mapsto(v,z+f(v))$ with Boolean coordinates of degree at most $d$ is in $\mathcal C_{d+1}$ for $d\ge1$. Conjugating by Hadamards on the updated bits gives the sign $(-1)^{z\cdot f(v)}$. A sign of Boolean degree at most $s\ge1$ is in $\mathcal C_s$ by induction, since conjugating any Pauli takes a finite difference of the sign polynomial and multiplies by a Pauli. Affine signs are Paulis. We use only the elementary facts that Pauli multiplication preserves each level and that Clifford multiplication on either side preserves membership at levels at least two. Both follow by induction from the defining Pauli conjugations.

For a transposed clock pair $(p,q)$ use coordinates $(p+q,p)$. Its reflection adds $p+q$ to $p$. Invariant linear forms depend only on unchanged sums and fixed coordinates. Hence $A$ and $B$ separately have the shear form with $d\le2$. Conditioning the entire shear on a bit multiplies all increments by that bit, increasing the degree by at most one. In each round we may combine several such shears on disjoint banks with a common unchanged selector. Their concatenated increments are still functions only of unchanged inputs. We do not use closure of higher levels under products.

## 3. Short targets with long relative half-powers

Use one selector $a$ and $h$ banks. Write $U_a$ for the target restricted to selector $a$. One application operates on every bank by its designated map, then moves its contents from bank $j$ to $j+1\bmod h$. Lists are in chronological order for contents starting in bank zero. Put $q=h/2$.

**Four banks, $k\ge4$.** Take $h=4$ banks of width $w$ with list
$$
 (A^a,\ B^a,\ B^a,\ A^a).
$$
The update is a single combined degree-at-most-three shear in bank-adapted coordinates followed by a Clifford wire rotation, so $U\in\mathcal C_4$. Starting at zero the half-tour acts by the identity for $a=0$ and by $BA=P^{-1}$ for $a=1$.

**Eight banks, $k\ge3$.** Take $h=8$ banks of width $2w$. Let $S$ exchange the two halves of a bank and let $J(x,y)=(Ax,By)$. Use
$$
 (S^a,\ J,\ S^a,\ J,\ J,\ S^a,\ J,\ S^a).
$$
The selected swap is a quadratic shear using the sums of swapped bits. The unconditional $J$ is also a quadratic shear in adapted coordinates. Thus $U\in\mathcal C_3$. From bank zero the half-tour acts by $J^2=I$ for $a=0$ and by $(JS)^2=(AB,BA)$ for $a=1$.

Each list is a palindrome of involutions, so a whole tour is identity, including for every cyclic starting position by conjugacy. $U^h=I$ and $U^q$ moves bank contents nontrivially. These permutations fix the all-zero string, while the only unsigned Pauli permutation doing that is identity. Thus $m(U)=\log_2 h$. The ratio $R=U_1^q(U_0^q)^{-1}$ preserves each bank. On bank $q$ it acts by the specified relative half-tour from bank zero. In particular $R$ has a point of exact period $2^e$, using zero in all inactive registers. For eight banks the unused half stays at the all-zero fixed point.

## 4. Why control stays in the hierarchy

A finite 2-group containing the Paulis lies in the hierarchy. Its lower central series terminates, and every successive commutator with a Pauli descends a step. The commutator test follows by writing $VQV^\dagger=[V,Q]Q$ and inducting from the identity.

Here is a common 2-group, including on inputs away from the selected orbit. Within a width-$w$ register put clocks first. On clocks take the binary translations extended by simultaneous dihedral permutations of the two rings. This is a 2-group since $M$ is a power of two. Arrange memory bits as in section 1 and insert each pair of samples immediately before its destination. All remaining updates are triangular, adding functions of earlier bits only. Allow arbitrary such functions. This group is built one bit at a time by extending the earlier group by an elementary abelian group of Boolean functions, and includes all bit flips.

Take independent copies for all registers and allow, in the eight-bank case, independent bank-internal swaps, then the cyclic bank shift. These permutation extensions have power-of-two order. On the two leading bits (outer control and selector) allow translations, with independent copies of the bank group in each of the four branches. This semidirect product contains $D(U)$ and all bit flips. Finally allow all diagonal phases valued in fourth roots of unity, normalized by the permutations. This includes the full strict Pauli group and proves finite membership. It does not require that the separate shear coordinate changes in section 2 be common.

## 5. Lower bound and padding

Let $\Delta_j V=V X_j V^\dagger X_j$ on a bit $j$. If $V\in\mathcal C_s$ with $s\ge2$, then $\Delta_j V\in\mathcal C_{s-1}$. Derivatives of Paulis remain Paulis. Write $b$ for the outer control. For $t\ge1$,
$$
 \Delta_b^t D(U)=\operatorname{diag}(U^{-2^{t-1}},U^{2^{t-1}}).
$$
For $t=\log_2 h$ this is $I\otimes U^q$. Taking $e$ further derivatives on $a$ leaves, apart from the idle outer wire, the blocks $R^{-2^{e-1}}$ and $R^{2^{e-1}}$. They act nontrivially by the orbit in section 3. This derivative fixes zero and is an unsigned permutation, so is not a Pauli. The original gate therefore has level at least $\log_2 h+e+2$.

For $m>\log_2 h$ multiply the target by $\exp(i\pi/2^{m+1})$. At exponent $2^m$ the result is $iI$. At the preceding power it is $e^{i\pi/4}I$, outside the strict Pauli group, which also excludes every earlier power. The extra branch phases disappear upon the first selector derivative. Extending the diagonal phase group to $2^{m+2}$-th roots preserves the finite 2-group argument. Identity padding leaves all tests valid. This proves the theorem.

## Scope and references

This advances the lower bound in the finite-width question and gives a quantitative refinement of the negative answer to the dimension-independent question. The counter uses two layers per tick and $M$ ticks per increment only to witness a permutation order. Those iterations are not part of the circuit defining the target. For the earlier controlled Clifford setting see [Xu and Wang](https://arxiv.org/abs/2602.22201). For fixed-period unboundedness and a general finite algorithm see [Zhang, working paper v1](https://yuxuanzhang1995.github.io/agentic-research/controlled-gates-at-fixed-pauli-period/). The proof above is self-contained.
