# PC-10471 · Two-block restrictions and isolation of the Pauli triple

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** In dimension $2p$ the usual three bases cannot gain even one common unbiased vector within a class allowing arbitrary relative phases and signed roots of unity of arbitrary $p$-power order in each half. The obstruction applies to more general triples and to $2p^n$. In two residue classes of primes a single pair of columns suffices for a stronger obstruction. A separate estimate permits arbitrary complex phases and gives an explicit isolation radius for the Pauli triple. The existence of an unrestricted fourth basis for some $p\ge5$ remains open.

## 1. An obstruction for a whole triple

Fix an odd prime $p$, $q=p^n$ with $n\ge1$, and write $\mathcal E=\bigcup_{a\ge1}\{\pm\zeta_{p^a}^j:j\in\mathbb Z\}$. Split the $2q$ coordinates into two equal blocks. Disregarding global phases, consider unit vectors
$$
 x(u,v;c)=\frac1{\sqrt{2q}}\binom{u}{c\,v},\qquad
 u,v\in\mathcal E^q,\quad |c|=1 .
$$
The relative phase $c$ is unrestricted. A basis of paired columns has the form
$$
 \frac{1}{\sqrt{2q}}
 \begin{pmatrix}H&H\\ KD&-KD\end{pmatrix},\qquad
 D=\operatorname{diag}(c_1,\ldots,c_q),
 \quad H^\dagger H=K^\dagger K=qI,
$$
where $H,K$ have entries in $\mathcal E$. The two matrices may differ. In particular the vectors need not be product states in the $2$ by $q$ splitting.

**Theorem 1.** Suppose $B_1,B_2$ are mutually unbiased paired bases in the same split and $B_1$ has $D=c_0 I$. The phases of $B_2$ may vary freely from pair to pair. No $x(u,v;c)$ is unbiased to both bases. Hence a fourth basis alongside the coordinate basis and these two cannot contain even one such column.

For instance in dimension $2p$, take $B_1$ with $H=K=(\zeta_p^{jk})_{jk}$, $D=I$. For $B_2$ take both blocks equal to $(\zeta_p^{j^2+jk})_{jk}$ and $D=iI$. Fourier orthogonality and quadratic Gauss sums verify the hypotheses. Applying the same coordinate permutation or diagonal unitary to all the bases and the candidate transports the obstruction, including to entangled examples.

**Arithmetic.** Work in $L=\mathbb Q(\zeta)$, $\zeta=\zeta_{p^a}$, with $a$ large enough for the finitely many entries from $\mathcal E$. Put $R=\mathbb Z[\zeta]$ and $\pi=1-\zeta$. Reduction modulo $\pi$ gives $\mathbb F_p$ since $\Phi_{p^a}(1)=p$. Also $p$ is a unit times $\pi^e$ for $e=\varphi(p^a)$, by the product of $1-\zeta^j$ over units $j$ modulo $p^a$. Each quotient $(1-\zeta^j)/(1-\zeta)$ is a unit by taking an inverse exponent modulo $p^a$. Thus the order $v_\pi$ of divisibility by $\pi$ is additive on products and extends to $L^\times$ by subtraction. Finiteness for a nonzero integral element follows by taking the field norm. Complex conjugation acts trivially on the residue field and $\bar\pi/\pi=-\zeta^{-1}$, so
$$
 \frac{\bar A}{A}\equiv (-1)^{v_\pi(A)}\pmod\pi\qquad (0\ne A\in L). \tag{1}
$$
All congruences of fractions are in the local ring at $(\pi)$.

**Overlap lemma.** If $A,B\in R$ and $|A|^2+|B|^2=2q$, then either a summand vanishes or $v_\pi(A)=v_\pi(B)$. In the latter case, for any phase $z$ such that
$$
 |A+zB|^2=|A-zB|^2=2q, \tag{2}
$$
we have $z^2\in L$ and $z^2\equiv-1\pmod\pi$.

Indeed, if both are nonzero and the valuations differ, the smaller valuation is $ne/2$, by taking the valuation of the sum. Then $t=A\bar A/q$ belongs to $R$ by the unit formula for $p$. Every embedding commutes with conjugation, so every conjugate of $t$ is strictly between $0$ and $2$. The algebraic integer $t-1$ has all conjugates of modulus less than one, hence is zero by its integral norm. But $t=1$ would give equal valuations. Finally (2) gives
$$
 z^2=-\frac{A\bar B}{\bar A B} ,
$$
and (1) gives its residue. This argument handles phases $z$ with no initial algebraicity assumption.

**Proof of Theorem 1.** If a vector $x(u,v;c)$ is unbiased to all columns of a paired basis, put $A_j=H_j^\dagger u$, $B_j=K_j^\dagger v$, where $H_j,K_j$ are columns. For pair $j$ we have (2) with $z=c/c_j$. Adding the two equations gives $|A_j|^2+|B_j|^2=2q$. There must be a pair for which $A_j B_j\ne0$. Otherwise every $|A_j|^2$ is either $0$ or $2q$, contradicting $\sum_j |A_j|^2=q^2$ since $q$ is odd.

Apply this to $B_1$ and the proposed vector, and separately to $B_1$ and every positive-sign column of $B_2$ with phase $d_j$. By the overlap lemma, $(c/c_0)^2$ and every $(d_j/c_0)^2$ belong to $L$ and reduce to $-1$. Consequently every $(c/d_j)^2$ reduces to $+1$. Applying the same argument to the proposed vector against $B_2$ forces at least one of these residues to be $-1$, a contradiction.

## 2. Two columns suffice when 2 is a quadratic nonresidue

**Theorem 2.** For $p\equiv3,5\pmod8$ enlarge the allowed entries of $u,v$ to **any** modulus-one numbers in $\bigcup_a\mathbb Q(\zeta_{p^a})$. Fix a single pair $x(u_0,v_0;\pm c_0)$ of this type. Two vectors of the enlarged type, each unbiased to both members of that pair, cannot be mutually unbiased. This applies even if no other columns of the bases have the stated form.

**Proof.** Use a common field $L$ as above. Take $G=(\sum_{j\bmod p}\zeta_p^{j^2})^n$, so $G\bar G=q$ by the change of variables $(j,k)\mapsto(j-k,j+k)$ in the squared Gauss sum. No $C\in L$ has $C\bar C=2q$. Otherwise $C/G$ has valuation zero and its residue squared is 2, impossible by the supplementary law for the Legendre symbol.

In fact if $A,B\in L$ satisfy $|A|^2+|B|^2=2q$, they must both be nonzero with equal valuations. If they have different valuations, divide by $G\bar G$ and reduce. The term of lower valuation then supplies a square root of 2, while the other vanishes. Hence the residue conclusion in (2) holds without an integrality assumption.

Against the fixed pair this forces the squared phase ratios of both vectors relative to $c_0$ to reduce to $-1$. Thus their relative phase $w$ satisfies $w^2\in L$, $w^2\equiv1\pmod\pi$. If the two vectors were mutually unbiased, their block inner products $A,B\in L$ would obey $|A+wB|^2=2q$. Write
$$
 R_0=2q-|A|^2-|B|^2=w\big(\bar A B+w^{-2}A\bar B\big).
$$
If $R_0\ne0$, the bracket is nonzero in $L$, forcing $w\in L$, contrary to the impossibility of $C=A+wB$ above. If $R_0=0$, the opposite sign also satisfies (2), forcing $w^2\equiv-1$. Both cases are impossible.

## 3. Explicit local rigidity without any entry restrictions

Here $d$ can be any squarefree integer at least two, including every $2p$. Write $X|j\rangle=|j+1\rangle$, $Z|j\rangle=\exp(2\pi i j/d)|j\rangle$. Let $B_i$ be the three eigenbases of $X,Z,XZ$, respectively. The powers along their three Weyl lines span the corresponding diagonal algebras and the traceless parts are orthogonal, so they form a mutually unbiased triple. Indeed, the powers through order $d-1$, including the identity, are trace-orthogonal within each line and all nonidentity powers from distinct lines are trace-orthogonal.

**Theorem 3.** Use normalized Frobenius norm $\|T\|_2^2=\operatorname{Tr}(T^\dagger T)/d$. Given any other mutually unbiased triple, minimize
$$
 \delta^2=\sum_{i=1}^3\|U_i-I\|_2^2
$$
over unitary maps $U_i$ sending the $i$th reference basis onto its target, allowing a common unitary on all targets and arbitrary phases, column permutations and basis relabeling. Either $\delta=0$ or
$$
 \delta\ \ge\
 \left(\frac{12(d^2-1)}{\sin^2(\pi/d)}+\frac d4\right)^{-1/2}. \tag{3}
$$
In particular any exact triple closer than this is equivalent to the original one. This controls deformations of all three bases simultaneously. It does not test arbitrary fourth vectors at the original triple.

**Proof.** The minimum exists by compactness. Write $U_i-I=E_i+iH_i$ with $E_i,H_i$ Hermitian. Differentiating the objective under common left multiplication by $e^{itT}$ and individual right multiplications diagonal in $B_i$ gives
$$
 \sum_i H_i=0,\qquad \operatorname{diag}_{B_i}H_i=0.
$$
Indeed minimization is maximization of the sum of the real traces, and the derivatives are minus the trace pairings with $H_i$. Also $E_i=-(U_i-I)^\dagger(U_i-I)/2$.

For nonidentity Weyl operators $P,Q$ on lines $i,j$ respectively, $i\ne j$, write $V=U_i^\dagger U_j$. Mutual unbiasedness implies $\operatorname{Tr}(PVQV^\dagger)=0$ and $\operatorname{Tr}(PQ)=0$. Putting $x_i=\|U_i-I\|_2$, write $V-I=i(H_j-H_i)+R$. The normalized trace norm of $R=E_i+E_j+(U_i-I)^\dagger(U_j-I)$ is at most $(x_i+x_j)^2/2$ by Cauchy–Schwarz. Since $\|V-I\|_2\le x_i+x_j$, expansion of the trace equation gives
$$
 \left|\operatorname{Tr}\big([Q,P](H_j-H_i)\big)/d\right|
 \le 2(x_i+x_j)^2\le4\delta^2 .
$$
Here the two linear remainder terms cost at most $(x_i+x_j)^2$ together, and the quadratic term costs at most the same.

Fix a nonzero Weyl label $(u,v)\bmod d$. Write $h_i=\operatorname{Tr}(X^u Z^v H_i)/d$ and $(t_1,t_2,t_3)=(v,u,u-v)$. If $t_i=0$ then $h_i=0$ by diagonality of the Weyl operator in $B_i$. For each pair of lines there is a unique decomposition of the label as a sum of labels on those lines. Their symplectic determinant is $\pm t_i t_j$. Whenever $t_it_j\ne0\bmod d$, the two corresponding Weyl operators have commutator equal to $X^u Z^v$ times a scalar of modulus at least $2\sin(\pi/d)$. Thus on each such edge
$$
 |h_i-h_j|\le 2\delta^2/\sin(\pi/d)=:b.
$$
The graph on indices with $t_i\ne0$ is connected. For each active $i$, squarefreeness gives a prime dividing $d$ where $t_i$ is nonzero. At least one other $t_j$ is nonzero at that prime by the displayed linear relation. There are at most three vertices and no isolated vertex. Since $\sum_i h_i=0$, each $|h_i|\le b$ by averaging the differences along this graph, even for the endpoints of a three-vertex path.

Weyl Parseval now gives $\sum_i\|H_i\|_2^2\le3(d^2-1)b^2$. Moreover $\sum_i\|E_i\|_2^2\le d\delta^4/4$ from the singular values of $U_i-I$. Adding and using $\delta^2=\sum_i(\|E_i\|_2^2+\|H_i\|_2^2)$ proves (3).
