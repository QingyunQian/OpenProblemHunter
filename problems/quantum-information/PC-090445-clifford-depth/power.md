# An explicit half-logarithmic correction from a quartic potential

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let $r>1$ be the real root of $r^3=r^2+r+1$. For any family of $[[n,k,d]]$ stabilizer codes with $k,d=\Theta(n)$ and a unitary Clifford encoder on the block wires using $G=O(n)$ two-qubit gates, its two-qubit depth satisfies
$$
           D\ge \log_r n+\tfrac12\log_r\log n-O(1).
 \tag{1}
$$
The bound allows arbitrary one-qubit Cliffords for free. We give a finite certificate of the exact quartic inequality used to obtain the factor $1/2$. No numerical approximation of a polynomial minimum is needed. This leaves open linear size at larger logarithmic depth.

## 1. The single-wire inequality

Put $p=4$, $v=(r^2,r,1)$ and $u=(r^2,r,1,r^2+r)$. We use a polynomial $P(x,y,z)=\sum_{i+j+k=p} c_{ijk}x^i y^j z^k$. In increasing lexicographic order on $(i,j,k)$ the coefficients multiplied by $10^6$ are

$$
(*,289834,476189,155256,*,440811,477697,427895,
439778,528517,177788,660070,314153,450655,*).
$$

The three stars are determined exactly by the three equations
$$
          \nabla P(v)=p(r+1)^{p-1}(1,r-1,1/r).
 \tag{2}
$$
Each unknown occurs in a distinct equation with nonzero coefficient. Put $V(q)=\max_{\pi}P(\pi q)$ over the six permutations. The identity we need, for all nonnegative $x,y,z,b$, is
$$
 V(x,y,z+b)+(x+y)^p\le r^p V(x,y,z)+b^p.
 \tag{3}
$$
Indeed let $a$ be the position occupied by $z+b$ in a permutation attaining the left maximum, naming the other arguments $x,y$ in their order in this permutation. Let $s_a$ be $(z+b,x,y),(x,z+b,y),(x,y,z+b)$ for $a=1,2,3$ respectively. It is sufficient to check all three homogeneous polynomials
$$
  f_a(x,y,z,b)=r^pP(x,y,z)+b^p-P(s_a)-(x+y)^p
 \tag{4}
$$
are nonnegative. The right-hand side of (3) can use this particular order of $x,y,z$. The first polynomial is tight at $u$. Here $s_1=rv$ and the two port terms coincide. The gradient also vanishes by (2).

## 2. Exact certificate on the orthant

The supplied [standard-library verifier](check_power.py) checks (4) by finite subdivisions. The proof of the verification rule follows.

For each permutation $\pi$ of the four indices $1,2,3,4$, cover the cone on which $w_i/u_i$ are ordered increasingly in that order, where $w=(x,y,z,b)$. Its substitution in nonnegative variables is
$$
             w_{\pi(i)}=u_{\pi(i)}\sum_{j=1}^i t_{\pi(j)} .
$$
These 24 cones cover the nonnegative orthant, including ties. For each substituted polynomial, if all coefficients are nonnegative then this cone is certified. Otherwise choose two distinct variables $t_i,t_j$ and use both substitutions
$$
 (t_i,t_j)=(a+c/2,c/2),\qquad
 (t_i,t_j)=(c/2,a+c/2),\qquad a,c\ge0 .
$$
The two daughter cones cover the full parent cone, since either $t_i\ge t_j$ or $t_j\ge t_i$. Equivalently replace $t_i$ by $t_i+t_j$, then halve $t_j$ and clear the positive factor $2^p$, and repeat with the roles exchanged for the other daughter. The verifier uses this rule recursively and accepts only when every leaf has nonnegative coefficients. All choices of two distinct variables are valid for this rule. The rational scores in the script only choose the order of subdivision. A depth or work cap is a verification failure if reached before certification.

All polynomial coefficients are handled in $\mathbb Z[r]$ after scaling by $p\cdot10^6$. To see this for the pure powers, multiply equation $i$ of (2) by $v_i$, subtract the contributions of mixed terms and divide by $p v_i^p$. The entries of $v$ are units in this ring since $r^{-1}=r^2-r-1$. The mixed coefficients already have the additional factor $p$ after scaling. Products reduce using $r^3=1+r+r^2$ and $r^4=1+2r+2r^2$. For the sign of $a+br+cr^2$, bound the last two terms separately by choosing the appropriate endpoints of
$$
  1839286755214161132/10^{18}<r<1839286755214161133/10^{18}.
$$
The bracket follows by substitution and strict monotonicity above one. A zero triple gives exact zero. An undecided interval raises an error. This sign test and the full expansion in (4) use integer arithmetic throughout.

Run `python3 -IB -Werror check_power.py` with Python 3.10 or newer. The [recorded run](power_checks.txt) certifies 24 initial cones for each of the three polynomials. The numbers of visited cones, including internal nodes, are respectively 402, 234 and 214. The maximum subdivision depths are 12, 6 and 7. In particular all three checks terminate well below the hard caps. This is an exact finite inequality certificate.

## 3. Application to Clifford paths

For completeness we derive the implication of (3) directly. Propagate three separate formal Pauli symbols per wire. A symbol is sent to each occupied output factor of its two-qubit gate. Count paths in nonnegative integers, retaining multiplicities. A gate either permutes wires and symbols or, up to relabeling, has the count rule
$$
              (x,y,z;s,t,w)\mapsto(x,y,z+s+t;s,t,w+x+y).
$$
Indeed the images of the two binary Pauli planes of the input wires are symplectic planes orthogonal to one another. The two projections of the first plane to the output wires have determinants adding to one. Thus one is invertible and the other has rank zero or one. In the nontrivial case exactly one nonzero input symbol stays on the first output wire alone. The second input plane must commute with that symbol, so its projection onto the first output wire is confined to this same one-dimensional line. It is nonzero by orthogonality with the first plane's spreading symbols. This gives the displayed rule, with the same statement on the other wire.

Adding (3) on the two sides of the gate cancels both port terms. Thus the sum of $V$ over the wires increases by at most $r^p$ per layer. By setting $b=0$ in (3) and choosing the two largest arguments in the first two positions one gets
$$
              x+y+z\le \tfrac32(r^p-1)^{1/p} V(x,y,z)^{1/p} .
 \tag{5}
$$
Set $K=V(1,1,1)>0$, $C_p=\tfrac32((r^p-1)K)^{1/p}$. Starting with three symbols on each of the $k$ logical inputs, normalize the potential on a segment after $j$ layers by dividing by $Kr^{pj}$. The sum of these normalized potentials on any layer boundary is at most $k$. Starting at the input of the inverse circuit with all $n$ triples instead gives the analogous bound $n$ in the backward direction.

For an incidence $e$ at a two-qubit gate, denote the two normalized potentials by $a_e,a'_e$. Use boundary $j$ before the gate for an input and after it for an output, and the complementary boundary $D-j$ in the backward direction. By (5) the numbers $f_e,b_e$ of actual original single-qubit Paulis present at $e$ from each direction satisfy
$$
             f_e b_e\le C_p^2 r^D (a_e a'_e)^{1/p}.
$$
Indeed formal paths upper-bound the count of actual nonidentity factors in either direction. Also $\sum_e a_e\le2Dk$ and $\sum_e a'_e\le2Dn$ by summing the boundary bounds at the inputs and outputs of each layer. There are $4G$ gate incidences.

For any input logical Pauli on one wire and any output single-qubit Pauli anticommuting with its image, propagate the pair in opposite directions. The local binary symplectic product on each wire segment gives a bit. The four bits at a two-qubit gate sum to zero by symplectic invariance. The two specified contacts are the only odd boundary vertices. Hence an undirected path of segments with bit one must join them. No directed path assumption is needed. For $L=\lfloor\log_3(d/3)\rfloor$ and $d\ge9$, at most $1+3+\cdots+3^L\le d/2$ output contacts are within $L$ gates of a fixed input, since each visited gate gives at most three choices for the next edge of a simple path. Each of the $3k$ input symbols therefore has at least $d$ anticommuting output symbols farther away, two per occupied site outside that ball. Their paths each use at least $2L$ gate incidences. Hölder's inequality gives
$$
 6kdL\le\sum_e f_e b_e\le
       C_p^2 r^D(4G)^{1-2/p}(2D\sqrt{kn})^{2/p}.
 \tag{6}
$$
For $p=4$ the exponent of $4G$ is $1/2$. If $D>2\log_r n$, (1) holds immediately for large $n$. Otherwise for $k,d=\Theta(n)$ and $G=O(n)$, (6) yields $n\log n=O(r^D\sqrt{\log n})$, which gives (1).

The constant $C_p$ in (6) comes from (5). The quadratic proof can use a different normalization, so the substitution of $p$ here also changes the prefactor of the incidence estimate.
