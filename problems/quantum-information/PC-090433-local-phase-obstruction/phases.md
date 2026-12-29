# Excluding a two-value spectrum for arbitrary local diagonal phases

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider the eight-axis code of [Li et al., Section 5.3](https://arxiv.org/pdf/2612.39619#page=49), at $\ell=3$. Use their sufficiently large parameters, taking the odd walking-place parameter $M\ge257$ and $\nu\ge4$. We need the evaluation and injectivity properties checked in [the tensor proof](multi/README.md) and distance tending to infinity for the original code. The residue degrees $m_i=2\nu(M+2i)$ divide $a=[E:\mathbf F_2]$ since the field $E$ contains all the residue fields. Write $Q=2^a-1$.

Let $Z=\ker\delta_2$ and $A=\operatorname{im}\delta_1$ in the pushed-forward complex on the base. The computational strings of the CSS basis are the elements of $Z$, with one equal-amplitude state per coset of $A$. The phases may be products of **arbitrary diagonal functions**, each on bits belonging to a set of base two-faces of diameter at most a fixed constant. Equivalently for our proof each support is in a fixed-radius box about some base vertex. Radii, field and local parameters are held fixed as the tower grows. We place no constraint on how many such factors are used, on their angles or on their dependence on the tower member. A factor on parities of these bits is allowed, provided the union of original bits it reads is in such a box.

**Theorem.** On all sufficiently large members, a code-preserving product of these phases with exactly two distinct logical eigenvalues has eigenvalue ratio $-1$. In particular it cannot act on the whole logical space as a single T tensored with identity in any encoding. Logical phase gates with two values of order four or greater relative to each other are also excluded. No choice of logical computational basis is required in this claim.

The proof has two steps. We transfer vanishing on $A$ to vanishing of certain scalar Fourier coefficients on $Z$. We then show that a nonconstant two-valued function of the stipulated kind must have one of the forbidden coefficients.

## 1. A uniform denominator for the logical phases

Normalize the phase at zero to one. A diagonal operation preserving the code must be constant on each coset, since the logical basis has disjoint supports and only one basis vector supported on each coset. Thus the phase on $A$ is one. Write the normalized phase as
$$
                     \exp(2\pi i F(z)),\qquad
                     F(z)=\sum_p c_p\,p(z),\quad c_p\in\mathbb R,
 \tag{1}
$$
where each $p$ is a binary linear parity of the bits in a single allowed box, evaluated as the integer zero or one. Indeed take real phase representatives for each local factor, subtract their values at zero, and expand on the finite cube of bits. The characters $(-1)^{p(z)}$ form a real orthogonal basis by cancellation on the cube. Using $(-1)^p=1-2p$ and the value at zero gives (1).

Group parities with the same restriction to $A$. Two parities in a group agree on $Z$ for sufficiently large codes. Their difference is a physical Z operator commuting with all stabilizers and supported in at most two boxes of bounded total size. By distance it is a stabilizer, hence trivial as a linear form on $Z$. Here we use the original code before adjoining parity bits. A group with restriction zero can be discarded. Choose one local representative per remaining group and sum its coefficients. This changes no value in (1) on $Z$.

For the independent binary coordinates $u$ of a degree-one cochain, the surviving $p(\delta_1u)$ are distinct nonzero parities, each depending on at most $K_0$ bits of $u$, with $K_0$ uniformly bounded by locality of the coboundary and the fixed local dimensions. Thus $F(\delta_1u)$ is integer-valued. If $c_S$ denotes the coefficient on the parity of the nonempty set $S$ of these bits, the ordinary real multilinear polynomial of this function has coefficient
$$
                  (-2)^{|J|-1}\sum_{S\supseteq J} c_S
$$
on the nonempty monomial indexed by $J$. This follows from expanding the parity as $(1-\prod_{i\in S}(1-2u_i))/2$. Every such monomial coefficient is an integer by inclusion-exclusion of the function values. Taking sets in decreasing size shows $2^{K_0-1}c_S$ is an integer for every surviving set, using $K_0\ge1$. Thus for $h=\max(3,K_0)$ we may use
$$
                \exp(2\pi i f(z)/2^h),\qquad
                f(z)=\sum_p b_p p(z)\pmod {2^h},\qquad b_p\in\mathbb Z .
 \tag{2}
$$
The formula agrees with the physical action on $Z$, satisfies $f|_A=0$, and consists of local summands vanishing at zero. The possibly large $h$ is independent of the tower member. In particular this argument also covers local factors that were given with irrational angles.

## 2. A restriction on every field line

Work in the ring $\mathcal O_h$ and use multiplicative lifts as in [the local relation theorem, Section 5](polynomial.md). For $v\in Z$ and $e$ modulo $Q$ define
$$
          f_e(v)=Q^{-1}\sum_{\lambda\in E^\times}
                             [\lambda]^{-e} f(\lambda v).
 \tag{3}
$$
Here $Q$ is a unit. Project each local summand in (2) separately. Its projected function still vanishes at zero and has character $e$ under field multiplication. Collect summands centered at the same vertex. For $v\in A$ their total is zero since $A$ is $E$-linear. By the [lifted local relation theorem](polynomial.md), for every excluded character $e$,
$$
                             f_e(v)=0\quad(v\in Z).             \tag{4}
$$
There are finitely many characters, so a common tower threshold suffices.

We give a useful sufficient test for exclusion. Identify a nonzero exponent $e$ modulo $Q$ with its integer representative $1,\ldots,Q-1$, and write $S(e)\subset\mathbb Z/a$ for the set of its binary digit positions. Define cyclic distance modulo a positive integer as the smaller of the two distances around the cycle. In referring to distance modulo $m_i$ we project digit positions from $\mathbb Z/a$ to $\mathbb Z/m_i$.

Any one of the following implies exclusion.

1. $e=0$.
2. $|S(e)|>4$.
3. For each of the eight axes some two positions of $S(e)$ have cyclic distance at least $\nu+4$ modulo $m_i$.

To see this, start with a list of at most four powers representing the exponent, with indices taken modulo $a$. Merge two equal powers into one at the next index cyclically until all are distinct. The length decreases at each step and stays positive. As $a>8$, the final set gives a nonzero exponent, with exactly its ordinary binary positions. This proves the first two tests. In the third, each final position has an original ancestor zero to three indices behind it. For a pair of positions the two backward shifts differ by at most three. Thus the original list has a pair at distance at least $\nu+1$ on the indicated axis. This works for every axis and is precisely the exclusion condition of [Section 1](polynomial.md).

## 3. Separating two copies of a digit set

For any nonempty $S\subset\mathbb Z/a$ of size at most four, there exists a shift $J$ such that every pair with one digit in $S$ and the other in $S+J$ has distance at least $\nu+4$ modulo **every** $m_i$. In particular the two copies are disjoint.

For a uniform shift modulo $a$, a specified pair and axis have probability at most $(2\nu+7)/m_i$ of failing this test, since $m_i$ divides $a$. Summing over at most $8\cdot16$ choices gives an upper bound
$$
              \frac{128(2\nu+7)}{2\nu(M+2)}<1
$$
for the displayed parameters. This proves existence. More generally it suffices to have $16\sum_i(2\nu+7)/m_i<1$. The constant 257 is only a convenient sufficient condition.

## 4. A Boolean function on a line forces a missing coefficient

Suppose the normalized logical phase has exactly two values, 1 and another value of order $2^b$ with $b\ge2$. By (2) every phase has order a power of two. Then
$$
                 f(v)=2^{h-b}u\,g(v)\pmod{2^h}\quad(v\in Z)
$$
with $u$ odd and $g$ a nonconstant function to $\{0,1\}$, $g(0)=0$. We make no linearity assumption on $g$. Choose a cocycle $v$ with $g(v)=1$. For the function $\lambda\mapsto g(\lambda v)$ on $E^\times$, take the coefficients
$$
       A_e=Q^{-1}\sum_{\lambda\in E^\times}[\lambda]^{-e}g(\lambda v)
                   \quad\text{in }\mathcal O_2 .
$$
Every excluded $A_e$ is zero. Indeed (4) gives zero modulo $2^h$ after multiplying the corresponding coefficient by $2^{h-b}u$. This forces zero modulo $2^b$ and hence modulo four.

The functions $\lambda\mapsto[\lambda]^e$ give Fourier inversion over this ring. Their sum over $\lambda$ is zero for any nonzero character, by multiplying the argument by a field element on which the character differs from one by a unit. Equivalently one may sum the geometric series over a generator of the finite field's multiplicative group. Consequently some $A_e$ is a unit, since $g(v)=1$. The reductions of the coefficients modulo two satisfy
$$
                   \overline A_{2e}=\overline A_e^2
$$
by squaring the function with binary values. Also $g^2=g$ over $\mathcal O_2$, so for all exponents $f'$ we have
$$
                         A_{f'}=\sum_{b'+c'=f'}A_{b'}A_{c'} .   \tag{5}
$$
All exponent sums here are modulo $Q$.

Choose a unit coefficient $A_e$ whose digit count $d=|S(e)|$ is largest among units. Then $1\le d\le4$, since character zero and larger digit counts are excluded. Use the shift from Section 3 with $S=S(e)$ and set $e'=2^J e$, $f'=e+e'$. Multiplication by $2^J$ rotates the digits, so $A_{e'}$ is also a unit. The digits of $f'$ are precisely the disjoint union of the two copies of $S$ and there are $2d<a$ of them. Thus $f'$ is excluded by test 3 and $A_{f'}=0$.

Consider the right-hand side of (5).

* A diagonal summand has $b'=c'$ and $2b'=f'$. Its digit count is $2d$, since division by two rotates the digits. Its coefficient is a nonunit and its square is zero modulo four.
* Distinct summands occur in unordered pairs with contribution $2A_{b'}A_{c'}$. This is zero modulo four unless both coefficients are units.
* If both are units, they have at most $d$ digits each. To reach $2d$ digits in their sum they must have exactly $d$ digits each with no carry, by the merging argument in Section 2. They therefore partition the two digit sets. Any set using digits from both copies passes test 3 and cannot have a unit coefficient. The only unordered pair left is $\{e,e'\}$.

The entire right side is consequently $2A_e A_{e'}\ne0$ in $\mathcal O_2$, contradicting $A_{f'}=0$. This proves the theorem.

## Interpretation

The argument uses only two distinct eigenvalues. Changing the isometry from the abstract logical register to the entire code space cannot change them. It also applies when the two eigenspaces have unequal multiplicities. The proof permits an arbitrary global phase, arbitrary binary stalk bases and adjoining local parities as computational bits with the same amplitudes. Restricting to a chosen subspace before asking for the two-value action changes the premise. In particular this result is consistent with the selected logical bits and frozen complementary bits in [Li et al., equations (5.59)–(5.60)](https://arxiv.org/pdf/2612.39619#page=51).
