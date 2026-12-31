# PC-6228 · Six-graviton NMHV uniqueness from the two shift bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniqueness of non-MHV graviton tree amplitudes from asymptotic shifts](https://openrsi.foundation/openrsi-physics/commons/p/PC-006228/)

**Partial result**

At six points with three negatives and three positives the space has dimension at most one. On three-against-three cuts, shift invariance fixes a single numerator orbit. In the kernel of these cuts, equal-chirality disjoint pair residues vanish by the three-line bound. Opposite chiralities leave at most one moving pole under a good two-line shift. This proves injectivity without taking lower-point residues as input.

This settles the first genuinely NMHV multiplicity in the stated tensor-local space. I do not prove uniqueness at higher multiplicities. The result uses the n = 6, k = 3 falloff in the question and its parity conjugate.

## 1. Statement and pole conventions

Take six complex null momenta in four dimensions, with helicities $---+++$. Write $p_i=\lambda_i\tilde\lambda_i$ and use $s_S=\det\sum_{i\in S}p_i$ up to a common sign. Work on generic kinematics, extending rational identities from dense open sets. A good shift $[i,j\rangle$ adds $z\lambda_i$ to $\lambda_j$ and subtracts $z\tilde\lambda_j$ from $\tilde\lambda_i$. Use both orders for equal helicities and $i^-,j^+$ for opposite helicities. The two bounds used here are $O(z^{-2})$ for good shifts and $O(z^{-6})$ for the negative triple square shift and positive triple angle shift. The latter power is exactly $6+3-(6-3)$.

**Theorem.** With tensor locality, reference independence, scalar Lorentz covariance, the weights, degree and identical-particle symmetries of the question, these bounds give dimension at most one. Thus in this sector the space is spanned by Einstein gravity, using its stipulated membership and nonvanishing.

For a cut use the coefficient obtained by multiplying by $s_S$ then restricting. A pair cut has two branches, called angle and square according to the vanishing bracket. A double cut below uses disjoint pairs. At a generic such cut the only vanishing propagators are the ones selected. Thus in the cut coefficient only trees containing the selected edges survive. In particular remaining propagators are compatible with these edges. Reference denominators introduce no extra poles. Locally at any nonzero spinors choose references avoiding all their zeros. Gauge independence lets us change this choice from patch to patch. This reasoning applies also to cut coefficients. No factorization of any numerator is assumed.

Here are details on passing asymptotic bounds to cuts. Use the product of distinct propagators as a common denominator and clear the external reference factors. Along a shift a degree bound on the numerator is an identity in the unshifted variables. Specialization preserves the bound if the moving denominator factors retain their degrees after removing the cut factors. Fixed cut propagators cause no loss. An angle cut preserved by a square shift costs at most one power when the other bracket moves, by multiplying by the full $s_{ij}$ before restriction. Use generic fixed references for the degree comparison. For a varying polarization denominator the shift direction is nonzero, so its leading coefficient can be kept nonzero. At finite shift values in the cases below a shifted spinor never vanishes for generic initial data, except at optional specializations discussed separately.

For reproducibility, the necessary nonvanishings are certified by exact witnesses. On a three-against-three cut split $P$ and $-P$ independently into three generic null momenta. On disjoint pair cuts split a leg of ordinary five- or four-point kinematics for each pair, keeping one spinor common and splitting the other additively. These parametrize dense opens up to little groups, since the two remaining square spinors in a generic momentum solve are determined linearly. For every two-line shift inside one triple or among the uncut spectators, verify.py checks every potentially moving slope
$$
 \sum_{k\in S}\langle i k\rangle[j k]
$$
up to sign. The exact nonzero witness for each polynomial suffices, with no probabilistic assertion. For the triple shift the corresponding tests appear in §3.

## 2. The only possible three-against-three data

On a cut separating two triples write $R$ for the cut coefficient. Multiply by the three internal pair invariants on each side,
$$
 D=R\prod_{\{i,j\}\subset L}s_{ij}\prod_{\{i,j\}\subset R_{\rm side}}s_{ij}.
$$
These remove every remaining propagator. In a shift within one side precisely two factors grow. The degree argument makes $D$ bounded at infinity. It is polynomial along this shift by reference independence and the absence of remaining poles. Hence $D$ is invariant under every good elementary move on each triple.

Write a triple as a $2\times3$ array $L$ of angles and a $3\times2$ array $B$ of squares, $LB=P$ of rank one. The moves act by $(L,B)\mapsto(Lg,g^{-1}B)$. For three pluses they generate $\mathrm{SL}_3$. With the little groups this gives transformation by $(\det g)^{-4}$ on $\mathrm{GL}_3$. Pick a nonzero row $m$ annihilating $B$ and a column $q$ with $mq=1$. Then $g_t=1+(t-1)qm$ has determinant $t$ and fixes $B$. At $t=0$ it projects onto the column space of $B$, on which $L$ has rank one. For generic $q$ all three final angle columns are nonzero. Thus $D$ stays finite, contrary to the factor $t^{-4}$ unless it vanishes. Parity handles three minuses.

For a mixed side $1^-,2^-,3^+$ the invariant moves generate $\mathrm{SL}_2$ on the first two columns and arbitrary additions of them to the third column. Put $d=\langle12\rangle$ and $c=\tilde\lambda_3$. On $d\ne0$ their orbits at fixed $P$ are specified by $d,c$. Indeed the first two columns are a basis of given determinant, the third can be chosen freely, and the first two square rows are then determined by $P$ and $c$. Little groups give
$$
 D=d^4 H(c,P,\text{other side}),\qquad H(tc,\ldots)=t^4 H(c,\ldots).
$$
The parity-dual other side $4^+,5^+,6^-$ contributes $[45]^4$ and a fourth-degree dependence on $b=\lambda_6$.

To see polynomiality, at fixed nonzero null $P$ and any $c\ne0$ select the free third angle column generically so the two solved square rows are nonzero. This works even if $c$ is along the square direction of $P$. Thus reference choices show regularity off the origin in each two-component variable. A rational function there has no divisor of poles supported at the origin, hence is polynomial. The same section argument gives regularity in $P$ on the punctured null cone. By lifting $P=\ell r$ to two nonzero spinors, the remaining scalar is polynomial in $c,b,\ell,r$ by the same codimension-two argument. It is invariant under the little group of $\ell r$. The only nonzero angle and square contractions available are $\langle b\ell\rangle$ and $[r c]$ (equivalently use transitivity on bases of fixed determinant). Therefore
$$
 D=C\langle12\rangle^4[45]^4\langle6|P|3]^4 .
$$
This has dimension $16=2+2+12$. All nine mixed partitions are related by permutations of like helicities. There is just one constant $C$.

## 3. Kernel on two disjoint pairs of the same chirality

We now show that the map to $C$ is injective. Let $M$ be in its kernel, so all generic three-particle residues vanish. The following equal-chirality argument works even before this last assumption.

First an angle cut of two negatives is zero. In the common-angle gauge write their squares as $u,v$, with $u+v$ fixed. The cut coefficient is polynomial in the split variable. Remaining propagators use only the sum, and the apparent singularities $u=0$ or $v=0$ are codimension two, removable as above. In the good $[i,j\rangle$ shift the second angle becomes $(1+z)$ times the common angle. Restoring the common-angle gauge gives the cut coefficient along the shift as
$$
 (1+z)^4 R(u-zv,(1+z)v).
$$
The $O(z^{-2})$ bound applies because $s_{ij}$ is fixed, and all other moving invariants have generic nonzero slopes. For the latter, any shifted channel is the pair with one spectator or a triple with two spectators. Its slope contracts their sum with the common angle and $v$, generically nonzero since $v$ can vary freely and the five-point merged data are generic. This forces zero. The square cut of two positives vanishes by parity.

Take two angle cuts. Each contains at most one negative. Thus the three negatives occupy distinct positions among the four merged legs. Shift their squares by $z c_i\eta$ using the Schouten coefficients of their three angles. The two angle relations persist. In the double cut coefficient the costs from the selected propagators are at most two powers in total. No other moving slope vanishes identically. In detail, up to relabeling with cuts $(0,1),(2,3)$ in zero-based notation, the negative sets are $(0,2,4)$ and $(0,4,5)$. The exact witnesses in risager.py check every channel with one or two negatives using
$$
 \sum_{i\in S\cap -}\sum_{j\in S} c_i\langle i j\rangle[\eta j].
$$
The only losses are on the selected cuts themselves. Thus the coefficient is $O(z^{-4})$ or better. Multiply it by the three four-point invariants $s,t,u$ of the merged legs. This clears all remaining propagators by tree compatibility. Each grows at most linearly, and the result has no finite poles in $z$. It vanishes at infinity and is zero. Parity gives the same result for two square cuts.

## 4. Opposite chiralities and the exceptional branch

Keep the kernel assumption. Merge an angle pair into $P$ and a square pair into $Q$. The uncut legs are $a,b$. For a good shift $[a,b\rangle$ (interchange spectator names if necessary), the double coefficient has decay $O(z^{-2})$. Only the two four-point channels $(P+a)^2$ and $(P+b)^2$ can move, each with at most a simple pole. The first has **no pole at its moving root**.

Indeed there $[aP]=0$ and $\langle Qb\rangle=0$, with $\langle Pa\rangle$ and $[Qb]$ generic nonzero. Neither condition forces an extra external pair to be collinear. The $P$-pair shares an angle, with freely split squares, and the $Q$-pair shares a square, with freely split angles. At a generic point of this branch the only vanishing original channels are the two selected and the triple $P+a$. The final test in risager.py supplies an exact witness. Equivalently choose $P=r t$, $a=s t$, $Q=(r+s)z$, $b=-(r+s)(t+z)$ and split the two pairs freely. Such points are attained by shifting generic points, by applying the inverse shift first.

Multiply the original function by the two selected factors and this triple factor. The result is regular locally and vanishes on the triple divisor by §2 and the kernel assumption. The triple divisor is smooth there generically, since the spectator shift gives a nonzero derivative. Its generic points without either pair cut are dense there, as is also seen by splitting the null triple momenta freely on each side. The regular function therefore vanishes also at the intersection. This removes the putative moving pole of the double coefficient. Crucially the opposite branch $\langle Pa\rangle=[Qb]=0$ **can** have additional coincident poles, so deleting all three-particle denominators formally from cut trees would be unsafe.

With at most one moving simple pole, decay of order two forces the double coefficient to vanish. We have now killed all disjoint double cuts.

## 5. Descending to single cuts and the amplitude

On a single angle cut merge the pair into $P$ and shift two of the four spectators by a good $[a,b\rangle$ shift. Remaining propagators are the pairs of the effective five legs. All spectator-pair poles have zero residues by the double-cut result. At a generic moving spectator-pair root no other effective propagator vanishes, since the five merged momenta are generic. Of the channels joining a spectator to $P$, only $P+a$ and $P+b$ can move. At the moving root $[Pa]=0$ the free split of the $P$ squares prevents any extra collinear denominators. The other three spectators give a generic three-body decomposition of the opposite null momentum. Thus exactly the regularity argument of §4 removes this root. At most one simple pole remains, and the two-line bound kills the coefficient. For a square cut use the other moving root $\langle Pb\rangle=0$ instead. Thus all single cuts vanish.

Finally use a generic good shift of the original function. All finite poles have zero residues and are simple at generic data. The function decays at infinity and so vanishes identically. This proves injectivity and the theorem. In particular no Einstein lower-point functions or their normalizations were imposed as boundary data.

The three-leg orbit and the four-leg remainder are specific to this multiplicity. The same proof does not supply higher-point injectivity.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006228/)

* [Problem clarification #3621](https://github.com/OpenRSI-Foundation/physics-commons/issues/3621), on tensor locality before helicity substitution.
* [arXiv:1909.02003](https://arxiv.org/pdf/1909.02003) for the asymptotic-constraint program. [Arkani-Hamed and Kaplan](https://arxiv.org/pdf/0801.2385) for the good gravity shifts. [Computing NMHV Gravity Amplitudes at Infinity](https://arxiv.org/pdf/2401.06114), §5 for the NMHV Risager power.
* [arXiv:2412.08713](https://arxiv.org/pdf/2412.08713) and [arXiv:2608.11792](https://arxiv.org/pdf/2608.11792) discuss the distinct MHV numerator problem. No MHV factorization data are used here.
