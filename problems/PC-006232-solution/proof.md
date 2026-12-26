# Individual BCFW terms with unrestricted recursive shifts need not have the proposed form

There are two distinct counterexamples. An MHV term fails the single-line factorization. More substantially, an NMHV term has a genuine pole **absent from every planar NMHV Yangian invariant in every ordering**. Thus even allowing a sum on a line does not give the proposed general planar shuffle result.

I take an individual term to mean one fully specified tree of BCFW residues. At a lower tree amplitude one may choose a new valid shift, including an ordinary adjacent shift after a nonadjacent one. The question imposes no inheritance rule on these choices. This scope matters for interpreting [Paranjape, Trnka and Zheng, Secs. 4 and 7, in particular the higher-$`k`$ formula in Sec. 7](https://arxiv.org/pdf/2208.02262). The examples do not contradict their identities for the particular bridge and line configurations where these were demonstrated.

## 1. A useful elementary residue

Insert label $`r`$ next to $`i`$ and choose another label $`j`$. Shift

```math
\lambda_r\longmapsto\lambda_r-z\lambda_j,\qquad
 (\tilde\lambda_j,\eta_j)\longmapsto
 (\tilde\lambda_j,\eta_j)+z(\tilde\lambda_r,\eta_r).
```

The $`(i,r)`$ anti-MHV three-point residue is, up to an orientation sign,

```math
\frac{\langle i j\rangle}{\langle i r\rangle\langle r j\rangle}
 \ {\cal F}_{\rm lower}(\ldots,i',\ldots,j',\ldots),
 \qquad
 \begin{cases}
 B_i'=B_i+\langle r j\rangle B_r/\langle i j\rangle,\\
 B_j'=B_j+\langle i r\rangle B_r/\langle i j\rangle,
 \end{cases}
 \quad B=(\tilde\lambda,\eta).
 \tag{1}
```

All remaining undotted spinors are unchanged. Indeed $`z=\langle ir\rangle/\langle ij\rangle`$ makes $`\hat\lambda_r=\lambda_i\langle rj\rangle/\langle ij\rangle`$. The internal line may use $`\lambda_i`$, and momentum and supermomentum conservation give exactly the replacements above. The three-point fermion integral localizes the internal $`\eta`$ with fourth power of $`[ir]`$ in the numerator. The anti-MHV denominator supplies three powers and one factor $`\langle rj\rangle/\langle ij\rangle`$ from the internal dotted spinor. The propagator cancels the remaining square bracket and supplies $`1/\langle ir\rangle`$. This proves (1) after stripping the common conservation deltas.

If the order is $`(\ldots,i,r,j,\ldots)`$, (1) inserts the missing Parke–Taylor edges and leaves all surviving momentum supertwistors unchanged up to a common change of dual origin. In fact the altered region at the join is translated along the spinor of the surviving leg where it is evaluated, which vanishes on contraction with that spinor. Equivalently substitute (1) into the cumulative sums in Sec. 3 below. This gives an adjacent BCFW implementation of any sequence of such insertions.

## 2. A single line already fails

At five points take order $`(1,2,5,3,4)`$, $`r=5`$, $`i=2`$, $`j=4`$ in (1) and the four-point MHV amplitude below. The stripped result is

```math
\frac{\langle24\rangle}{\langle25\rangle\langle54\rangle}
 {\rm PT}(1,2,3,4),
 \qquad {\rm PT}(\sigma)=\frac1{\prod_l\langle\sigma_l\,\sigma_{l+1}\rangle}.
```

There is one line in $`\mathbb P^1`$, no plane and no point of intersection of distinct lines. This expression vanishes at generic $`\langle24\rangle=0`$, where a single cyclic inverse product can only be finite nonzero or singular. There is no plane normalization to adjust. It does equal

```math
{\rm PT}(1,2,5,3,4)+{\rm PT}(1,2,3,5,4)
```

by Schouten telescoping. Such MHV sums are familiar, as discussed in Sec. 4.1 of the source. The next example addresses the substantive possibility that **all** individual nonadjacent terms could still be recovered by sums of planar invariants.

## 3. A nonplanar NMHV residue with a new divisor

Use 16 labels with cyclic order $`(1,2,16,3,4,\ldots,15)`$. Apply (1) with $`i=2`$, $`r=16`$, $`j=14`$. For the lower fifteen-point term take, on the primed data,

```math
{\rm PT}(1,\ldots,15)\,[1\,4\,7\,10\,13] .
 \tag{2}
```

The square bracket here is the momentum-twistor five-bracket. This particular term is obtainable **without summing residues**. Start with the unique five-point NMHV amplitude on the indicated seed labels and insert all other lower labels adjacently as above. Equivalently peel the labels $`2,3,5,6,8,9,11,12,14,15`$ successively with their current two neighbors. The five-point seed can itself be obtained with a single adjacent channel. The successive anti-MHV factors telescope to the fifteen-point PT in (2). Fermionic degree is unchanged by these insertions.

Use an origin with momentum twistors $`Z_k=(\lambda_k,\mu_k)`$ and $`\mu_k=\sum_{p<k}\langle p k\rangle\tilde\lambda_p`$ in the lower ordering, and similarly $`\chi_k=\sum_{p<k}\langle p k\rangle\eta_p`$. First use unprimed spinors for labels $`1,\ldots,15`$ just to form the polynomial

```math
F=\det(Z_1,Z_4,Z_7,Z_{10})=\sum_{p<q} f_{pq} [p q].
```

Here $`[p q]`$ is the ordinary dotted bracket. Only indices through 9 can enter. With $`f_{qp}=-f_{pq}`$, the actual primed minor is $`G/\langle2\,14\rangle`$ where

```math
G=\langle2\,14\rangle F+
    \langle16\,14\rangle\sum_q f_{2q}[16\,q]. \tag{3}
```

The change at 14 does not enter this minor. Each $`f_{pq}`$ has homogeneous undotted degree six. In particular

```math
f_{28}=\langle12\rangle\langle47\rangle\langle8\,10\rangle,\qquad
 f_{59}=\langle14\rangle\langle57\rangle\langle9\,10\rangle .
```

These equations follow by expanding the two dotted rows of the determinant. They exhibit relatively prime coefficients. Thus the dotted coefficients of $`G`$ have no common undotted divisor. The only possible common divisor from the old pairs would divide $`\langle2\,14\rangle`$, and the coefficient of $`[16\,8]`$ rules it out. The degrees of $`G`$ in $`(\lambda,\tilde\lambda)`$ are **$`(8,2)`$**.

### Irreducibility on conserved kinematics

First work on the open set of rank-two undotted data. Momentum conservation $`\sum_i\lambda_i\tilde\lambda_i^T=0`$ gives a vector bundle in the dotted variables. On charts with two independent spectator labels among $`10,\ldots,15`$ one can solve for those dotted spinors without changing the variables entering (3). These charts miss a locus of codimension at least two in the undotted base. Over its function field $`F`$ is the determinant of two independent dotted vectors, by eliminating the upper entries of columns 7 and 10 against columns 1 and 4. The priming operation is an invertible linear substitution with label 16 available. Therefore $`G`$ is irreducible and reduced on the generic fiber (a generic two-by-two determinant). There is no extra vertical divisor, by the common-divisor check using the free spectator charts. A whole fiber can lie in the zero set only where all coefficients vanish. This proves the claim on the rank-two open set.

To use degree counting without introducing denominators from momentum conservation, consider the full affine momentum variety. It is normal. Indeed the four equations form a complete intersection. The rank-two open part is smooth irreducible of dimension $`4n-4`$, while undotted rank one gives dimension $`(n+1)+2(n-1)=3n-1`$ and rank zero gives $`2n`$. For $`n=16`$ these cannot be separate components by the dimension bound for four equations. This proves the complete-intersection assertion, generic reducedness implies reducedness here, and smoothness off a set of codimension at least two gives normality by Serre's criterion. Thus if a polynomial $`P`$ vanishes along the divisor (3), $`P/G`$ is regular in codimension one and extends to a regular function on the affine variety. The coordinate ring is nonnegatively bigraded, since conservation is bihomogeneous. In particular **no nonzero polynomial of undotted degree less than eight can vanish along this divisor**.

### The pole survives the fermionic numerator

On the divisor one may take all the other four minors of the five seed twistors to be nonzero. For example at fixed generic undotted data the dotted parts of the twistors at $`4,7,10,13`$ can be adjusted successively using labels $`3,6,9,12`$, with spectators to restore conservation. Alternatively the exact rational specialization in `check.py` gives the five minors in lexicographic order

```math
0,\qquad1872786,\qquad63674724/7,\qquad88020942/7,\qquad37455720/7
```

and a simple zero in the varied parameter. In the usual five-bracket numerator the Grassmann argument is the alternating sum of $`\chi_i`$ times the complementary minor. At the pole the $`\chi_{13}`$ coefficient vanishes. The term in $`\eta_9`$ coming from $`\chi_{10}`$ has coefficient $`\pm\langle9\,10\rangle\det(Z_1',Z_4',Z_7',Z_{13}')`$, nonzero there. This remains true modulo overall supermomentum. One may set $`\eta_{16}=0`$ and solve the two supermomentum equations per flavor using spectator labels 14 and 15, absent from these $`\chi`$'s. Taking one $`\eta_9`$ of each flavor gives a nonvanishing component of the degree-four delta. The soft prefactor and PT in (1)–(2) are also nonzero generically on (3). Thus the term really has a pole at $`G=0`$.

## 4. Why no KK reshuffle can give the proposed result

In any fixed external ordering the ordinary NMHV planar tree Yangian invariants are PT times momentum-twistor five-brackets. One can see the classification directly in the [momentum-twistor Grassmannian](https://arxiv.org/abs/0909.0483). After removing MHV there is one row. A planar residue with the four bosonic constraints has a four-dimensional projective cell, hence five nonzero entries in $`G(1,n)`$. Solving the relation among those five twistors gives their alternating four-minors as coefficients and the cyclic product of the five minors in the denominator. See also [the positive-Grassmannian classification](https://arxiv.org/abs/1212.5605).

Consequently every possible bosonic denominator factor of a planar summand is an angle bracket or a four-minor. For **any ordering**, with the corresponding cumulative region momenta, the former has undotted degree two and the latter degree six. Each four-minor takes two undotted entries and two dotted-block entries, the latter of undotted degree two apiece. A Grassmann component chosen by eliminating two spectator $`\eta`$'s may add angle denominators only. None of these factors can vanish generically on (3). Hence no finite sum of planar NMHV invariants in any orderings with numerical coefficients has this pole. In particular line Kleiss–Kuijf identities, which use signed shuffle sums, cannot produce the claimed expansion.

The construction also displays the actual localized fermionic factor in this example. It is the five-bracket delta just evaluated on the primed data, with the five-minor normalization, multiplied by (1) and the lower PT. The new pole is introduced by feeding the shifted dotted spinors into the lower term. No general prescription for plane factors can have both requested properties, since the first assertion already fails on a single line and the second fails even for an NMHV component. Restricting recursive shifts to a compatible family of line configurations would be a narrower conjecture. The full color-ordered amplitude, which sums over channels, need not retain the pole of this individual term.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
