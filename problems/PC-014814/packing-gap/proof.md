# A four-block obstruction to the antisymmetric Werner endpoint

Put $N=p+q$. For $q\ge2$, $d\ge5$ and $N\ge(d-1)q$, I obtain
\[
 \boxed{\displaystyle
 1+f_*(d,p,q)\ \ge\
 \frac1{196\,m_q^2 d +24/(d+1)},\qquad
 m_q=\begin{cases}4&q\text{ even},\\5&q\text{ odd}.\end{cases}}
 \tag{1}
\]
The proof works without permutation symmetry, assuming every decoder's expected swap with Alice is at most $-1+\eta$. The conclusion is the same lower bound on $\eta$.

[Zhang and Cui, #9186](https://github.com/OpenRSI-Foundation/physics-commons/issues/9186) already proved a gap of $1/(70000000000d)$ including $d=4$. The present argument improves the bound by over $10^7$ for $d\ge5$. It uses four disjoint blocks, balanced signs and a mixed difference in two block exchanges. It does not improve their $d=4$ case. The exact general threshold, including the undecided reference integers in [#9139](https://github.com/OpenRSI-Foundation/physics-commons/issues/9139), is outside this result.

## 1. Approximate sign sums

Retain $(d-1)q$ shares. As in [#9139, Sections 3 and 5](https://github.com/QingyunQian/OpenProblemHunter/blob/86f1608945ac86206ea89f423487c6c2299467cc/problems/PC-014814/proof.md), purify to $\psi$, give each $q$-set private ancillas and dilate each decoder to a unitary. Observables on simultaneously decoded disjoint sets act on different tensor factors after joint conjugation. We use only these commutations.

For a common Haar basis and a uniformly assigned set of $\lfloor d/2\rfloor$ minus signs, put $X$ diagonal in this basis with the indicated signs and all others positive. Let $\tau=\mathrm{Tr}X\in\{0,1\}$. Use the pulled-back operators $X_S$ and Alice's operator $X_A$. Norms of random vectors below are root mean squares over the *same* basis and signs throughout. Operator norm bounds hold pointwise.

For disjoint decoded partners the swap defect is at most $4\eta$ by
$I+F_{12}\le2(2I+F_{A1}+F_{A2})$ from #9139. To verify it, split into the trivial, sign and standard representations of three permutations' letters. In the standard one the sum of the three swaps vanishes, leaving $3(I-F_{12})\ge0$ for the difference. Thus for any pair in a complete partition including Alice the probability of coincident basis outcomes is at most $4\eta/(d+1)$, by the common-basis average $(I+F)/(d+1)$ for equality. This formula follows by twirling the equal-label projection on the symmetric subspace, or by the finite basis construction of [#9186](https://github.com/DelicateNorman/pc-14814/blob/bf671bc4564971b694e5908db5c16b386bba634e/submission/proof.md).

For any complete partition $\mathcal P$,
\[
 \left\|\left(X_A+\sum_{S\in\mathcal P}X_S-\tau I\right)\psi\right\|
 \le \delta,\qquad \delta=2\sqrt{d\eta}. \tag{2}
\]
Indeed if $n_i$ are the $d$ label counts, the squared signed sum of $n_i-1$ averages over signs to at most $\frac d{d-1}\sum_i(n_i-1)^2$ by sampling without replacement. The last sum counts ordered equal pairs. This proves (2).

## 2. Differences under exchanges

Write juxtaposition of sets in subscripts for disjoint union. If $a,a'$ are disjoint chunks of equal size $u$ and $H$ is a disjoint base of size $q-u$, write
$D_H(a,a')=X_{Ha}-X_{Ha'}$.
For any two such bases $H,K$ disjoint from one another,
\[
 \|(D_H-D_K)\psi\|\le2\delta .\tag{3}
\]
Subtract (2) for partitions containing $Ha,Ka'$ and $Ha',Ka$, using identical remaining blocks. If the bases overlap the bound is $4\delta$ by comparison with a third disjoint base, available since at most $2q$ positions were used.

Let $a,a'$ have size $u$, and $b,b'$ size $v$, with $u+v\le q$. Let $U,V$ be bases of sizes $q-u,q-v$, respectively. All six sets are mutually disjoint. We claim
\[
 \|(X_{Ua}-X_{Ua'})(X_{Vb}-X_{Vb'})\psi\|\le14\delta .\tag{4}
\]
Take a further disjoint set $H$ of size $q-u-v$, so the union has exactly $3q$ elements. In each of four partitions choose
\[
 S=Ha_i b_j,\qquad T=Vb_{1-j},\qquad R=Ua_{1-i},
 \quad (a_0,a_1)=(a,a'),\quad(b_0,b_1)=(b,b').
\]
Complete them with the same other blocks. Let $C$ be the sum of the other blocks' observables plus $X_A-\tau I$. Denote the alternating sum with coefficients $(-1)^{i+j}$ by $\Delta$. From (2), multiplication by $X_S$ and $X_S^2=I$,
\[
 \|\Delta(X_S X_T+X_S X_R+C X_S)\psi\|\le4\delta .\tag{5}
\]

The term with $C$ must be controlled without a factor growing with $d$. By (3) on overlapping bases, $\|(\Delta X_S)\psi\|\le4\delta$. For any one of the four partitions $C$ commutes with $X_S+X_T+X_R$, whose norm is at most three. Joint spectral calculus and (2) imply $\|(|C|-3)_+\psi\|\le\delta$. Clip $C$ to $[-3,3]$. Its excess commutes with every $X_S$ in the difference, and $\|\Delta X_S\|_{\rm op}\le4$. Thus
\[
 \|C(\Delta X_S)\psi\|\le3\cdot4\delta+4\delta=16\delta .
\]

For fixed $j$, commute $X_T$ to the left and difference in $i$. By (3) replace the base $Hb_j$ of the difference with $U$, at cost $2\delta$ for each $j$. The result of then differencing in $j$ is **minus** the product in (4) because $T$ uses the complementary choice. This costs at most $4\delta$ in total. The other term with $X_R$ gives the same negative product with error at most $4\delta$. Only after replacement do we need commutation of the two final factors, which have disjoint supports. Equation (5) gives (4), since $(4+16+4+4)/2=14$.

## 3. Four whole blocks

Take disjoint $q$-sets $S_1,S_2,S_3,S_4$. Write $Z=(X_{S_1}-X_{S_3})(X_{S_2}-X_{S_4})$. Exchange the first and third blocks chunk by chunk, telescoping their difference. Do the same on the second and fourth. For even $q$ use halves, giving four products of the form (4). For odd $q=2h+1$ use chunks of sizes $h,h+1$ in each difference. Only the large-large term has sum exceeding $q$. Split its first exchange again, into $h$ and one, leaving five terms satisfying (4). Therefore $\|Z\psi\|\le14m_q\delta$.

On the other hand, in the simultaneous measurement on these four blocks the four basis labels are distinct with probability at least $1-24\eta/(d+1)$. Conditional on distinct labels, the random signs differ across both chosen pairs with probability
\[
 \frac{4(n_+)_{2}(n_-)_{2}}{(d)_4}\ \ge\ \frac14,\qquad
 n_\pm=(d\pm\tau)/2 ,
\]
where falling factorials are used. The inequality follows by substitution for each parity. On that event $Z^2=16$. Thus
\[
 4(1-24\eta/(d+1))\le\|Z\psi\|^2\le 784m_q^2d\eta.
\]
Rearranging proves (1) uniformly in the finite share dimension, so it survives taking the infimum.
