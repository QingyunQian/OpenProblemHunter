# A linear codimension obstruction for transversal T addresses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548).** Let $A\subseteq\mathbb F_2^n$ be the space of bit flips of stabilizers of an arbitrary qubit stabilizer code, counting X and Y. The label of physical qubit $i$ is the column $(b_{j,i}\bmod 2)_j$ of the transversal addresses. Call a weight-17 flip exceptional if its seventeen physical labels span a three-dimensional binary space and their multiplicities on the seven nonzero members of that space are $(1,1,1,3,3,3,5)$ in some order. Define
$$
 L=\operatorname{span}\{a\in A: |a|\le17,\ a\text{ is not exceptional}\},\qquad t=\dim(A/L).
$$
If the code has the fixed-encoding transversal identities of the problem then
$$
                         kd\ \le\ n(t+1).                          \tag{1}
$$
Consequently any stabilizer generating set of an asymptotically good family must supply linearly many independent flip directions modulo $L$. In particular $kd\le n$ if all generator flips have weight at most 16. At a flip bound of 17 an asymptotically good family would need linearly many independent exceptional flips for every choice of the addresses. No bound on participation, CSS form, nondegeneracy or Clifford encoding is needed.

[Qian and Yu, #3989](https://github.com/OpenRSI-Foundation/physics-commons/issues/3989) derived the local moment test and proved $kd\le n$ up to 14 flips per generator, charging heavier checks by total flip weight. The new steps handle all local configurations of sizes 15 and 16, isolate a single remaining profile at 17 and charge the remaining directions by rank alone. The unrestricted existence question is open.

## 1. A family of low-total-weight Z operators

For each address $j$ reduce its physical exponents modulo two, writing $b_j\in\mathbb F_2^n$. The fourth powers are logical $Z_j$ up to phases, so the $b_j$ are independent modulo pure-Z stabilizers. Binary Pauli vectors and spans below ignore scalar phases.

Let $S$ be the binary space of pure-Z stabilizers. For $a,u,v\in A$,
$$
                b_j a u\in S,\qquad b_j\cdot (a u v)=0             \tag{2}
$$
with coordinatewise multiplication. Indeed pick a computational string $x$ with nonzero amplitude in a codeword. For any stabilizer flipping $a$, the amplitudes at $x$ and $x+a$ are related by a fixed phase in every codeword. A diagonal gate preserving the code must give them the same phase. Thus $\sum_{i:a_i=1} b_{j,i}^{\mathrm{phys}}(1-2x_i)=0\bmod 8$, using the original exponents. For any other supported $x'$, apply this equation to $x,x+u,x',x'+u$ and subtract the two differences. Division by four gives $b_j a u\cdot(x+x')=0$. Thus this Z product acts as a scalar on the entire code and lies in $S$ up to phase, by the stabilizer projector expansion. Taking $x'=x+v$ gives the second identity.

For $d>1$, we have $k\le n/4$. Indeed $b_j(1+a)(1+u)$ is equivalent to $b_j$ modulo $S$ by (2), including its specialization to $a=u$. Delete also coordinates inactive on $A$, whose single-site Z operators lie in $S$ by distance. For independent uniform $a,u\in A$, each active site survives with probability $1/4$. The resulting vectors still have rank $k$, proving the claim by averaging. Thus (1) holds if $d\le4(t+1)$, including the trivial case $d=1$.

Assume now $d>4(t+1)$ and $k>0$. Put
$$
                  E=\operatorname{span}\{z\in L^\perp: |z|\le4\}.
$$
On $L^\perp$ there are just $t$ remaining commutation tests from $A/L$. On $E$ these have some rank $r\le t$. Choose $r$ vectors of weight at most four in $E$ whose test values form a basis of its test image. Any weight-at-most-four generator of $E$ can be corrected by these vectors to commute with $A$, at total weight at most $4(r+1)<d$. The result belongs to $S$. Thus $E\cap A^\perp\subseteq S$ by linearity and independence of the test values.

It suffices to generate the addresses modulo $E$ by Z vectors in $L^\perp$ of total weight at most $n$. Indeed the $b_j$ are still independent modulo $E+S$ by the preceding inclusion. Select $k$ independent generators modulo $E+S$. If $t-r\ge k$ then (1) follows from $d\le n$. Otherwise take the lightest $t-r+1$ of the selected generators. Some nonempty sum has test value in the image of $E$ by dimension. Correcting by the chosen $r$ vectors produces a nontrivial logical Z-type Pauli, so
$$
           d\le n(t-r+1)/k + 4r \le n(t+1)/k.
$$

Group the coordinates by their evaluation functionals on $L$. Modulo $E$ a zero functional can be discarded, and two sites with equal functionals are interchangeable. Choose one representative of every nonzero class and collect the address columns there. The resulting column is its label $\lambda\in\mathbb F_2^k$. Discard zero labels and let $m$ be the number of remaining positions.

Project $L$ to these positions, obtaining $P$. Each position is a distinct nonzero point $c\in P^*$, with nonzero label $\lambda_c\in\mathbb F_2^k$. Equation (2) survives projection and reads
$$
    \sum_{c:g(c)=1} \lambda_c\,u(c)v(c)=0,\qquad g,u,v\in P,       \tag{3}
$$
where $g(c)$ means $c(g)$. The projections of the specified generators of $L$ still have weight at most 17 and are nonexceptional. Indeed a projection retaining weight 17 must keep each flipped site in its own singleton class, since all members of a class flip together. Thus the original labels are unchanged there. Choose a basis of $P$ minimizing total Hamming weight among bases of nonexceptional vectors of weight at most 17. Any two distinct basis rows meet in at most half the smaller weight. Otherwise replacing the heavier row by their sum would strictly reduce its weight, giving an allowed row of weight at most 16. We use “row” for these basis rows and identify each with its support.

## 2. Local possibilities

On a row $g$, label tests $c\mapsto s\cdot\lambda_c$ form a binary linear code of rank $r$. For any nonempty test support $D\subseteq g$, (3) makes the evaluation space of $P$ on $D$ self-orthogonal. It contains the all-ones vector, and the points are distinct. If its dimension is $l$, then
$$
                    |D|\le 2^{l-1},\qquad 2l\le |D|.
$$
This excludes even sizes below eight, and odd sizes are excluded by self-orthogonality. At size eight the evaluation space has dimension four and the points form an affine 3-flat in $P^*$. At size ten they would embed in the affine four-cube with indicator orthogonal to all degree-at-most-two polynomials. This orthogonal complement is the space of affine functions by the monomial dimension count and parity on the cube. Its weights are $0,8,16$. Hence all nonzero weights are $8,12,14,16$.

Every affine plane gives a vector in $E$, since its four points sum to zero. A zero functional may be omitted from the four. An eight-point test therefore belongs to $E$. A twelve-point test also belongs to $E$. Its points sum to zero and lie in an affine space of dimension at most five. Any eight points in that space contain an affine plane. Indeed translate one to zero. Among the other seven vectors there are at least two independent binary dependencies. If all three of their nonzero combinations had weight at least five, their weights would sum to at least fifteen, exceeding twice seven. A dependence of size three or four gives the plane. Thus one can remove two successive planes from twelve points and the last four sum to zero as well.

For test weights $w_s$ indexed by the nonzero forms on the label span, put $\Delta_s=w_s-8$. The sum of the weights is $2^{r-1}|g|$. For $r\ge2$, the multiplicity of a nonzero label $x$ in this span is
$$
          2^{1-r}\big(8-\sum_{s\ne0}(-1)^{s(x)}\Delta_s\big)
$$
by binary Fourier inversion. For rows of size at most sixteen, $\sum_s\Delta_s\le8$ and hence $r\le5$. The table for those sizes before geometric exclusions is

| Rank | Multiplicities of the nonzero labels, sorted |
|---|---|
| 1 | $(8),(12),(14),(16)$ |
| 2 | $(4,4,4),(2,6,6),(1,7,7),(0,8,8),(4,4,8)$ |
| 3 | seven twos, $(1,1,1,3,3,3,3)$, $(0,0,0,4,4,4,4)$, $(0,2,2,2,2,4,4)$ |
| 4 | fifteen ones, seven zeros and eight twos, three zeros with eight ones and four twos |
| 5 | fifteen zeros and sixteen ones |

The excesses can only be absent, a single four, six or eight, or two fours. In the single-eight case the labels are supported on an affine hyperplane avoiding zero. With two fours at forms $f,g$, multiplicities are proportional to $f(x)+g(x)$ as an ordinary integer.

### The additional size-seventeen profiles

For size seventeen, $r=1$ is excluded by parity. Rank two gives weights $8,12,14$ and multiplicities $(3,5,9)$. For $r\ge3$ some test has weight eight by averaging. Projecting the test code off those eight positions gives dimension $r-1$ and minimum distance at least four. Indeed the kernel is just the span of that test, and one of any word and its sum with that test has weight at most four on the deleted positions. Puncturing one more coordinate gives a length-eight code of distance at least three, so disjoint radius-one balls give $9\cdot 2^{r-1}\le 256$ and $r\le5$.

Now $\sum_s\Delta_s=8+2^{r-1}$. The forms with positive excess must span the dual, since otherwise the inversion formula gives a negative multiplicity. For $r=3,4,5$ the possible excess budgets are $12,16,24$ respectively. For ranks three and four there are precisely $r$ independent forms of excess four. In their coordinates the nonzero labels of Hamming weight $j$ have multiplicity $2j-1$ in rank three and $j-1$ in rank four. Rank three is exactly the excluded profile. In rank four the four tests summing three of these coordinates have weight eight and each contains all three copies of the all-ones label. Any two of the tests meet on four points since their sum has weight eight. Their intersection is an affine plane and the same three points force the same fourth in every pair. Yet only the all-ones label passes all four tests.

For rank five there are either five or six positive excesses. Five independent forms would each need excess divisible by eight, by evaluating the multiplicity formula on their dual basis. Thus there are six forms of excess four. At a label on which $j$ of them are one, the multiplicity is $j/2-1$. Integrality forces these forms to sum to zero. Their six-bit evaluations realize the entire even-weight space by rank. Hence the all-ones label occurs twice, and the fifteen weight-four labels occur once each. The tests summing any three of the six forms have weight eight and include the doubled pair. Two distinct such tests have intersection size four because their sum has weight eight. In each test, translation by the difference of the doubled points preserves its support, an affine 3-flat. It therefore preserves the entire pattern of these tests on their union. They separate the labels because triple sums span the dual (differences give all pair sums, and a triple plus a pair gives an individual form). This contradicts the presence of single labels in the tests.

### Geometric exclusions and affine maps for smaller rows

The second rank-three profile is impossible. The unique test $w$ of weight twelve has tripled labels outside $\ker w$ and single labels inside. Fix a tripled label $x$ and any nonzero $y\in\ker w$. The two distinct forms taking value one on both $x,y$ each have weight eight. Their supports meet in precisely the three copies of $x$ and the single point of label $y$. The intersection is an affine plane, so its four points sum to zero in $P^*$. The same three points would determine three distinct fourth points as $y$ varies.

The last rank-four profile is also impossible. The eight single labels form $J=\{f+g=1\}$ and the four doubled labels form $K=\{f=g=1\}$. For any $s$ outside $\operatorname{span}\{f,g\}$, the two eight-point tests $s,s+f+g$ meet on the points of two doubled labels. Any two labels of $K$ can be selected this way. Their four points form a plane, so all doubled pairs have the same nonzero difference $\tau$. The eight-point test $s$ consists of this plane and a plane on four singles, cut out inside the eight-point test $f+g$. The two planes are disjoint inside the affine 3-flat of $s$, hence parallel. The latter plane is therefore invariant under translation by $\tau$, as is its complement in $J$ by the test $s+f+g$. Translation by $\tau$ preserves all tests outside $\operatorname{span}\{f,g\}$ on $J$. They separate the single labels since they span the full dual, a contradiction.

Two consequences of the table will be used in the next section.

* In the doubled rank-three row on all seven nonzero labels, the two points of each label differ by the same vector in $P^*$. For any two distinct labels, the two forms taking value one on both give an intersection plane on exactly those two pairs. The same conclusion holds for the doubled rank-four row on eight labels forming an affine 3-flat avoiding zero. Any pair of labels is a line in that flat and can be cut out by two affine tests, which extend to linear tests on its span. Each has weight eight, so the same intersection argument applies.
* The rank-four row with fifteen single labels and the rank-five row with sixteen single labels have an affine label-to-point map. Their labels can be written as $b+x$ on a four-dimensional vector space $W$, with $b=0$ and $x\ne0$ in the first case and $b\notin W$ and all $x\in W$ in the second. Every affine plane in these parameter sets is cut out by two independent tests both equal to one. For the punctured space this follows because the plane avoids zero. For the translated space, affine tests extend to linear ones on the label span. The image of each such plane is an intersection of two affine 3-flats on four points and has zero sum. For each nonzero $v\in W$ the differences between points at $x$ and $x+v$ are independent of the pair, since two distinct such pairs form one of those planes. Write this difference as $D(v)$, with $D(0)=0$. Chaining two differences starting away from the at most three forbidden labels gives $D(v+w)=D(v)+D(w)$. Thus the points are $p+D(x)$ for an injective linear $D$.

## 3. Components containing a row with fifteen or sixteen single labels

Join two rows when they meet. In any component containing a row $g$ of the second bullet, **every restricted address lies in $E$**. Write $\epsilon=1$ in the punctured case and $\epsilon=0$ in the translated case.

Any neighbor $h$ cuts $g$ along an affine hyperplane $H_h$ in the parameter space, with the origin removed in the punctured case. Indeed on $g$ the cut is affine, and the overlap bound forces size seven in the punctured case, excluding cuts of size eight. In the translated case all proper nonempty cuts have size eight. Thus in either case the size is $8-\epsilon$. At least two different hyperplane directions occur, since the basis rows separate all points on $g$.

By the table, neighbors are either of the same single-label form as $g$ or of the corresponding doubled form in the first bullet. In the punctured case they must contain all nonzero members of a three-dimensional label subspace. The rank-three profiles with omitted labels cannot do this and neither can any affine support avoiding zero. In the translated case they must have at least sixteen positions by the overlap bound and must contain eight distinct labels spanning dimension four.

The exterior labels of $h$, those on $h\setminus g$, lie in a single coset of $W$. In the doubled case they are the second copies of the common labels. In the single case they lie in a translate of the direction of $H_h$, by applying the same cut description to $h$. Whenever $H_h,H_k$ have different directions, the corresponding neighbors share $4-\epsilon$ points on $g$ and also meet outside $g$.

* If either neighbor has the single form, their overlap has size $8-\epsilon$.
* Otherwise both are doubled. On $h$ the values of $k$ on second copies are its values on first copies plus the same bit, by the common pair difference. There is at least one value one among them.

Thus the exterior cosets modulo $W$ agree, even for neighbors cutting parallel hyperplanes by comparison with a different direction.

Suppose a row $l$ disjoint from $g$ meets a neighbor $h$. It contains all of $h\setminus g$. For a doubled row this follows from the common pair difference. For a single row in the punctured case the two cuts on $h$ would be disjoint punctured linear hyperplanes, which is impossible. In the translated case two disjoint eight-point cuts simply cover $h$. Now every neighbor cutting a different direction shares an exterior point with $h$ and must likewise have its exterior contained in $l$. Comparing with one of these neighbors also handles all parallel cuts. Therefore $l$ contains all exterior positions.

For the punctured case the neighbors are all doubled and their exterior halves together contain at least eleven distinct labels spanning $W$. Hence $l$ is of the same single form as $g$. In the translated case two neighbors with different cut directions give two entire affine label hyperplanes of different directions in the common exterior coset. Thus $l$ has at least twelve distinct labels, and has size at least sixteen by its eight-point overlap with $h$. The table again forces the same single form as $g$. No second row disjoint from $g$ can touch a neighbor, since it would share at least eleven positions with $l$. Nor can it touch $l$ alone, since a cut of size $8-\epsilon$ cannot avoid these positions. Hence this component is covered by the two disjoint rows $g,l$. Each restricted address is a sum of affine planes and belongs to $E$.

In the remaining case the component consists of $g$ and its neighbors. Write the exterior labels as $q+x$ for $x\in W$ using the common coset, choosing $q=0$ if that coset is $W$. All exterior points have the form
$$
                      p'+D(x) \ \text{ at label }\ q+x.             \tag{4}
$$
Indeed on each neighbor $h$ separately the differences of exterior points coincide with $D$ of the differences of their labels. For a doubled row this follows by the common pair difference. For a single row its own affine map has linear part agreeing with $D$ on the direction of $H_h$, since all common labels are shared with $g$ and their differences span that direction. Differences of exterior labels in $h$ lie in that direction. Hence (4) holds with a constant for each neighbor. Shared exterior points identify these constants, using a different hyperplane direction as intermediary whenever needed. In particular exterior labels occur only once, since all point functionals are distinct.

Complete (4) formally to the full four-space $x\in W$. Any missing point with $q+x\ne0$ must be the zero functional. To see this, a neighbor $h$ evaluates to one on exactly eight points of this formal flat, since $hD$ is a nonzero linear form. Except for a doubled neighbor in the punctured case, $h$ already contains all eight. That exceptional neighbor contains the seven indexed by $H_h\setminus\{0\}$ with $q=0$, and its eighth one is at $x=0$. All other basis rows vanish on the entire formal flat, since they vanish both on $D(W)$ by their values on $g$ and on at least one actual exterior point. This proves the assertion. Now a label test on $q+x$ selects an affine 3-flat, the whole formal flat or the empty set. It never selects a missing zero label. Partitioning into affine planes and omitting the zero functional gives an element of $E$. The part on $g$ also lies in $E$, completing the claim.

## 4. A symmetric correction for all other rows

On all remaining positions begin with the indicator $z_\lambda$ of each label. The only rows with odd label multiplicities have rank two. For a rank-two row $g$ write $W_g$ for its two-dimensional label span. The three nonzero labels are $a,b,c=a+b$, allowing multiplicity zero. On any intersection $g\cap h$ with a basis row $h$, including $h=g$, (3) implies that the three label counts have the same parity $\eta(g,h)$.

**If $\eta(g,h)=1$ then $h$ has rank two with the same label span.** All three labels occur. Each pair of their counts sums to at least four. Indeed the positions with the two labels on $g$ form a test, and its cut by $h$ has point sum zero by (3), so a nonempty cut has at least four distinct points. Thus at least two of the three labels occur at least three times in $h$. Among the other remaining ranks, the only profile with two such multiplicities and support containing a triple $a,b,a+b$ could be the rank-three profile $(0,2,2,2,2,4,4)$. Its two high multiplicities occur where both exceptional test forms are one, and their sum is absent. This proves the claim.

For each fixed label span $W$, the matrix $T=(\eta(g,h))$ indexed by the rank-two rows of this span is symmetric. Its diagonal vector belongs to its image, since $x^\top T x=\operatorname{diag}(T)\cdot x$ vanishes on its kernel. Solve $T y=\operatorname{diag}(T)$ over the binary field. For each selected row $g$ with $y_g=1$, toggle in each of the three indicators exactly the positions of its own label on $g$. These changes preserve pairwise disjointness. Their commutation tests on any row outside the group are zero by the claim. Within the group the linear system cancels precisely the original odd multiplicities.

Finally each toggle of this kind changes the matrix $\sum_\lambda\lambda z_\lambda$ by its original restriction to $g$. This belongs row by row to $E$. Indeed in every rank-two profile the linear test code has a basis of tests of weights eight or twelve, as one sees from the table. Such tests belong to $E$ by Section 2. Therefore the corrected indicators still generate every address modulo $E$, and their total weight is at most $m\le n$. This proves (1).

## Verification and scope

Three standard-library checks supplement the mathematical proof. Run **python3 -IB check.py**, **python3 -IB check16.py** and **python3 -IB check17.py**. The [first output](checks.txt) covers sizes through fifteen, including the intersecting-plane exclusion. The [second](check16.txt) covers the full table through sixteen, odd overlaps, affine cuts and the diagonal property for 33,866 symmetric matrices. The [third](check17.txt) checks the size-seventeen arithmetic and the example below. See the [research record](trace/README.md). These finite calculations do not verify the global argument.

**Why the exception matters.** A single row of size seventeen can satisfy the local moment tests with the excluded profile. In a binary affine five-space use coordinates $(u,v)$ of dimensions three and two. Choose three distinct values $u_i$ in a common affine plane of the first factor. Use the twelve points $(u_i,v)$ and all remaining five points on $v=0$. The singleton at $(u_i,0)$ has label $e_i$, its three companions have label $e_i+\mathbf 1$, and the five remaining points have label $\mathbf 1$ in binary dimension three. The pair-sum tests on the labels select two parallel planes, and the triple-sum test selects $v=0$. Each such support is an affine 3-flat and these tests span the dual, proving the required degree-two moment identities. This local configuration allows both a seven-distinct-label cut and a cut with multiplicities $(1,3,3)$, so the neighbor restrictions used in Sections 3 and 4 would need new arguments. The example is only a local configuration.

The recent [Li et al. preprint, §2.1](https://arxiv.org/pdf/2612.39619#page=8) fixes complementary logical qubits in zero for its addressable subset. [Section 5.3, equations (5.59)–(5.60)](https://arxiv.org/pdf/2612.39619#page=51) also gives physical rotations of level $\ell+2^{\ell-1}-1$, which is six for logical T. It does not establish that those physical rotations are integer powers of T. Simply promoting complementary logical Z operators to stabilizers on the same qubits cannot keep bounded-weight generation when any are added. Every generating set of the enlarged group has an element outside the original stabilizers, which is an original nontrivial logical Pauli of weight at least $d$. These points leave room for a different extension or gate synthesis.

OpenAI Codex assisted with research, proof development and verification.
