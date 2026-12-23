# When does a prediction depend on the Heisenberg cut?

Qingyun Qian · [PC-1201](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1201)

## Summary

For a fixed preparation, cut dependence is exactly a nonzero overlap between surviving inter-record coherence and a **centered** downstream effect, for some accessible change of description. For arbitrary input states there are only two ways of being independent: a common submeasurement up to success scaling, or a common constant response. Four basis components suffice for a pure witness whenever any preparation works, and four can be necessary.

We give operational free transformations and exact costs at the prediction interface, and a separate test for global records. For two friends, their two independent binary cut choices and one fixed final Wigner instrument, we determine exactly when an experiment with no supported global assignment exists. Order the friend alphabet sizes as $2\le m\le n$. The criterion is

$$
(m\ge3 \text{ and }n\ge4)\quad\text{or}\quad (m=2\text{ and }n\ge9).
$$

If the fully coherent Wigner law must support every outcome possible on the fully recorded cut, only the first branch remains. The smallest product is 12. A real orthogonal measurement on two initially independent laboratories attains it. No postselection is needed and even the full distribution of Wigner's output is unchanged by the cuts.

## 1. Interface and exact fixed-state test

We use the setting-conditioned predictions of [Vilasini and Woods, Definition IV.1](https://arxiv.org/abs/2209.09281). Fix a finite-dimensional circuit, a common query $a$ (possibly a tuple or an indicator of an event), evidence $b$, and the settings $x$ in which both are accessible. Distinct settings in the comparison may differ only on other records. Keep all conditioning events explicit. Where the evidence has probability zero there is no conditional prediction. We separately record which settings are defined.

Pull back the terminal joint events by the adjoints of the actual channels and instruments, including all other records summed out. This gives positive input effects

$$
E_{xa}=\mathcal I_{x,a,b}^*(I),\quad F_x=\sum_a E_{xa}\le I,\quad
s_x=\operatorname{tr}(\rho F_x),\qquad
p_x(a)=\operatorname{tr}(\rho E_{xa})/s_x.
$$

Here $\mathcal I_{x,a,b}$ is the trace-nonincreasing map for the specified records. A scalar prediction uses the two outcomes event and complement. Fixed ancillas are included in the channels. For any pair $x,y$ the following two-copy observable gives a preparation-space test:

$$
W_{xy,a}=\operatorname{Sym}\left(E_{xa}\otimes F_y-E_{ya}\otimes F_x\right),
\quad
\operatorname{Sym}(M)=\tfrac12(M+\mathsf S M\mathsf S),
$$

where $\mathsf S$ swaps the copies. Its mean on $\rho^{\otimes 2}$ is $s_xs_y(p_x(a)-p_y(a))$ for positive successes, and zero if either success is zero. Thus some nonzero mean is necessary and sufficient. The witness depends only on the channels and the query. We next give its local physical content.

### One cut, including evidence after the cut

Stop the circuit just after the friend's coherent premeasurement. Let $\sigma$ be the state there, including any other systems, flags and prior classical branches needed to represent the future. Earlier evidence can be retained as flags or a subnormalized prefix. A recorded outcome, when summed out, applies $\Delta(\sigma)=\sum_i P_i\sigma P_i$ in the orthogonal record sectors. Conditional downstream control on those sectors can be represented coherently by controlled channels. Here changing the cut inserts the pinching only. For genuinely different subsequent controls see below.

Pull the joint effects back to this same slice, as $G_a$ and $G=\sum_a G_a$. Use subscripts 0 and 1 for the coherent and recorded alternatives. For positive successes,

$$
\begin{aligned}
 s_0[p_0(a)-p_1(a)]
 &=\operatorname{tr}\left[(\sigma-\Delta\sigma)(G_a-p_1(a)G)\right]\\
 &=2\operatorname{Re}\sum_{i<j}
 \operatorname{tr}\big[P_i\sigma P_j(G_a-p_1(a)G)P_i\big].
\end{aligned}
\tag{1}
$$

Indeed the expectation of the centered effect on $\Delta\sigma$ vanishes. This test identifies *which* off-diagonal blocks of the preparation and instrument can matter. A nonzero block of just one operator, or even nonzero blocks of both, does not suffice. Phases can cancel, and a change of the probability of the evidence alone is not a change of the conditional response. In the unconditioned case $G=I$. With a sharp binary downstream test and a qubit record, $|+\rangle$ tested in the $Y$ basis gives zero gap despite coherence and incompatibility. Testing in the $X$ basis gives gap $1/2$. Here the kets and bases are those of the two-dimensional encoded lab.

For a more general pair of replacement channels $\Lambda_x,\Lambda_y$ with common prefix and common suffix, replace $\sigma-\Delta\sigma$ by $(\Lambda_x-\Lambda_y)(\sigma)$ and the centering probability by $p_y(a)$, with $s_x$ on the left. Disconnected lists of allowed comparisons can always be tested by the input witnesses for the desired pairs.

### Many independently switchable cuts

For $d$ sectors one has $\sigma\le d\Delta\sigma$. This follows on any vector by Cauchy–Schwarz applied to the sum of its $d$ images under $\sqrt{\sigma}P_i$. Consequently a possible common event stays possible on recording another unqueried friend, and

$$
s_1 p_1(a)\ge s_0 p_0(a)/d,\qquad
\operatorname{TV}(p_0,p_1)\le 1-\frac{s_0}{d s_1}.
\tag{2}
$$

Here $\operatorname{TV}$ is half the $\ell^1$ distance. The second inequality follows by extracting the indicated multiple of the first law from the second. With no postselection it is sharp: prepare an equal superposition of all $d$ records and test its projector.

On the full binary cube of the other cuts, positive-success settings are therefore an upper set. Any two are connected through their coordinatewise join by paths of positive success. Hence (1) on **one** edge for some outcome is necessary and sufficient for dependence anywhere in this cube. The other cuts must be held at the background of that edge. Testing just one fixed background need not suffice. For restricted settings the two-copy criterion still applies directly.

## 2. Complete measurement classification and a sharp sparse witness

Allow arbitrary initial density matrices on the specified input space. Delete settings with $F_x=0$. The following are equivalent:

- Every conditional prediction for this query is cut independent for every input wherever defined.
- The same is true on all pure inputs having at most four nonzero coordinates in a prescribed orthonormal basis.
- At least one of the following descriptions holds, simultaneously for all remaining settings and outcomes:
  1. **Common submeasurement.** There are positive $E_a$ and $c_x>0$ with $E_{xa}=c_x E_a$.
  2. **Constant response.** There is one probability vector $q$ with $E_{xa}=q_a F_x$.

The empty case is vacuous. For a restricted input subspace first compress all effects to it. A fixed classical list of allowed inputs or a restricted nonlinear preparation family should instead be tested on that family using Section 1.

**Proof.** On a vector $z$ consider

$$
 (z^* E_{xa} z)(z^* F_y z)-(z^* E_{ya} z)(z^* F_x z).
\tag{3}
$$

It vanishes automatically at zero success. Each monomial involves at most four coordinate indices, so vanishing on all coordinate subspaces of dimension at most four kills every coefficient. Treat $z$ and its conjugate as independent polynomial variables. This is justified by the invertible complex-linear change from the real and imaginary parts, and polynomial uniqueness on the real locus.

If some $F_x$ has rank one, positivity and $E_{xa}\le F_x$ imply $E_{xa}=q_aF_x$. Equation (3) and cancellation in a polynomial domain then give the same response at every setting. Otherwise every nonzero denominator has rank at least two. A bilinear polynomial $w^T F_x z$ of rank at least two is irreducible: a nontrivial factorization of the homogeneous quadratic would have two linear factors, one in each block, giving rank one. If two denominators are nonproportional, these irreducibles are coprime. Equation (3) forces $w^TF_x z$ to divide $w^TE_{xa}z$ for each $a$, giving a constant response at $x$, then everywhere. If all denominators are proportional, cancellation gives the identical proportionality of every numerator. Conversely either description works for every mixed input by direct substitution. This proves the equivalence.

This gives a finite channel test without searching over states. For a constructive pure witness one may test each at-most-four-coordinate subspace on a grid with each real and imaginary part in $\{0,1,2,3,4\}$, omitting zero and normalizing. A polynomial of individual degrees at most four vanishing on this grid vanishes identically. A nonzero value already guarantees both successes.

**Sharpness for a binary friend.** Write $X_{ij}=|i\rangle\langle j|+|j\rangle\langle i|$ on a four-level input. Set $A=X_{12}/8$, $D=X_{34}/8$, $F_0=I/2$, $F_1=I/2+D$, and $E_{x,\pm}=F_x/2\pm A$. Complete with failure $I-F_x$. In (3) for the plus event one gets $\langle A\rangle\langle D\rangle$. Every three-coordinate input vector gives zero, whereas the equal four-term superposition gives a nonzero value.

To realize the effects, prepare an independent friend by a coherent copy of a uniform bit in superposition. The encoded lab is $|+\rangle$ at cut 0 and the equal mixture of $|\pm\rangle$ at cut 1. Wigner measures that basis and applies to the four-level input a three-outcome POVM with effects $F/2\pm A,I-F$, using $F=I/2$ on plus and $F=I/2+2D$ on minus. These are positive since $A,D$ act on disjoint pairs and have norm $1/8$. Averaging on cut 1 realizes the stated effects. Wigner's control is fixed and has no access to the cut label.

### A quantitative version for two settings

Suppose the two normalized responses differ by at most $\epsilon$ in TV on every common input. For a common input $u$ put $r_u=s_x(u)/s_y(u)$ and $q_u=p_y(\cdot|u)$. For any two such preparations,

$$
\frac{|r_u-r_v|}{r_u+r_v}\operatorname{TV}(q_u,q_v)\le4\epsilon .
\tag{4}
$$

Mix the inputs with probabilities proportional to $1/s_y(u),1/s_y(v)$. The $y$ response is the equal mixture of $q_u,q_v$. The $x$ response differs by at most $\epsilon$ from their mixture with weights proportional to $r_u,r_v$, and by at most $\epsilon$ from the equal mixture. The distance between the two ideal mixtures gives (4). Thus strong state dependence and strongly varying relative success cannot coexist under uniform near-independence.

## 3. A resource theory for a specified prediction

Fix the preparation, query, evidence and a menu of settings of positive success. A use of the resource returns a sample of the **normalized** prediction $T(a|x)=p_x(a)$. With repeatable independent preparations this is implemented by retrying the same setting until the evidence occurs and hiding the retry count. Applications where the success flag or timing is also observed must retain it as an output and apply the theory to that larger channel. We make no assertion of equal physical cost per raw trial.

A free interface may choose a source setting by preprocessing the requested setting and process the returned record without a side channel from the setting. Shared randomness independent of the request is allowed. In equations these operations are

$$
T'(a'|x')=\sum_{\lambda,x,a}\pi_\lambda
  Q_\lambda(x|x')\,T(a|x)\,R_\lambda(a'|a).
\tag{5}
$$

These are operations on queried experiments. They include changing the menu, coarse-graining or randomizing records, and ignoring the apparatus. They are closed under composition and independent parallel use. They preserve constant channels, even when applied to one factor of a product with a free channel. Any constant channel can be produced for free by ignoring the source. Hence the free objects are exactly the cut-independent predictions. For a specified circuit one can expose any allowed query and apply these tests, or require independence for the whole list.

Two operational conclusions are useful.

1. **Conversion.** The complete test for one-use conversion under (5) is membership of $T'$ in the convex hull of the tables $R T Q$ for deterministic pre- and post-maps. This is a finite linear program since stochastic maps are mixtures of deterministic ones and the mixture index can be shared. The maximum TV distance between two columns cannot increase. It determines optimal equal-prior discrimination of two chosen cuts by the record, with success $(1+\max_{x,y}\operatorname{TV}(p_x,p_y))/2$, by choosing the event where one probability exceeds the other.
2. **Exact simulation cost.** Allow on a preselected fraction of trials a perfect channel sending the requested setting to the output side. Choose that fraction by a setting-independent coin. The least fraction needed to reproduce $T$ is

$$
C(T)=1-\sum_a\min_x T(a|x).
\tag{6}
$$

The unpaid component must be a common subdistribution and hence fits under the pointwise minima. Use those minima and simulate the residual when paid to attain equality. This cost is faithful and monotone by composition, equals TV for two inputs, and satisfies $1-C(T\otimes S)=(1-C(T))(1-C(S))$ by multiplication of the minima.

The normalization convention matters. Take two devices with deterministic conditional answers 0 and 1, respectively, and success profiles $(1,1/2)$ and $(1/3,2/3)$ across two cuts. Both conditional objects are free. Use the encoded binary friend of Section 2. The first device accepts plus and rejects minus, while the second accepts with probabilities $1/3,1$ on plus and minus. Mixing the devices equally **before** filtering and forgetting the selector gives probabilities $3/4$ and $3/7$ of answer 0. This is why (5) samples its shared coin once per normalized query. Hidden mixing of physical instruments followed by conditioning can create dependence.

### Which single-trial wirings preserve conditional independence?

There is also a complete answer for the following raw-trial interface. On request $j$, choose source setting $i$ with probability $Q_{ji}$, run it once and forward its success flag unchanged. On success, map the output distribution by a stochastic matrix $R_{ji}$, allowing arbitrary correlations with the setting selector. This description includes any internal randomness by averaging conditional on $(j,i)$ with $Q_{ji}>0$. Assume the selector has no side information about the source randomness.

Require preservation for every conditionally free source, allowing arbitrary positive success chances $s_i$ and a common answer law $q$. This universal criterion concerns arbitrary heralded devices, even if the physical circuits of interest realize only some success profiles. Delete unused source settings. The exact conditions are

1. $R_{ji}=R_i$ on every used edge, and
2. either all rows of $Q$ coincide or all $R_i$ coincide.

Indeed the resulting answer at $j$ is

$$
\frac{\sum_i Q_{ji}s_i R_{ji}q}{\sum_i Q_{ji}s_i}.
$$

Cross-multiply the answers at $j,k$. The coefficient of $s_i^2$ gives condition 1 by varying $q$. For $i\ne h$ the mixed coefficient now gives

$$
(Q_{ji}Q_{kh}-Q_{jh}Q_{ki})(R_i-R_h)=0.
$$

Thus nonproportional columns force identical response maps. If the columns form at least two proportionality classes, any pair in one class can be compared through a third column outside it. Otherwise $Q$ has rank one and its stochastic rows coincide. Conversely the equal-row case erases the request, and a common response map simply returns $Rq$. These wirings compose because they preserve the flag and the defining universal property. The proof also works if attainable success profiles contain an open set for each deterministic answer. This distinguishes physically wiring a trial from transforming a normalized answer.

## 4. Consistency across records

Take the finite family of setting-indexed record distributions $P_x$ on the accessible labels $C_x$. A label is identified across settings only when the question stipulates the same record. The following tests do not require agreement on overlaps to be assumed. Write $\Omega$ for the Cartesian product of all record alphabets.

- A common supported assignment exists iff the sets $\{\omega\in\Omega:P_x(\omega|_{C_x})>0\}$ have a nonempty intersection. Requiring extension of **each** possible local event is a stronger requirement, tested by imposing its coordinates in this intersection.
- A single probabilistic explanation by global records exists iff there are $q_\omega\ge0$, $\sum_\omega q_\omega=1$ with these marginals. In particular, if the all-recorded setting is present it already fixes $q$. In that case extension is equivalent to invariance of every common marginal relative to that setting. It is also equivalent to invariance of all common predictions when unconditional joint events are included. Equality of common joint laws implies equality of every defined conditional.

For arbitrary menus define the global weight by the linear program

$$
g(P)=\max_{q\ge0}\sum_\omega q_\omega,\qquad
 \sum_{\omega:\omega|_{C_x}=a}q_\omega\le P_x(a)\quad\text{for all }x,a.
$$

This is the common submodel construction of the [contextual fraction](https://arxiv.org/abs/1705.07918), here applied also to tables with changing overlap marginals. Then $g=1$ exactly for a common global law and $g=0$ exactly for no supported assignment. For the latter equivalence any supported assignment can carry the minimum of its finitely many positive local probabilities. For the former every row of inequalities must be saturated in total.

As free record transformations take mixtures of simulations that select an input context for each requested context and apply record maps which are restrictions of a single global assignment map. More precisely, for each shared seed there must be a function $\Omega\to\Omega'$ whose restriction to each requested output context depends only on the selected input context. The physical simulation uses that dependence locally. A dominated global subdistribution pushes forward to a dominated subdistribution of equal mass, so $g$ cannot decrease. These transformations compose and preserve products of globally consistent tables. Every global law is freely preparable by shared sampling. This record interface charges any failure of a global probability law, while (5) concerns one conditional query.

A cut-dependent query need not preclude a supported assignment. For the binary coherent friend tested in the $X$ basis, Wigner gets plus with certainty on the coherent cut and with probability one half on the recorded one. Plus together with either possible friend value still extends. Conversely consistency of a particular prediction does not ensure global records, as the next example shows. When probabilities disagree on overlaps, a support obstruction is not by itself a Bell or Kochen–Specker theorem with compatible, nondisturbing measurements. This distinction is important in comparing the present problem to [Nurgalieva–Vilasini §6](https://arxiv.org/abs/2502.03874) and the [GHZ–FR construction](https://arxiv.org/abs/2409.05491).

## 5. A sharp support threshold for two friends and one Wigner

There are two independently coherent or recorded friend instruments with $m,n$ values. Each coherent instrument sums its branch amplitudes, and recording decoheres the branches and retains the label. Wigner uses one fixed final instrument with outcome $w$. There is no external cut-dependent control. We compare the four tables on $w$, $(i,w)$, $(j,w)$ and $(i,j,w)$. The structural hypothesis is a common coherent refinement with branch amplitudes $v^w_{ij}$, vectors allowing residual systems. Explicitly, for each $w$ suppress its superscript and put

$$
T=\sum_{ij}v_{ij},\qquad R_i=\sum_jv_{ij},\qquad C_j=\sum_i v_{ij}.
$$

The probabilities are respectively $\|T\|^2,\|R_i\|^2,\|C_j\|^2,\|v_{ij}\|^2$ in the order above. This follows by purifying the preparation and fixed channels, inserting the two resolutions of identity on the records and applying the final outcome map, keeping any Kraus labels in a residual space. Inserting the recording instrument makes precisely the indicated alternatives distinguishable. We require all four tables to be normalized, with no subsequent filtering.

### Necessity

Suppose there is no common supported assignment. Fix $w$ with $T\ne0$. Put $I=\{i:R_i\ne0\}$, $J=\{j:C_j\ne0\}$. Then $v$ vanishes identically on $I\times J$, or any nonzero cell there would give an assignment. Both sets are nonempty and proper, since the rows in $I$ and columns in $J$ must carry nonzero sums. The three remaining rectangles

$$
I\times J^c,\quad I^c\times J,\quad I^c\times J^c
$$

have vector sums $T,T,-T$. For $r=|I|,s=|J|$ this gives

$$
\sum_{ij}\|v_{ij}\|^2\ge \|T\|^2
\left(\frac{1}{r(n-s)}+\frac{1}{(m-r)s}
             +\frac{1}{(m-r)(n-s)}\right).
\tag{7}
$$

For $m=n=3$ the coefficient for $(r,s)=(1,1),(1,2),(2,1),(2,2)$ is respectively $5/4,7/4,7/4,2$. Summing over $w$ contradicts normalization of the fully coherent and fully recorded tables.

If $m=2$ there is one row in $I$. Label it first for this $w$. For $j\in J$ the first row is zero. The differences $v_{1j}-v_{2j}$ sum to $-T$ over $J$ and $2T$ over $J^c$. Thus

$$
\begin{aligned}
\sum_{ij}\|v_{ij}\|^2-\tfrac12\sum_j\|C_j\|^2
&=\tfrac12\sum_j\|v_{1j}-v_{2j}\|^2\\
&\ge \tfrac12\left(\frac1s+\frac4{n-s}\right)\|T\|^2
\ge \frac9{2n}\|T\|^2 .
\end{aligned}
\tag{8}
$$

The last step is Cauchy–Schwarz. This bound still holds for $T=0$ by the first equality, without imposing any restrictions on such outcomes. Summing over $w$ gives $1/2\ge9/(2n)$, so $n\ge9$.

Moreover, at every $T\ne0$ the fully recorded squared mass strictly exceeds the column-only mass $\sum_j\|C_j\|^2$. The latter is exhausted by the single row on $J$ outside $I$, and the two rectangles over $J^c$ have positive mass. Therefore normalization requires some outcome with $T=0$ carrying fully recorded mass. This proves the additional support restriction in the summary. If one friend has only one label, a nonzero total must have a nonzero cell with both associated sums nonzero, so an obstruction is impossible.

### The 3 by 4 construction with identical Wigner laws

Prepare independent uniform superpositions on the two systems and copy each computational label to a fresh memory. In the joint encoded basis $|i,i\rangle|j,j\rangle$ Wigner measures in the real orthogonal basis with rows

$$
U=I-2\left(I_3-\tfrac13\mathbf1_3\mathbf1_3^T\right)
       \otimes\left(I_4-\tfrac14\mathbf1_4\mathbf1_4^T\right).
$$

Here $\mathbf1_d$ is the all-ones column. This is a reflection. A row $w=(r,c)$ has entries

| cell | $(r,c)$ | $i=r,\ j\ne c$ | $i\ne r,\ j=c$ | $i\ne r,\ j\ne c$ |
|---|---:|---:|---:|---:|
| $U_{w,ij}$ | $0$ | $1/3$ | $1/2$ | $-1/6$ |

The amplitudes are $v^w_{ij}=U_{w,ij}/\sqrt{12}$. The row sums of the displayed cell array are $\delta_{ir}$, its column sums are $\delta_{jc}$, its total is 1 and its squared norm is 1. Thus $w$ is uniform on twelve values at every setting. Recording only the first friend gives $i=r$ with certainty given $w$, and recording only the second gives $j=c$ with certainty. Recording both forbids their conjunction. This excludes every global assignment, for every $w$.

In fact every global law obeys the robust inequality

$$
P_{10}(i\ne r(w))+
P_{01}(j\ne c(w))+
P_{11}(i=r(w),j=c(w))\ \ge\ 1,
$$

by covering all assignments. Here the sum is zero. It stays below one under errors in the three tables whose TV distances from the ideal tables sum to less than one. Exact support zeros themselves need not survive noise. Conditional on $w$ the two designated equalities have probabilities $1/3$ and $1/2$ at cut 11, compared with one at their respective single-record cuts. Thus these queries have a resource even though the Wigner-only query is free.

### The 2 by 9 construction when Wigner support can change

Again start with two independent uniform superpositions and coherent copies. We give a fixed POVM. Given a three-element subset $S$ of nine columns, form two real arrays. Each pair below denotes the constant entries on $S$ and $S^c$ respectively:

$$
A=\begin{pmatrix}0&1/6\\1/3&-1/6\end{pmatrix}_{S,S^c},
\qquad
B=\frac1{\sqrt3}\begin{pmatrix}1/3&-1/6\\1/3&-1/6\end{pmatrix}_{S,S^c}.
$$

Use all $K=2\binom93$ choices of $S$ and row order, with both types of array $M=A,B$ as separate outcomes for each choice. Flatten each array into an 18-component vector. Use the effects

$$
\frac{18}{K}|M\rangle\langle M|.
$$

Here is a completeness check. The four scalar quantities are the cell squared norm, sum of squared row sums, sum of squared column sums and squared grand total. They are respectively

$$
A:(2/3,1,1/3,1),\qquad B:(1/3,0,2/3,0).
$$

Average $|A\rangle\langle A|+|B\rangle\langle B|$ over the $K$ choices. The average has trace one and is invariant under row and column permutations. Its off-diagonal entries have just three classes: same row, same column, or different in both. The equalities of the row and column quantities to the trace give zero for each of the first two classes by summing the corresponding ordered pairs. The grand-total equality kills the third. The average is therefore $I/18$.

On the uniform input the cell amplitudes are $M_{ij}/\sqrt K$. Type $B$ cannot occur at cut 00. For type $A$, the only nonzero row sum is in the designated first row and all nonzero column sums lie in $S$. Their entire intersection is zero. Consequently neither type permits an assignment. There is no discarded outcome.

### Extension and scope

For larger alphabets containing either base rectangle, use the uniform product input on the full alphabets. Embed the base POVM separately on each subrectangle of the required sizes, keeping the subrectangle as part of Wigner's single output. Divide the effects by the number of such rectangles containing a fixed cell. Completeness follows by counting each cell projection, and the four amplitude sums for each outcome are changed only by a common scale. The obstruction persists, with every friend label used. In the first branch identical Wigner marginals persist. All POVMs need only act as specified on the encoded subspace and can be completed on its orthogonal complement. They can equally be implemented by a fixed isometry and projective readout.

This proves the exact threshold in the stated architecture. It is a bound on friend record alphabets, not a lower bound on the Hilbert-space dimension of every possible multi-agent paradox. The state and measurement tests in Sections 1–2 do not require this architecture. The assignment obstruction is an operational incompatibility of the tables with a common record. Further hypotheses about trust, access or spacelike separation in particular no-go theorems are separate.
