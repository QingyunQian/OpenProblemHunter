# Deterministic weak limits for the ordered planar Potts simplex

Use precisely the volume and boundary quantifiers of the question. Finite sets may have holes, and an exterior value zero means no interaction through that exterior vertex. I use connected finite sets increasing to the lattice. The holes move outwards and are filled in at the next stage. This does not settle a variant restricted to rectangular boxes, simply connected volumes or exterior values with no free symbol.

Fix finite $`\beta>\beta_c`$ and write $`\mu_i=P^i_{q,\beta}`$. The planar classification in the question implies that free boxes converge to $`\mu_*=q^{-1}\sum_i\mu_i`$. Indeed any subsequential limit is a DLR state and color symmetric, and symmetrizing its decomposition gives this same measure. The proof will use local changes of the free boxes. It never assumes independence of distant spins in $`\mu_*`$.

## A finite deterministic boundary device

Put an anchor at $`o=(0,0)`$, and choose an integer $`L\ge1`$. In a large square remove

```math
H_L=(\{1,\ldots,L+1\}\times\{-1,0,1\})
       \setminus\{(j,0):1\le j<L\}.
```

Give $`(L,0)`$ a fixed exterior color $`c`$ and give the other removed vertices the free symbol. The only active edge incident to the pin joins $`(L-1,0)`$, using the anchor for $`L=1`$. The active sites strictly between the anchor and the pin have no other neighbors in the volume. Thus there are exactly $`L`$ interactions from anchor to pin. There is no change to any coupling constant. Disjoint copies with separated enclosing rectangles retain a connected complement in sufficiently large boxes, with each thin path attached at its anchor.

For a local observable away from the hole, its expectation with this boundary equals its free-box expectation tilted by the positive local factor

```math
F_{L,c}=
 \exp\!\left(-\beta\sum_{e:\,e\cap H_L\ne\varnothing}
 [\sigma_{e^-}=\sigma_{e^+}]\right)
 \exp(\beta[\sigma_{(L-1,0)}=c]).
```

Each edge is counted once. Removing all incident couplings isolates the spins on the deleted sites, so their sum only contributes a constant. Restoring exactly the pin interaction gives the formula. For disjoint well-separated devices use the product of the translated factors. For fixed locations and fixed finite multiplicity we may first take the outer free box to infinity, obtaining this same tilt of $`\mu_*`$ by local convergence.

## Size and strict sign of one bias

Write $`F_L^0`$ for the first exponential. The normalizing factor $`\mu_i(F_L^0)`$ is independent of $`i`$. In the unpinned cut measure $`\mu_i^0=F_L^0\mu_i/\mu_i(F_L^0)`$, the anchor distribution is

```math
\mu_i^0(\sigma_o=a)=\frac{1-m_L}{q}+m_L[a=i],\qquad 0<m_L\le1 .
```

Here is why strict positivity survives the cut. In the wired Edwards–Sokal representation of phase $`i`$, finite open clusters have independent uniform colors and the infinite cluster has color $`i`$. Conditional on spins, each same-color edge is independently opened with probability $`1-e^{-\beta}`$, and unequal-color edges stay closed. Thus conditioning all edges touching the hole to be closed has likelihood exactly $`F_L^0`$. This finite event has positive probability. It is a bond event, so the anchor formula holds with $`m_L`$ the conditional probability of connection to infinity.

In the ordered phase an infinite cluster exists almost surely. Equivalently this follows from positive ordered magnetization giving positive probability and the zero-one law for the wired phase. The event is unchanged by finite edge modifications as an existence event. In particular after conditioning there is still some vertex in the unbounded component of the remaining graph with positive probability of belonging to an infinite cluster, by countability. The anchor is in this component (walk left), and the complement of the rectangle has a single unbounded component. Open a fixed finite path from the anchor to that vertex. The conditional edge-open probabilities on the path are bounded below by $`p/(p+q(1-p))>0`$ with $`p=1-e^{-\beta}`$, from the two possible cluster-count changes. Opening edges preserves the connection event and does not involve the deleted bonds. This proves $`m_L>0`$. No bound uniform in $`L`$ is required.

The unpinned path, conditional on its anchor, has transition probabilities proportional to $`\exp(\beta[a=b])`$ with constant row sum $`Z=e^\beta+q-1`$. Its transition matrix is $`J/q+\tau(I-J/q)`$ where $`J`$ is all ones and $`\tau=(e^\beta-1)/Z\in(0,1)`$. The last pin factor is $`Z`$ times the transition to $`c`$. Hence

```math
\mu_i(F_{L,c})=\mu_i(F_L^0)\frac Zq
 \big[1+(q[i=c]-1)m_L\tau^L\big].
```

Thus each copy favors exactly its own color, with log bias

```math
\delta_L=\log\frac{1+(q-1)m_L\tau^L}{1-m_L\tau^L}>0,\qquad
 \delta_L\longrightarrow 0 .
```

The exponential attenuation supplies arbitrarily fine increments, even at very low fixed temperature.

## Combining finitely many copies

For any fixed $`L`$, choose $`k_i`$ copies of color $`i`$. Place them very far from the tested neighborhood and each other. More precisely take successive limits of their translations in the infinite-volume tilted expectation, moving one copy at a time to infinity while the other finitely many supports stay fixed. For bounded local functions $`A,F`$ and a pure phase,

```math
\mu_i(A\,\theta_x F)\to \mu_i(A)\mu_i(F).
```

Indeed extremality gives tail triviality (otherwise conditioning on a tail event would split the Gibbs measure). Conditional expectations of $`A`$ given the exterior of growing boxes converge in $`L^1`$ to its mean by reverse martingale convergence. For remote translates the error is bounded by that $`L^1`$ difference times $`\|F\|_\infty`$. Translation invariance supplies the other mean. Applying this repeatedly works even if the finite number of copies chosen at that stage is very large.

Apply the argument to numerator and denominator in each of the $`q`$ phases separately. The limiting state near the origin has weights

```math
\pi_i=\frac{\exp(k_i\delta_L)}{\sum_j\exp(k_j\delta_L)} .
```

All common factors cancel. The order of the limits avoids any claim of uniform mixing for a growing perturbed region.

## Tuning and the actual increasing exhaustion

For target weights $`\alpha_i>0`$, take $`\alpha_*=\min_i\alpha_i`$ and $`k_i`$ a nearest integer to $`\log(\alpha_i/\alpha_*)/\delta_L`$. These are nonnegative and finite. Each unnormalized weight has a factor in $`[e^{-\delta_L/2},e^{\delta_L/2}]`$ relative to the desired ratio. Thus $`|\log(\pi_i/\alpha_i)|\le\delta_L`$. For zero target components first use $`(1-\epsilon)\alpha+\epsilon(1/q,\ldots,1/q)`$ and send $`\epsilon`$ to zero.

At stage $`j`$ approximate the desired weights to within $`1/j`$ in total variation. Require the same tolerance for each cylinder event on the box of radius $`j`$ in the separated-copy limit and then in the finite outer-box limit. There are finitely many such events, and the denominators are strictly positive. The iterated limits just proved allow finite positions realizing the first tolerance, all holes beyond both the previous outer box and the test box and mutually separated by at least one full layer. Then choose a finite free outer square containing all devices with margin and realizing the second tolerance. Its perforated volume contains the whole previous outer square and the radius-$`j`$ test box. This gives one deterministic increasing exhaustion. If desired the unused area can have arbitrarily small relative size by further enlarging the outer square.

It follows that every target mixture is in $`W_{q,\beta}`$. The other inclusion follows from the finite-range DLR property on any fixed test region eventually surrounded by the volume. Hence $`W_{q,\beta}=G_{q,\beta}`$ in the stated setting.

## Check

The program checks the pin-neighbor geometry, independently sums finite path weights for several $`q`$, and tests the rounding argument. Its illustrative positive anchor bias is a test parameter only. The proof of strict positivity at the true anchor uses the infinite-volume coupling above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
