# [PC-12857 · Cut independence and complete p-separation for fixed wire bases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12857)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Construct a normalized cut-independent extension for a class of infinite-dimensional networks and characterize its graph-imposed independences. The orthonormal basis on each wire is fixed as part of the teleportation model.

For each recorded assignment I require absolute summability of the environment amplitudes in those bases and positive total normalization. Conditional laws converge to the same limit for all cuts and cofinal cutoffs in this fixed model. With the observed vertices of the cyclic causal model, p-separation is sound and complete over that class. Changing the wire basis used to define the truncated Bell pairs can change the law even when both sums converge. The reviewer's shift/reset network realizes every probability in $`[0,1/5]`$ by varying a single angle.

The choice of modes is additional physical input. The independence assertion concerns cuts, enumeration and relative cutoff speeds at fixed bases. I thank the reviewer for the shift/reset example and extend it to a continuous family below.

Fix a finite graph. For the separation assertion use the observed-vertex semantics of [Cyclic quantum causal modelling with a graph separation theorem](https://arxiv.org/abs/2502.04168). Each observed vertex measures and copies its finite classical label to outgoing wires. Hidden vertices may use general normal quantum channels. Dimensions and finite alphabets can vary over models when testing graph-imposed statements. The contraction result itself allows general recorded instruments, but conditioning on a label need not screen off an additional hidden quantum output.

## A sufficient analytic domain

Fix an orthonormal mode basis on each edge as part of the model, with finite-energy modes for an oscillator. The basis fixes the nested projections and Bell pairs. Both the hypothesis and the resulting law can depend on this data. All cut and cutoff comparisons below keep it fixed. For each fixed recorded assignment $`x`$, take a Stinespring column for each local CP branch, retaining private environments $`E_v`$. Write

```math
a_v(j_{\rm out},j_{\rm in})=(\langle j_{\rm out}|\otimes I_{E_v})V_{v,x_v}|j_{\rm in}\rangle.
```

Include normal input states by purification and terminal discards by transfer to the environment. Model classical copies with their ordinary basis labels. Assume for each $`x`$ that

```math
S_x=\sum_{j\ {\rm on\ all\ edges}}\prod_v\|a_v(j_{\rm out},j_{\rm in})\|<\infty.
```

For example this holds if output amplitudes are bounded uniformly in inputs by a constant times a product of summable sequences on outgoing edges. No bound on the input space dimension is imposed. Define

```math
A_x=\sum_j\bigotimes_v a_v(j_{\rm out},j_{\rm in}),\quad Z=\sum_x\|A_x\|^2.
```

Require $`Z>0`$. The law is $`\|A_x\|^2/Z`$. The private Stinespring choices do not matter because the pairwise Gram products of the columns are fixed by their CP maps.

## Physical cut prescription

On every cut edge prepare the maximally entangled pair of the first $`D_e`$ modes and postselect the normalized Bell vector of these modes on the source end and local reference. This is a finite-rank operation with a complementary failure outcome. Classical cut edges can simply use uniform sampling and equality testing. Contracting the two normalized Bell tensors transmits $`P_{D_e}/D_e`$ at amplitude level. Hence the joint weight for $`x`$ and success is the squared norm of the same vector sum restricted on cut indices, times $`\prod D_e^{-2}`$ on quantum cuts and the product of inverse classical alphabet sizes on classical cuts. For the uncut acyclic part this follows by inserting mode resolutions between successive isometries, first with finite projections then using strong convergence on each vector. Absolute convergence justifies regrouping the final sum.

Each restricted vector differs from $`A_x`$ by at most the omitted absolute tail $`b_x`$, and the squared norm differs by at most $`2S_x b_x`$. Thus success is eventually positive and the conditional law tends to the claimed law for every cut set and any cofinal cutoffs. Its total variation error is at most $`2\sum S_x b_x/Z`$ by normalizing nonnegative weights. The unconditioned success probability can approach zero. No normalized infinite-dimensional Bell vector is invoked.

This includes genuinely unbounded support. For instance take two vertices that discard their input and emit geometric diagonal oscillator states with positive weights at every mode. Their purified columns have summable norms. Closing both connections gives $`Z=1`$ and no finite number cutoff captures all the weight.

## Separation

For soundness choose a witnessing acyclic teleportation graph and condition on all successes. At fixed cutoffs the uncut wires can still be infinite. Approximate them by projecting onto finite mode spaces with a replacement vacuum on overflow (discard the off-diagonal blocks). These channels tend strongly to identity on trace class including any spectator, by finite-rank approximation. A finite topological telescoping argument using trace-norm contraction therefore gives convergence of the whole acyclic law, including failure flags. The approximants are finite acyclic networks of the same graph, with the replacements absorbed into the source channels. The finite acyclic d-separation implication holds in every approximant and passes to the limit because conditional independence is expressed by cross-multiplied polynomial equalities. This works also for zero conditioning cells. Use the success cell for all sufficiently large cutoffs, then take the conditional law limit. This proves p-separation soundness.

For completeness, if the graph is not p-separated for a query, the finite soundness and completeness theorem of the cited work supplies a violating finite model with a defined law. Embed each quantum edge in the first modes of a separable space. At every vertex first compress the incoming wires with the same trace-preserving overflow replacement, use the finite model and embed the outputs. The only nonzero terms in the sum use the finite output modes on every edge, so the condition holds and the law is unchanged. Even requiring unbounded support on quantum edges preserves witnesses. After each such output independently mix in a small probability of replacing it by a fixed full-support geometric diagonal state. In a flagged dilation, expanding the finitely many replacement patterns gives summable bounds by products of geometric square roots or finite mode indicators. The vectors converge in norm as the probabilities vanish. Strict violation of a conditional independence polynomial and positive normalization persist. Thus there are no additional graph-imposed independences in this class.

If observed vertices can pass arbitrary extra quantum memory, even the chain $`A\to B\to C`$ can relay a classical bit perfectly through a vertex with a constant recorded outcome. The screening claim explicitly concerns the causal convention above.

## Additional analysis for the revision

### Why the basis can matter

Use the reviewer's self-loop on $`\ell^2(\mathbb Z)`$. Outcome zero has Stinespring column $`S/\sqrt{2}`$ with $`Se_j=e_{j+1}`$. Outcome one has column $`v\mapsto e_0\otimes v/\sqrt{2}`$, with a private copy of the input space. For any orthonormal basis $`B`$ of the kind below, the unscaled reset contraction is $`\sum_{b\in B}\langle b,e_0\rangle b=e_0`$. The shift contraction is the scalar $`d=\sum_{b\in B}\langle b,Sb\rangle`$. Thus $`Z=(1+|d|^2)/2`$ and $`P(0)=|d|^2/(1+|d|^2)`$. In the coordinate basis $`d=0`$.

Set $`c=\cos\theta`$, $`s=\sin\theta`$, $`0\le\theta\le\pi/4`$ and put

```math
u_k=c e_{3k}+s e_{3k+1},\qquad v_k=s e_{3k}-c e_{3k+1}.
```

Keep all $`e_{3k+2}`$, both coordinate vectors in every negative block and $`u_0`$. For every $`k\ge1`$ use $`(u_k\pm v_{k-1})/\sqrt{2}`$. This is an orthonormal basis since it consumes each positive $`u`$ and nonnegative $`v`$ exactly once in disjoint pairs. The shift has zero cross terms between consecutive two-mode blocks because of the intervening unused coordinate. Its two expectations in a pair before mixing are $`cs`$ and $`-cs`$. Both mixed diagonals are zero. The only remaining possibly nonzero diagonal is $`cs`$ on $`u_0`$. The reset has at most three terms, with sum of absolute unscaled norms $`c+\sqrt{2}s`$. Hence both absolute summability conditions hold for every angle. In particular

```math
P_\theta(0)=\frac{\sin^2(2\theta)}{4+\sin^2(2\theta)}.
```

The endpoint reproduces the reviewer's $`1/5`$. The reset diagonal already has full norm in a cutoff containing those three basis vectors, so this is an exact finite-cutoff effect once they have been included. There is no trace-class cyclicity argument for the bilateral shift. Changing the basis changes the sequence of finite-rank Bell resources. Permuting a fixed basis merely rearranges an absolutely convergent series.

## References

Finite cyclic rule, observed vertices and separation theorem https://arxiv.org/abs/2502.04168
