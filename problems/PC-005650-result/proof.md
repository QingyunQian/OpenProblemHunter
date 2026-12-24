# Witnessing a finite photonic instrument family

This is a theoretical construction and a worked noise demonstration. No experimental counts are asserted. Fix a calibrated $`D`-dimensional single-photon input, finitely many settings $`x` and outcomes $`a`, and finite characterized output spaces (include vacuum or an explicit loss flag). Under the null a trace-preserving encoder instrument sends a quantum memory of dimension at most $`d` and unrestricted classical information to a decoder that learns $`x`. The encoder receives neither $`x` nor a hidden preparation label. There is no extra quantum side channel or previously shared entanglement. Decoder operations include all quantum outputs. A family inside this model cannot be excluded by any valid witness.

## Exact convex description

Use unnormalized Choi matrices, reference first, so probabilities for input $`\rho` and output effect $`E` are $`\operatorname{Tr}[(\rho^T\otimes E)J_{a|x}]`. The model is exactly

```math
J_{a|x}=\sum_b R^b_{a|x},\quad R^b_{a|x}\succeq0,\quad
\sum_a\operatorname{Tr}_{\rm out}R^b_{a|x}=T_b,\quad
\sum_b T_b=I_D,\qquad \operatorname{rank}T_b\le d .
```

Crucially $`T_b` is shared by all settings. Refine the encoder's classical branch to a single Kraus matrix $`K_b` to obtain necessity with $`T_b=(K_b^\dagger K_b)^T`. Conversely choose $`K_b` with this Gram matrix transposed back, mapping onto a memory of the indicated rank. If $`L_{baxj}` are Kraus matrices of the branch maps then $`\sum_{a,j}L^\dagger_{baxj}L_{baxj}=K_b^\dagger K_b` for every $`x`. They annihilate $`\ker K_b`. The decoder matrices $`L_{baxj}K_b^+` on this memory are trace preserving in aggregate and compose to the required maps. Omit zero branches. Normalizing each nonzero branch by $`\operatorname{Tr}T_b` gives a compact atom set (closed rank condition and bounded positive matrices). The weights total $`D`. Carathéodory in the finite real space of tuples therefore handles even continuous side information.

## Turning a subspace search into a complete exclusion test

A restriction to a finite menu of supports alone is an inner approximation and can give false exclusions. For $`d<D`, take an operator-norm $`\delta`-net of isometries from $`\mathbb C^d` into $`\mathbb C^D`. For example round real and imaginary entries on a grid of mesh $`\delta/(4\sqrt{2Dd})`, keep full-rank matrices and take their polar isometries. Rounding costs at most $`\delta/4` in Frobenius norm, and the polar correction costs no more in operator norm by the singular-value bounds, for $`0<\delta<1`. Only the range projectors are needed, obtainable exactly from the grid matrices.

Introduce a positive tuple for each menu support, with the branch marginal equalities above and reference supported on that subspace. Impose $`\sum_b\operatorname{Tr}T_b=D`. For the true candidate tuple $`J` require physicality (positivity and total marginal identity for each setting), and for every $`x` impose

```math
\sum_a\|J_{a|x}-\sum_b R^b_{a|x}\|_1\le 2D\delta .
```

Do **not** require the rotated menu marginals themselves to sum to the identity. This is an SDP using positive and negative parts for each trace norm.

Indeed positivity forces the original branch to be supported on the reference support of $`T_b`, by tracing against its kernel. Embed that support in an isometry $`V` of width $`d`. Replacing $`V` by its neighbor in the two factors of each positive Choi block costs at most $`2\delta` times its trace by the triangle inequality. Merge equal menu supports. This proves inclusion. Conversely any limiting feasible tuple as $`\delta\to0` belongs to the compact scaled convex hull of atoms above, since the menu sums do and the errors vanish. Its true marginal is identity. Hence every nonsimulable family is excluded at a sufficiently fine finite resolution.

With informationally complete trusted preparations and output effects, map the outer SDP to probability coordinates. A nearest point $`p_*` to a proposed alternative $`p` outside that convex compact image gives coefficients $`c=p-p_*`. Every null probability table $`z` has $`c\cdot z\le c\cdot p_*` by the projection inequality. Equivalently upper-bound the support function by a verified dual feasible point, allowing for any rounding. This uses outcomes and output tomography together. A non-injective design can only separate alternatives outside the projected null set. Learn coefficients on independent training data or fix them before testing.

## Six input states and a direct inequality

Use the path and discrete Fourier bases of a three-path photon, $`D=3`, with equal probabilities for all six inputs. Select the corresponding basis as decoder setting. Test whether the reported outcome guesses the index, scoring erasure as failure. If the device instead prepares the guessed basis state, use trusted output detection in that basis as part of the decoder. This same bound applies for any two mutually unbiased bases in dimension $`D`:

```math
S\le B_d=(1+\sqrt{d/D})/2 .
```

To see this, prepare half a maximally entangled pair through the encoder and measure the retained reference in the conjugate basis. This produces precisely the requested input ensemble. Condition on the encoder's message, whose distribution is independent of the basis. Write $`P_i,Q_j` for the two reference basis projectors, and $`A_i,B_j` for the two decoder guess POVMs on memory of dimension $`m\le d` (assign failures arbitrarily for an upper bound). The two success effects $`P=\sum_i P_i\otimes A_i`, $`Q=\sum_j Q_j\otimes B_j` are positive contractions. Then

```math
\|P+Q\|\le1+\|\sqrt P\sqrt Q\|
\le1+\sqrt{\operatorname{Tr}(PQ)}
=1+\sqrt{m/D}.
```

The first inequality uses the Gram block matrix for the row $`(\sqrt P,\sqrt Q)`, bounding the diagonal by identity and the off-diagonal part by its norm. The trace uses unbiasedness and both POVM sums. Divide by two and average over messages. This bound need not be tight.

Consider noisy measure-and-prepare maps measuring $`vP_{i|x}+(1-v)I/3` and re-preparing $`P_{i|x}`. With independent erasure probability $`\ell` their score is $`(1-\ell)(1+2v)/3`. Thus to exclude a two-level memory without other errors it suffices that $`v>(3B_2/(1-\ell)-1)/2`. At zero erasure this threshold is about $`0.8624`.

## Error budget

Assume fresh private randomized challenges, stable instruments and independent trials. No postselection on detections is allowed. For each test probability, input trace distance at most $`\alpha` and output-event operator error at most $`\beta` shift it by at most $`\alpha+\beta` by contractivity. A further fraction $`\gamma` of arbitrary bad trials costs at most $`\gamma` on a binary score. For a generic linear witness multiply the per-probability bounds by absolute coefficients and sum. For $`M` separately sampled probabilities use simultaneous Hoeffding radii $`\sqrt{\log(2M/\eta)/(2n_j)}` and the same absolute weighting. Include the calibration failure probabilities separately.

For the directly randomized binary game, reject if

```math
\widehat S>B_d+\alpha+\beta+\gamma+\sqrt{\log(1/\eta)/(2n)} .
```

For example $`v=0.97`, $`\ell=0.02` gives expected ideal score $`0.9604`. With $`n=10000`, $`\eta=0.001`, $`\alpha=\beta=0.004` and $`\gamma=0.002`, the rejection threshold is below $`0.937`. Even allowing the full systematic shift downward on the alternative, the mean exceeds that threshold. The supplementary calculation gives the numbers for this design.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
