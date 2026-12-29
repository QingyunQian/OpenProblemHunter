# An inverse down-quark sum rule from a rank-one doublet and two flavon equations

## Flavor sector

Choose the flavor scale $F=10^5$ GeV as an independent model parameter. Match to the SM in the unbroken phase at $\mu=F$ in $\overline{\rm MS}$. In the ratios of running masses the common Higgs factor cancels. Here is a local flavor EFT implementation. Its matching parameters are dimensionless background fields in units of $F$.

Let $w=h_1+i h_2$ collect a real doublet and put $T=h h^t$ with $h=(h_1,h_2)^t$. Map this symmetric tensor to a real triplet by the **isometric** singlet-plus-doublet map, up to an overall scale,
$$
 z_j=|w|^2+\sqrt{2}\,{\rm Re}\left(w^2 e^{-2\pi i j/3}\right),\qquad j=0,1,2 .
$$
Indeed for arbitrary $T$, substitute $\operatorname{tr}T$ and $T_{11}-T_{22}+2iT_{12}$ for $|w|^2$ and $w^2$. Then $\sum z_j^2=6\operatorname{tr}(T^2)$. This fixes the relative normalization of the two representations. The operations $w\to e^{i\pi/3}w$ and $w\to\bar w$ induce cyclic permutation and reflection on $z$. Use the same family permutations for all other triplets. The isometric coupling is a choice of dynamics in this model. Permutation symmetry alone would allow another relative normalization.

For two real scalar triplets $A,B$ use the following dimensionless alignment potential $V/F^4$, where all four coefficients are strictly positive:
$$
 \lambda(|w|^2-1)^2+\eta({\rm Re}\,w^6-C)^2+
 \alpha\sum_j(z_j A_j-1)^2+\beta\sum_j(z_j B_j-A_j)^2 .
$$
The last two are a sequence of linear response equations at the minimum. For example these terms can be used directly as scalar interactions in a cutoff EFT. Select $1/\sqrt{2}<C<1$, write $\phi=2\arg w$ in a representative chamber, and let $\phi=\arccos C/3$. Then $0<\phi<\pi/12$. The three numbers $1+\sqrt{2}\cos(\phi-2\pi j/3)$ are strictly positive in descending order. The smallest reaches zero only at $\pi/12$. All terms vanish simultaneously when
$$
 |w|=1,\quad A_j=1/z_j,\quad B_j=A_j/z_j .
$$
Every global minimum is of this form up to discrete transformations. There is no unspecific flat alignment modulus. The radial and angular equations have independent gradients because $\sin(3\phi)\ne 0$, and the remaining six equations have invertible block triangular Jacobian in $A,B$. The Hessian at zero potential is positive definite for canonical positive kinetic terms.

Use a common coupling $g>0$ to read out $B$,
$$
 {\cal L}_{d}=-g\sum_j B_j\,\bar Q_{Lj}H d_{Rj}+{\rm h.c.}
$$
Separate vector family phases of the down sector enforce diagonal alignment. The up Yukawa is a separate breaking spurion and can carry all CKM mixing. These are SM gauge invariant operators. For example with dynamical scalars the last coupling is a dimension-five interaction written using the field divided by $F$. No mixing of light quarks with massive vectorlike quarks, with its associated change of normalization, is required.

We specify precisely what is exact here. One may use the stationary background spurions and the displayed readout as a renormalized Wilson matching model for canonical SM fields at $F$. This defines the dimension-four coefficients directly, including the convention for finite matching terms. With dynamical scalar fields the potential and vertex give this matching at tree level. To impose it beyond tree level requires tuning the EFT. In perturbation theory use finite local coefficients in the flavor EFT to subtract the heavy threshold corrections to the zero-derivative potential, quark kinetic matrices and Yukawa vertex before reading the light $\overline{\rm MS}$ couplings. This is possible order by order since the hard parts for these operators are local, the EFT allows the same spurion structures as the corrections, and the stationary equations have nonsingular Jacobian. It does not change the light running scheme. No symmetry claim forbids other couplings, higher-dimension operators or different finite threshold terms in a more general theory.

## Consequences and data

Since $T$ has rank one, $\operatorname{tr}(T^2)=(\operatorname{tr}T)^2$. Also $\sum z_j=3\operatorname{tr}T$. Thus
$$
 y_j=g/z_j^2,\qquad
 K_{\rm inv}=\frac{\sum_j z_j^2}{(\sum_j z_j)^2}=\frac23 .
$$
This follows for the entire allowed interval of $C$, before fitting either parameter. The use of **positive** $z_j$ matters for the square roots in the question.

Normalize the inverse roots by the strange inverse root. They are $(u,1,r)$ with $r=\sqrt{y_s/y_b}$. Solving the quadratic for the large root gives
$$
 u=2(1+r)+\sqrt{3(1+4r+r^2)},\qquad y_d=y_s/u^2 .
$$
At 100 TeV the 2024-input SM evolution of Antusch, Hinze and Saad gives $y_s=2.22\,10^{-4}$ and $y_b=1.130\,10^{-2}$. These two inputs fix $g=6.3761\,10^{-5}$ and $C=0.843114$. The predicted $y_d=1.11721\,10^{-5}$ falls inside the reported $(1.12\pm0.02)10^{-5}$. The alignment has $z=(2.38896,0.53592,0.07512)$. In particular the inverse response has no singularity here. This compares the prediction directly with masses already evolved from low-energy data using SM running and matching, without choosing a crossing scale.

For a separate running check let $V$ now denote the CKM matrix. The one-loop equation for ratios is
$$
 16\pi^2\, d\log(y_i/y_b)/d\log\mu
 =\tfrac32(D_i-D_b),\quad
 D_i=y_i^2-\sum_{a=u,c,t}|V_{ai}|^2 y_a^2 .
$$
It follows from the diagonal elements of the left-handed Yukawa difference in the down basis. All family-universal terms cancel. The verifier uses fixed high-scale mixings and light Yukawas, with endpoint averaging for $y_t^2$. At 1 TeV it gives $d/b=0.0009615$, $s/b=0.019107$. With the published bottom normalization these give $1.347\,10^{-5}$ and $2.677\,10^{-4}$, compared to $(1.35\pm0.02)10^{-5}$ and $(2.68\pm0.03)10^{-4}$. This leading-log check is approximate. The direct high-scale comparison uses the published SM evolution. The intervals are marginal and the scales are correlated, so these comparisons do not constitute independent statistical tests.
