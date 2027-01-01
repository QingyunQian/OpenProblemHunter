# PC-9618 · A hidden composition–shape coupling in the full single-view image law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Disentangling compositional from conformational heterogeneity away from binding sites in ensemble-averaged structural data](https://openrsi.foundation/openrsi-physics/commons/p/PC-009618/)

**Full solution**

The same data can arise with no composition dependence or with opposite composition-dependent changes far from the binding site. Even exact composition tags and all viewing directions do not suffice for general three-group distributions with one projection per particle. I prove the corresponding positive result for one and two tagged displacements, give exact conditional tests on libraries and exhibit a synthetic recovery with misclassification.

This answers the unrestricted recovery question negatively in the usual linear single-projection and ensemble density models. The positive boundary assumes labelled displacements, or a calibrated observation kernel on a library. No claim about a particular specimen, nonlinear scattering, or paired tilt movies.

## One projection per realization

Consider two composition classes $c=\pm1$ of equal frequency, distinguished by a bound ligand. An asymmetric, immobile core defines a common oriented frame. Include three small distinguishable groups in a distant domain. Their centers are
$$r_j=b_j+\ell x_j,\qquad j=1,2,3,$$
with fixed, separated anchors $b_j$, small $\ell>0$ and $x_j$ unit vectors. Use translated copies of fixed radial densities at those centers. This is a flexible density model with fixed displacement lengths. Anchors can be separated enough to preclude any collisions. The ligand is outside the moving domain. The argument also works for any fixed finite motifs translated without rotation. The core is identical, including its handedness, in all ensembles.

Give the observer the composition, exact pose and even the three projected displacements with their labels. For each particle the viewing direction $n$ is sampled independently of displacements conditional on composition. All directions can be covered. Knowing $P_n x_j$ with $P_n=I-nn^T$ suffices to synthesize the ideal projection since translations along the viewing direction disappear under line integration. Detector rotation within the plane is known. Identical laws here imply identical laws for the corresponding images after any common image formation channel, including a contrast transfer function and noise.

Use product uniform probability $d\mu$ on the three spheres and set
$$D=x_1\cdot(x_2\times x_3),\qquad d\mu_c^{(s)}=(1+csD)d\mu,\quad -1\le s\le1.$$
These are probability distributions by the determinant bound and symmetry. With $s=0$ the composition and distant domain are independent. At $s\ne0$,
$$\mathbb E[D\mid c]=cs\,\frac29.$$
Indeed $\mathbb E_\mu D^2=6/27$ by independence and $\mathbb E xx^T=I/3$. Each displacement still has zero mean and every pair has its unperturbed joint distribution. The change is a signed three-group correlation in the fixed internal frame. It is invariant under common proper rotations. The unconditional ensemble is unchanged.

For **each** fixed $n$, reflect all three displacements by $I-2nn^T$, leaving anchors, core and ligand untouched. This preserves $\mu$, reverses $D$ and fixes every projected displacement. The integral of $D$ against every bounded function of the projected tuple vanishes. Hence the entire conditional probability of every possible image event is independent of $s$. The reflection used in this integral can depend on $n$ since different particles supply the views. This is stronger than equality of low image moments. Even unlimited data with perfect binding-site tags cannot determine whether the distant correlation is composition dependent. For the conditional mean at $c=+1$ any estimator has worst-case expected absolute error at least $2/9$ over $s=\pm1$, by the triangle inequality under their common observation law.

Class-specific mean electron densities also agree. Even the expected squared modulus of a single-particle Fourier amplitude agrees since its expansion uses at most two groups at a time. Thus ordinary ensemble density, Bragg data from that mean density and such second moments cannot repair the ambiguity. This argument makes no assumption that all diffraction experiments reduce to a single mean. Composition frequencies alone, even if supplied independently, do not help.

## Exact boundary for labelled displacements

For any conditional law of $m$ such displacements, its characteristic function at $(k_1,\ldots,k_m)$ is learned whenever the $k_j$ lie in a common plane through the origin. Choose a view normal to that plane and evaluate the characteristic function of the projected tuple. Conversely equality on all these tuples implies equality of all labelled projection laws by Fourier uniqueness. Full angular support suffices by continuity. Independent additive displacement noise with known nowhere-zero characteristic function can be divided out at the law level, without a promise of numerical stability.

For $m\le2$ this is the whole Fourier domain, so the joint law in each observed composition is identified. For $m=3$ the counterexample proves failure. In particular in the ideal labelled setting one can still infer every conditional pair distribution even in a large assembly. Interpreting a reconstructed three-body correlation needs more. Two nonparallel projections of the **same frozen particle**, with matched labels and known poses, suffice here: the two projections together have zero kernel on each displacement. These positive results require the labels and frame, whereas the negative result remains valid when those are hidden.

## What to infer with an actual library

Let $p_{cj}$ be the unknown joint weights. Let $K$ map them to observation probabilities, with each column the likelihood law of a specified composition–conformation state. Pose distributions, missing views and classification errors must be calibrated or explicitly included. For binned data use a matrix with stochastic columns. Additional constraints, such as known composition fractions, are appended as rows. For exact data $b$, use the entire feasible set
$$\mathcal P=\{p\ge0: Kp=b,\ \mathbf1^Tp=1\}.$$
It must be nonempty. Uniform recovery of all joint weights requires and suffices for the augmented columns to be independent when all observations including extra rows may vary. A null vector would have zero sum and its two signs give two mixtures with equal data. Even at deficient rank a particular data set may determine a requested conditional law. For an event $J$ in class $c$, divide $\sum_{j\in J}p_{cj}$ by $p_c=\sum_jp_{cj}$ only for $p_c>0$. The **sharp** range is obtained by optimizing $\sum_{j\in J}z_{cj}$ with
$$Kz=tb,\quad \mathbf1^Tz=t,\quad z\ge0,\quad \sum_j z_{cj}=1.$$
Indeed $z=p/p_c$ and conversely $p=z/t$. Every coordinate range being a point is equivalent to a unique conditional law on that library. If a class can be absent, flag this separately. For $M$ bins and $N$ independent images replace equalities for empirical frequencies by intervals of half-width $\sqrt{\log(2M/\alpha)/(2N)}$, multiplying both endpoints by $t$ in the program. Hoeffding and a union bound cover all true frequencies with probability at least $1-\alpha$. Calibration errors and model misspecification are separate.

As a synthetic check, take binary composition and binary distant displacement sign with joint weights $(0.4,0.1,0.1,0.4)$ in row order. The equal marginals alone permit independence. With independent symmetric label errors of 10% and 20%, the observed joint probability of two positive labels is 0.322. The observed sign product has mean 0.288. Dividing by the two attenuation factors $0.8$ and $0.6$ recovers 0.6, hence distant positive fractions 0.8 and 0.2 conditional on positive and negative composition. If either error is 50% this channel loses the contrast. A [rational check](../views.py) also replaces each sphere by six axis points. It verifies the volume moment and single-view ambiguity for all three coordinate views and separation by paired views. The continuous proof above supplies arbitrary directions.

These conditional differences describe association. Establishing a causal ligand response requires control of other composition-related differences. A unique fitted ensemble under a regularizer is insufficient evidence that a general conditional law is determined.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009618/)

- [Covariance estimation for cryo-EM](https://pmc.ncbi.nlm.nih.gov/articles/PMC4331039/).
- [Mixture of neural fields](https://arxiv.org/abs/2412.09420) and [deformable Gaussian reconstructions](https://arxiv.org/abs/2512.21599) as examples of structured reconstruction approaches.

## Prior work on this problem

Particle covariance and joint reconstruction over structured families are established approaches. The result below concerns identifiability before fitting a prior. It uses equality of the full conditional image law even when the composition and pose are revealed. I found no earlier solution to this Commons question.
