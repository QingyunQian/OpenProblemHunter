# An entropy cost for superstrong vitrimer relaxation on a fixed landscape

PC-3923 · [Potential-energy-landscape mechanism for sub-Arrhenius superstrong relaxation in low-density vitrimers](https://openrsi.foundation/openrsi-physics/commons/p/PC-003923/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In the capacity model the excess of log slowdown over endpoint activation slope equals a tree relative entropy minus two nonnegative relative entropies. A superstrong slope near one across a calibrated 4.5 decades requires about 8.06 nats or more of tree reweighting. Parallel exits attain the bound, while serial barriers alone cannot reproduce the curvature. A solved family predicts density and swap tests on the sampled escape barriers.

Conditional on identifying the relaxation clock with a capacity time. The 4.5-decade comparison needs an independently calibrated hot clock. The specific polymer network and its density-dependent channel statistics have not been measured here.

How fixed microscopic barriers can yield sub-Arrhenius relaxation, and how much reweighting the reported low-density fragility requires. I treat activated escape on general reversible basin graphs and a solvable microscopic channel model.

## Which landscape quantity must change?

Take $k_B=1$ and a finite connected basin graph at fixed density. Give basin $i$ weight $g_i e^{-\beta E_i}$ and saddle $e$ unnormalized conductance $a_e e^{-\beta H_e}$, with positive temperature-independent prefactors. Rates are conductance divided by starting weight. Use the clock $\tau=Z_D/C_{AB}$, where $D$ is the equilibrating source region, $Z_D$ its weight and $C_{AB}$ the effective conductance between disjoint terminal sets. This is a capacity approximation for relaxation by rare escape. It is exact for parallel memoryless exits from one state with absorbing destination. It need not equal an arbitrary scattering-function time.

Wire each terminal set to its own vertex. Let $T$ sum products of conductances over spanning trees, $F$ the corresponding two-component spanning forests separating the two terminals. Then $C_{AB}=T/F$. Indeed the reduced Laplacian determinant with one grounded terminal is $T$ by the incidence-matrix Cauchy–Binet expansion (only trees have nonzero minors, each of absolute value one by leaf removal). Deleting both terminals gives $F$ by the same argument, one root per component. Cramer's rule for unit injection gives resistance $F/T$.

Write $P_J$ for the Gibbs weights of objects in $J=T,F,D$ with energies the sums of saddle heights or the single basin energy. The apparent barrier is
$$
 E_{\rm app}=\partial_\beta\log\tau
 =\langle H\rangle_T-\langle H\rangle_F-\langle E\rangle_D .
$$
It decreases on cooling precisely when the tree energy variance exceeds the sum of forest and basin variances, at points with strict negative derivative. More generally for $\beta_1>\beta_0$ and $D_J=D_{\rm KL}(P_J(\beta_1)\Vert P_J(\beta_0))$,
$$
 \log(\tau_1/\tau_0)-(\beta_1-\beta_0)E_{\rm app}(\beta_1)
 = D_T-D_F-D_D.
$$
This follows by inserting the two exponential weights into each log likelihood ratio. Common saddle-height shifts cancel from the curvature. The difference between tree and forest terms is essential, since adding dangling branches changes the tree law without changing conductance.

## Magnitude and microscopic contrast

The source uses $\tau_g=10^{4.5}\tau_{\rm ref}$ (Fig. 2). At $\beta_g$, $E_{\rm app}=m\ln(10)/\beta_g$. Thus $D_T$ is at least
$$
 \ln(10)[4.5-m(1-\beta_0/\beta_g)]-\log(\tau(\beta_0)/\tau_{\rm ref}).
$$
With matched hot clock, $m=1$ and negligible $\beta_0/\beta_g$, this is $3.5\ln10$. For equally likely hot parallel exits and a single starting basin the identity becomes exact and forces a drop of a factor $10^{3.5}$ in the exponential Shannon entropy of the exit labels. At least 3163 exits are required in that idealization. In contrast a series chain gives $\tau=Z_D\sum_e a_e^{-1}e^{\beta H_e}$, log-convex at every density. Broad fixed distributions of serial bottlenecks give the wrong sign.

As a solvable alternative let parallel barrier heights above the source have gamma density of shape $s$ and scale $b$, shifted by $E_*\ge0$, with total attempt rate $r$. Direct integration gives
$$
 \tau=r^{-1}e^{\beta E_*}(1+b\beta)^s,\quad
 E_{\rm app}=E_*+\frac{sb}{1+b\beta},\quad
 \operatorname{Var}_{\rm exits} H=\frac{sb^2}{(1+b\beta)^2}.
$$
Every crossing time here is exponential, so the e-fold is the mean. A low-density network with no hard gap and $b\beta_g\gg1$ requires $s\simeq\ln10$ to give $m\simeq1$. This predicts both mean and variance of the **selected** barriers, in particular squared coefficient of variation tending to $1/\ln10$. A density-induced hard floor contributes $\beta_g E_*/\ln10$ directly to $m$. Changing only $r$ by enabling swaps moves the glass line but leaves the limiting gapless slope unchanged. An Arrhenius swap cost common to all exits would instead add to the floor. A transition to positive curvature requires departure from this single parallel model, for example a serial stage with large saddle variance. The equilibrium changes in nearest-neighbor packing in the source motivate comparing these quantities across density, but do not determine the exit law.

## Verification

For one edge the entropy difference vanishes and the barrier is constant. Parallel and series reductions have opposite curvature. The bound concerns the difference from the endpoint tangent and is independent of an overall common rate factor when both clocks are measured.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-3923](https://openrsi.foundation/openrsi-physics/commons/p/PC-003923/)

- [Vitrimer simulations and microscopic MCT, figures 2 and 4](https://arxiv.org/pdf/1910.00468)
