# Same-register energy amplification with a quadratic test on expander edges

[PC-5134](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5134)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the constant-site variant explicitly allowed, one can take c = 5/4 and saturation 1/4, with exact zero completeness, unchanged qubits, locality 2k, constant degree and a linear list for bounded incidence. The transformation is one step. It does not give two-site compression or establish energetic soundness of the specified tensor-network map.

## Argument

### Scope relative to earlier results

Constant-factor amplification with locality growth is already available in the literature. In particular see the discussion of earlier amplification in [Derandomised tensor product gap amplification](https://arxiv.org/pdf/2510.01333#page=4). Thus one should not read the literal constant-site alternative as requiring a breakthrough on the iterated quantum PCP problem. We give a direct same-register quadratic construction, without tensoring states, taking support projectors of nearly singular matrices or assuming the input terms commute. Our bound is on actual normalized energy. It is independent of the combinatorial soundness theorem in [Bafna, Nguyen and Zhang](https://arxiv.org/abs/2610.04952).

### Construction

Let $H=m^{-1}\sum P_i$ be as given. Place 400 copies of each **term label** and then zero projectors on a square of $M=\lceil\sqrt{400m}\rceil^2$ vertices. The vertex average is $K=\theta H$ with $\theta=400m/M\ge400/441>9/10$. Here m is positive. For a symmetric stochastic matrix T with uniform stationary distribution and all eigenvalues on constants' orthogonal complement at most $1/8$, sample a uniform vertex i followed by a T step to j. Write P,Q for the corresponding projectors including padding. Output the weighted average of tests
$$
 D_{ij}=I-(I-\tfrac23(P+Q))^2
       =\tfrac89(P+Q)-\tfrac49(PQ+QP).
$$
Each term is supported on the union of two supports. The scalar polynomial maps $[0,2]$ into $[0,1]$, so it is a positive contraction independent of commutation and including the cases of a loop or a zero label. This is a fixed finite test alphabet for fixed input alphabet and k. Any common zero vector passes with energy exactly zero.

The complete averaging matrix already gives a polynomial list. For the linear list, take the degree-eight [Margulis–Gabber–Galil walk](https://devel.isa-afp.org/thys/Expander_Graphs/Expander_Graphs_MGG.html) on the square torus, with moves adding either $\pm 2y$ or $\pm(2y+1)$ to x, and the four coordinate-interchanged moves, with multiplicities. Use its lazy version raised to the 40th power. The standard second-eigenvalue bound $5\sqrt2/8$ gives $((1+5\sqrt2/8)/2)^{40}<1/8$, with nonnegative lazy spectrum. Enumerating all choices has a large but absolute constant cost per start. Incoming and outgoing incidences are bounded by the same constant by symmetry. Copying labels multiplies the original bounded incidence by a constant. Empty-support scalar labels do not require any sites. The output lives on the original n qubits. If a growing dimension is required one may tensor each site with spectator space and every test with its identity, which preserves the minimum and is unnecessary for the upper bound on dimension.

### Operator bound

For any unit vector v write $u_i=P_i v$ using the padded list and $\bar u=Kv$. The mixed product has real mean
$$
 \frac1M\sum_{ij}T_{ij}\langle u_i,u_j\rangle
 \le\|\bar u\|^2+\frac18(\langle v,Kv\rangle-\|\bar u\|^2).
$$
This follows by subtracting the mean and applying the scalar spectral bound in each coordinate. Projectivity gives the stated second moment. Consequently
$$
 H_{\rm out}\ \ge\ \tfrac89(\tfrac{15}8 K-\tfrac78 K^2).
$$
This is a quadratic form inequality for all states, with no requirement that the two sides commute. The right-hand scalar function increases throughout $[0,1]$. If the input minimum is at least $\epsilon\in[0,1]$, substituting $0.9\epsilon$ gives $1.5\epsilon-0.63\epsilon^2$. For $\epsilon\le1/5$ this exceeds or equals $5\epsilon/4$. Above that threshold monotonicity gives at least $1/4$. This proves the claimed literal variant. Its locality increases with iteration, so it supplies neither the polylogarithmic gain at constant locality nor a resolution for the particular two-site mapping.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
