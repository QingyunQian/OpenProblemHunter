# Exact photon-starved capacity coefficient of a bosonic loss-dephasing channel

[PC-90632](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90632)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For every fixed 0 < eta < 1 and gamma at least ln 9, the energy-constrained unassisted capacity equals [eta exp(-gamma) - (1-eta)]_+ E log2(1/E) + O(E) as E tends to zero. The upper bound allows arbitrary correlated inputs and unbounded occupation numbers. This gives the leading logarithmic coefficient, not the full finite-energy capacity. A vanishing coefficient by itself does not imply zero capacity.

## Argument

Write $q=e^{-\gamma}$, $a=\eta q$, $b=1-\eta$, $s=a+b$, and $u=a/s$. The lower-bound input is the ordinary vacuum and one-photon mixture used in loss-dephasing studies. Background includes [Leviant et al.](https://arxiv.org/abs/2205.00341) and [Mele et al.](https://arxiv.org/abs/2401.15634). The new step is a degradable extension in which every branch capable of a logarithmic contribution is a filtered pure-loss channel. We give the details because conditioning directly on a cutoff of the input would destroy coherences.

### 1. A positive kernel decomposition

Number-difference dephasing commutes with loss, since loss shifts both matrix indices by the same integer. Put it after loss. In that output basis write
$$G_{ij}=q^{(i-j)^2/2},\quad g_i=q^{i^2/2},\qquad
H=gg^*+\operatorname{diag}(q^i-q^{i^2})_{i\ge0}.$$
Then $0\le H\le G$ in the sense of all finite sections. The zeroth row and column of $G-H$ vanish. On indices $i\ge1$, the off-diagonal row sums of $G$ are at most $2\sqrt q/(1-q^{3/2})$ by successive square differences. Meanwhile the restriction of $H$ has norm at most $q/(1-q^3)+q^2$. At $q=1/9$ the sum of the two bounds is strictly below one, and both increase with $q$. This proves positivity. The proof works whenever these bounds sum to at most one.

A positive kernel of diagonal $v_i^2$ implements a number filter with amplitudes $v_i$ followed by a trace-preserving Schur channel. Indeed divide by $v_i v_j$ on the nonzero support, add independent unit vectors on zeros and realize the correlation matrix by attaching Gram vectors to the number basis and discarding them. This works on the full separable Fock space by isometry. Apply it to $H,G-H$ with respective amplitudes $q^{i/2},\sqrt{1-q^i}$.

### 2. Moving the filter through loss

For $F_x=x^{\hat n/2}$ one has the exact trace-decreasing identity
$$F_q\mathcal L_\eta(\rho)F_q=\mathcal L_u(F_s\rho F_s).$$
In the Kraus term losing $k$ photons from $n$ the amplitude on either side is $\binom nk^{1/2}a^{(n-k)/2}b^{k/2}$. Thus the two original branches have input effects $s^{\hat n}$ and $I-s^{\hat n}$. With $B=(I-s^{\hat n})^{1/2}$ the second branch factors through $B\rho B$: its Kraus operators kill the vacuum and $B^{-1}$ is bounded on the positive-number space. Right-multiply the Kraus operators by this restricted inverse and complete the channel arbitrarily on vacuum.

Give the receiver a binary flag. In the success branch send $\mathcal L_v(F_s\rho F_s)$ with $v=\max(1/2,u)$ and in the other send $B\rho B$ unchanged. The original channel is obtained by conditional postprocessing, using further attenuation $u/v$ and the normalized $H$ multiplier in success, and the channel just constructed in failure. This extension is degradable. Copy the classical branch flag into the environment in the isometry. The complement in success is loss of transmissivity $1-v$ up to phase, simulated by further attenuation $(1-v)/v$, and in failure is a constant state with the correct weight. Flags are orthogonal on both sides.

### 3. Uniform energy converse

Coherent information cannot increase under receiver postprocessing. For the extension it is subadditive across uses: subtracting the joint coherent information from the sum of the marginals gives output total correlation minus complementary total correlation, nonnegative by degradation and relative-entropy data processing. This proof requires no product input. All marginal entropies are finite by the energy constraint, the binary flag and the oscillator entropy bound.

For a normalized input of mean $x$ to $\mathcal L_v$, coherent information is at most
$$h(vx)-h((1-v)x),\qquad h(t)=(t+1)\log_2(t+1)-t\log_2 t.$$
Indeed compare the receiver output to the thermal state of mean $vx$ by relative entropy. Further attenuation maps the two states to the complementary output and the thermal state of mean $(1-v)x$. Each relative entropy is the thermal entropy minus the actual entropy at equal energy. This also proves the zero-energy case by continuity. The displayed difference is increasing and concave, by differentiation.

For $r$ inputs with total mean at most $rE$, branch Shannon entropies cancel in the coherent information. Total unnormalized success energy before attenuation is at most $srE$ since $ns^n\le sn$. Jensen, padding the success weights with zero-energy inputs to total weight $r$, bounds their contribution per use by $h(vsE)-h((1-v)sE)$. Failure has weight at most $(1-s)rE$ by $1-s^n\le n(1-s)$ and total energy at most $rE$. The perspective of $h$ is increasing in both arguments. Thus for all $E>0$
$$Q_E\le h(vsE)-h((1-v)sE)+(1-s)E\,h(1/(1-s)).$$
In particular the logarithmic coefficient is at most $(2v-1)s=(a-b)_+$.

### 4. Attainment to leading order

For $0<E<1$ input $(1-E)|0\rangle\langle0|+E|1\rangle\langle1|$. The receiver entropy is binary entropy at $\eta E$. Purify with a reference qubit. The joint reference-output state has one eigenvalue $bE$ and a two-by-two block of trace $1-bE$ and determinant $\eta(1-q)E(1-E)$, since its off-diagonal magnitude is $\sqrt{\eta q E(1-E)}$. Its smaller eigenvalue is $\eta(1-q)E+O(E^2)$. This joint entropy equals the environment entropy, giving coherent information $(a-b)E\log_2(1/E)+O(E)$. The vacuum gives zero. This matches the converse at logarithmic order, including the boundary $a=b$.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
