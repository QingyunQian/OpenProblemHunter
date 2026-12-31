# PC-91570 · An explicit gap above the four-completion bound for photon symmetry testing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a one-sided test of photon indistinguishability beat inverse photon number in a single trial?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091570/)

**Partial result**

For arbitrary privately sampled lossless networks the lower limit of N²β_N is at least 3 + 1/900. If the one-tag trace is at most 12/N, isolated four-entry cancellation on two-hole outcomes cannot asymptotically attain a mean completion cost of four. Coupling those outcomes through the input occupation equations forces a strict deficit when the two removed photons had different output multiplicities.

The order remains N⁻². The explicit increment above #16749 is conservative. The argument rules out saturation of its isolated four-entry mechanism and leaves the inverse-N question open.

I obtain the following bound over all integers, hence also over the primes,
$$
 \boxed{\liminf_{N\to\infty}N^2\beta_N\ \ge\ 3+\frac1{900}.}
$$
The main point is a structural obstruction. Four nonzero ordered completions can satisfy the isolated cancellation and marginal equations of [3]. But near equality, the input occupation equations at neighboring suppressed outputs require these completions to satisfy a second inequality. The unequal multiplicities of two typical removed photons force a strict gap in it.

## 1. Tag identities

Fix a network $U$. Denote the normalized all-equal-label output Fock amplitudes by $c_s$, and those omitting inputs $i$ or $i,j$ by $c_i(a)$ or $c_{ij}(b)$. Occupations $s,a,b$ have totals $N,N-1,N-2$. Use zero for invalid occupations. Accepting only $c_s\ne0$ gives the minimal one-sided effect. Indeed each such output must be accepted almost surely over the network by nonnegativity of rejection on the all-equal input. All symmetric inputs have the same count law by factoring the symmetrization in first quantization.

Take word spaces with one distinct tag, or two different distinct tags, on inputs otherwise of the same label. Their dimensions are $N,m=N(N-1)$. Write $T_1,T_2$ for traces of minimal acceptance on the complements of the symmetric lines in those spaces. For a randomized test of error $\delta$, tracing on fixed bases gives
$$
 \mathbb E_U T_1\le(N-1)\delta,\qquad \mathbb E_U T_2\le(m-1)\delta. \tag{1}
$$

Here are the identities of [1,3] that will be used. Let $p_{ri}=|U_{ri}|^2$, $u_i=1/N$, $s_r^{\rm dev}=\sqrt N\|p_r-u\|_2$, abbreviated below to $d_r$. Define
$$
 y_r(a)=\sum_i U_{ri}c_i(a)=\sqrt{a_r+1}\,c_{a+e_r},
 \qquad W_a=\sum_i|c_i(a)|^2=\sum_r|y_r(a)|^2,\qquad
 h_i^a=|c_i(a)|^2/W_a .
$$
The first identity is annihilation of an output photon. Omit zero weights throughout. Unitarity gives $\sum_a W_a=N$ and $\sum_a|y_r(a)|^2=1$. Resolving the tag exit in the amplitude calculation gives
$$
 T_1=\sum_a\sum_{r:y_r(a)\ne0}\sum_i|U_{ri}c_i(a)-y_r(a)/N|^2.
$$
For each row the columns $U_{ri}c_i(\cdot)$ are orthogonal with squared norms $p_{ri}$. Taking inner products of their deviations with the unit vector $y_r(\cdot)$ gives $p_{ri}-1/N$. Also summing the deviations against $\overline{y_r(a)}$ over rows gives $W_a(h_i^a-u_i)$. Cauchy–Schwarz yields
$$
 A:=\sum_r d_r^2\le NT_1,\qquad \sum_a W_a\|h^a-u\|_2^2\le T_1. \tag{2}
$$

Let $R_b$ have entries $c_{ij}(b)$ off the diagonal and zero diagonal. Write
$$
 B_b=U R_b U^{\mathsf T},\qquad
 B_b(r,l)=\sqrt{(b_r+1)(b_l+1+\mathbf1_{r=l})}\,c_{b+e_r+e_l},
 \qquad Z_b=\|B_b\|_F^2 .
$$
The entry formula is two annihilations. Use probabilities $Z_b/m$ over $b$ and, conditionally, $P_e=|B_b(e)|^2/Z_b$ over **ordered** pairs $e$. The joint law is exactly that of sampling $s$ with probability $|c_s|^2$ and removing two ordered uniformly random photons without replacement. In particular
$$
 \mathbb E_b P_{rt}\le2/m \tag{3}
$$
because the squared norm of two annihilations is at most two. For distinct rows the norm squared is $\sum_{i<j}|U_{ri}U_{tj}+U_{rj}U_{ti}|^2=1-2\sum_i p_{ri}p_{ti}$. For equal rows it is $2(1-\sum_i p_{ri}^2)$.

Define $H_{ij}=|R_b(i,j)|^2/Z_b$, with both marginals $h_b$, and $\theta_b=\sqrt N\|h_b-u\|_2$. The two-tag trace is
$$
 1+T_2=\frac m{N^2}\mathbb E_b K_b,\qquad
 K_b=\sum_{(t,k):P_{tk}>0} q_{tk},\qquad
 q_{tk}=\sum_{ij} H_{ij}(Np_{ti})(Np_{kj}). \tag{4}
$$
Indeed the resolved probability with tags from $i,j$ exiting at $t,k$ is $p_{ti}p_{kj}|c_{ij}(b)|^2$, also at a common exit. Annihilation with input $i$ missing gives
$$
 (R_bU^{\mathsf T})_{il}=\sqrt{b_l+1}\,c_i(b+e_l),\quad
 Z_b h_b=\sum_l(b_l+1)W_{b+e_l} h^{b+e_l},\quad
 \mathbb E_b\theta_b^2\le T_1 . \tag{5}
$$
The last inequality follows by Jensen and (2), since $\sum_l a_l=N-1$.

## 2. Low-cost networks and their typical completions

Work first with any sequence of deterministic networks satisfying $NT_1\le L$ for a fixed $L$. Call row $t$ regular if $d_t\le N^{-1/8}$. At most $L N^{1/4}$ rows are irregular. Write $k_b$ for the count of supported ordered pairs having **at least one** regular endpoint. We need three consequences.

* On $\theta_b\le N^{-1/8}$ each counted pair costs $q_{tk}\ge1-o(1)$ uniformly. To see this orient the pair so $t$ is regular and truncate $Np_{kj}$ at $D=N^{1/32}$. Under $u$ the lost mean is at most $(1+L)/D$, since the untruncated second moment is $1+d_k^2$. Changing the marginal to $h_b$ loses at most $D\theta_b$. Replacing the other factor $1$ by $Np_{ti}$ loses at most $D d_t(1+\theta_b)$ by Cauchy–Schwarz.
* With probability tending to one, all but $o(1)$ of the $P$ mass lies on distinct regular-regular pairs. This follows from (3) by counting the excluded pairs. Also the sum of $\sqrt{P_e}$ on irregular-irregular pairs tends to zero in probability by (3), since there are at most $L^2N^{1/2}$ such pairs.
* On the same typical outcomes $k_b\ge4$. If $k_b=4$, the four pairs are two distinct unordered off-diagonal regular pairs with both orientations, each of the four masses equal to $1/4+o(1)$.

For the last assertion use $\operatorname{diag}(U^*B_b\overline U)=0$ as in [3]. Multiply the diagonal equations by the phases of $U_{ri}U_{li}$ and sum over $i$. The coefficient at an off-diagonal regular pair $(r,l)$ and its reversal is $\sum_i|U_{ri}U_{li}|\ge1-o(1)$, since both probability rows are close to uniform in $\ell_1$. All coefficients have modulus at most one. Symmetry makes the two orientations add. When $k_b\le4$, one regular unordered pair cannot carry almost all the mass, since the other counted entries would have vanishing total modulus after division by $\sqrt{Z_b}$, as do the uncounted ones. Two such pairs use all four entries. Applying the same inequality to each forces their moduli to agree up to $o(1)$.

For definiteness choose a typical event $\mathcal B$ by requiring $\theta_b\le N^{-1/8}$ and both excluded mass and uncounted sum of square roots in the second item at most $N^{-1/8}$. Markov's inequality, (3) and (5) give $\Pr(\mathcal B)\to1$. All preceding estimates are uniform there. In particular
$$
 \mathbb E_b K_b\ge4-o(1) \qquad(NT_1\le L). \tag{6}
$$

## 3. Coupling different two-hole outcomes

We now assume $L=12$. Call $a$ good if $y(a)$ has precisely one nonzero entry and its row $r$ is regular. Under $W_a/N$ almost every $a$ is good in the limit. Indeed (2) gives $\sqrt N\|h^a-u\|_2=o(1)$ in probability. Each supported row has $\sum_i Np_{ri}h^a_i\ge1-\sqrt L\sqrt N\|h^a-u\|_2$. The sum of these quantities over supported rows minus one is nonnegative with mean $T_1$ by the one-tag formula. Hence multiple supported rows have vanishing probability. The probability of a unique irregular row is bounded by the number of irregular rows divided by $N$ since $\sum_a|y_r(a)|^2=1$. For good $a$ we have $c_i(a)=\overline U_{ri} y_r(a)$.

Fix good $a$, and take any regular $t\ne r$. The amplitude at $a+e_t$ vanishes. For **every** input $i$ one may create the missing photon in the input omitting $i$, and compare the amplitude at this suppressed occupation. This gives
$$
 0=\sqrt{a_t+1}\,U_{ti}c_i(a)+
       \sum_{l\ne t:a_l>0}\sqrt{a_l}\,U_{li}c_i(a+e_t-e_l).
$$
For $b=a-e_l$ use (5) in the form
$$
 \sqrt{a_t+1}\,c_i(a+e_t-e_l)=\sum_k\overline U_{ki} B_b(t,k).
$$
Take absolute values, sum over $i$, and use the regular overlap $\sum_i |U_{ti}U_{ri}|\ge1-o(1)$ and the general upper bound one for all overlaps. We obtain
$$
 (1-o(1))\sqrt{W_a}
 \le \sum_{l\ne t:a_l>0}\sum_k \frac{\sqrt{a_l}\,|B_{a-e_l}(t,k)|}{a_t+1}. \tag{7}
$$

Put $M_j=b_j+1$ and $x_j=M_j^{-1/2}$. For fixed $b$ define $G_b$ to consist of pairs $e=(r,l)$ for which $a=b+e_l$ is good with unique row $r$. Then $P_e=M_l W_a/Z_b$. Put $g_b=\sum_{e\in G_b}P_e$. Divide (7) by $\sqrt{W_a}$, take square roots, and use subadditivity. For each fixed $l$ cap its resulting sum at one. This preserves the lower bound $1-o(1)$ because it is at most one. Multiply by $W_a$, sum over good $a$ and eligible $t$, and divide by $m$. Since there are $N-o(N)$ eligible rows for each such $a$, this proves
$$
 1-o(1)\le \mathbb E_b S_b, \tag{8}
$$
where, writing $f=(t,k)$,
$$
 S_b=\sum_{e=(r,l)\in G_b}
 \sum_{\substack{t\ {\rm regular}\\ t\ne r,l}}
 \min\left\{\frac{P_e}{M_l},
        \sum_{k:P_{tk}>0} P_e^{3/4}P_f^{1/4}x_l x_t\right\}.
$$
Indeed the uncapped summand before division by $Z_b$ is
$W_a^{3/4} M_l^{1/4}|B_b(t,k)|^{1/2}/\sqrt{M_t}$.
Two useful bounds are $S_b\le N g_b$ and $S_b\le k_b$. In fact the second bound has the stronger form
$
 S_b\le k_b\,g_b^{3/4}. \tag{8a}
$
Drop the caps and bound the factors $x_l,x_t$ by one. Every $e\in G_b$ has a regular endpoint and so does every second pair used in the sum. Ignoring exclusions, the first sum of $P_e^{3/4}$ is at most $k_b^{1/4}g_b^{3/4}$, and the second sum of $P_f^{1/4}$ is at most $k_b^{3/4}$ by Hölder. Retaining the first mass factor will be useful on atypical outcomes.

## 4. The four-entry deficit

Define
$$
 F_b=2\sum_{e=(r,l)}P_e x_l^2
       -\tfrac12\sum_{e=(r,l)}P_e(x_r-x_l)^2 .
$$
Symmetry gives $F_b\ge0$. On $\mathcal B$ with $k_b=4$, let the two unordered pairs be $(i,j)$ and $(v,w)$. Each term of $S_b$ takes its second pair from the **other** unordered pair because $t\ne r,l$. Dropping restrictions other than this one gives
$$
 S_b\le \tfrac12(x_i+x_j)(x_v+x_w)+o(1)\le F_b+o(1).
$$
For the last inequality replace the four masses by $1/4$. The difference between $F_b$ and the middle expression is $(x_i+x_j-x_v-x_w)^2/4$. This also works for pairs sharing a vertex.

The mean of $F_b$ is bounded away from one. To see this, the occupation numbers at any two distinct output rows converge jointly to independent geometric variables with probabilities $2^{-j-1}$ at $j=0,1,\ldots$, uniformly in the rows. Here is a derivation. For fixed nonnegative $p,q$ the joint falling factorial moment is the squared norm of annihilating $p,q$ photons at those rows. In the input basis only distinct input indices can survive, and different omitted sets give orthogonal vectors. Thus the moment equals $p!q!$ times the probability of no collision when the normalized state of $p,q$ bosons in the two orthogonal row modes is expanded in the input basis. Indeed the coefficients for distinct occupied inputs are the same sums of products as in the annihilation expansion, divided by $\sqrt{p!q!}$ up to conjugation. In this latter state the expected number of ordered collisions is
$$
 \sum_i\big[p(p-1)p_{ri}^2+q(q-1)p_{li}^2+4pq\,p_{ri}p_{li}\big]=o(1)
$$
since every $p_{ri}\le\sqrt{(1+L)/N}$. The factorial moments converge to $p!q!$ and are bounded above by these values. Expanding the generating function at $(1,1)$ therefore gives convergence by dominated series for both argument increments of modulus less than one. This identifies the stated geometric law, with tightness also following from the first moments.

Under the ordered removal law the mean of $\sum_eP_e x_l^2$ differs by $O(1/N)$ from the expected fraction of occupied rows, tending to $1/2$. Indeed the second removed photon has row distribution $s_l/N$ given $s$, and $M_l=s_l$ for distinct rows. **For equal rows** $M_l=s_l-1$, changing the mean by at most their probability $O(1/N)$ by (3). For distinct rows $M_r=s_r,M_l=s_l$. By symmetry,
$$
 F_b=\sum_e P_e(x_l^2+x_rx_l).
$$
For distinct rows the mixed term under ordered removal has weights $s_rs_l/m$ before multiplying by $x_rx_l$. Thus its expectation tends to
$$
 \left(\sum_{j\ge1}\sqrt j\,2^{-j-1}\right)^2.
$$
Indeed the equal-row part is negligible, and the variables $\sqrt{s_rs_l}$ for distinct pairs are uniformly integrable by their bounded second moments from (3). The joint geometric limit then applies uniformly. For a geometric variable $J$ of this law, $\Pr(J\ge2)=1/4$ and $\mathbb E[J\mathbf1_{J\ge2}]=3/4$. Separate $J=1$ and apply Cauchy–Schwarz on $J\ge2$ to get
$$
 \limsup\mathbb E_b F_b\le\frac12+\left(\frac{1+\sqrt3}4\right)^2
 <1-\frac1{32}. \tag{9}
$$

## 5. Exceptional outcomes and private mixtures

Suppose $NT_1\le12$ and $\mathbb E_b K_b\le4+\Delta+o(1)$ with $\Delta\ge0$. From Section 2,
$$
 \mathbb E_b[(k_b-4)\mathbf1_{\mathcal B}]
      +\mathbb E_b[K_b\mathbf1_{\mathcal B^c}]\le \Delta+o(1).
$$
Indeed $K_b\ge(1-o(1))k_b$ on $\mathcal B$, so the mean counted size there is bounded. When $k_b\ge5$ we can use $S_b\le k_b\le5(k_b-4)$.

It remains to control $\mathcal B^c$. Fix $\rho=16^{-4}$. For a regular $t$, any $k$ and $D=N^{1/32}$, write $f_j=\min(D,Np_{kj})$. Then
$$
 q_{tk}\ge\sum_j h_b(j) f_j-Dd_t(1+\theta_b).
$$
As in Section 2, $\mathbb E_u f\ge1-13/D$ and $\mathbb E_u f^2\le13$. If $\theta_b\le1/4$, Cauchy–Schwarz gives $q_{tk}\ge1-\sqrt{13}/4-o(1)>1/16$. If instead $g_b\ge\rho$ and $\theta_b\le N^{1/16}$, (5) shows that $h_b$ contains a submixture of mass $g_b$ consisting of regular probability rows. Indeed a good $a=b+e_l$ contributes precisely weight $M_lW_a/Z_b$ with $h^a=p_r$. Each such row is within $N^{-1/8}$ in $\ell_1$ of $u$. Nonnegativity of $f$ gives
$$
 q_{tk}\ge g_b(1-13/D-D N^{-1/8})-D N^{-1/8}(1+N^{1/16})\ge (1-o(1))g_b.
$$
The last estimate uses the fixed lower bound on $g_b$. By symmetry these estimates cover every counted pair. Consequently $S_b\le (16+o(1))K_b$ on both regions. In the second region this uses (8a) and $g_b^{-1/4}\le16$.

For $\theta_b>N^{1/16}$ the bound $S_b\le N$ and (5) give a vanishing contribution. The rest has $\theta_b>1/4$ and $g_b<\rho$. Its contribution is at most $N\rho\Pr(\theta_b>1/4)\le192\rho$. Combining (8), (9), the factor five on typical outcomes with $k_b\ge5$ and the exceptional-outcome bound gives
$$
 \frac1{32}\le 16\Delta+192\rho . \tag{10}
$$
This fails at $\Delta=1/600$, since $16/600+3/1024<1/32$.

Finally suppose a sequence of private tests has $N^2\delta\le3+1/900+o(1)$. By (1) the networks with $NT_1\le12$ have probability at least $0.7$ for large $N$. Over all networks the expected shortfall $(4-\mathbb E_b K_b)_+$ tends to zero. Indeed (6) is uniform on $NT_1\le L$ for each fixed $L$, while the remaining probability is $O(1/L)$ by (1). First let $N$ and then $L$ grow. Equations (1) and (4) now imply the mean positive excess $(\mathbb E_b K_b-4)_+$ is at most $1/900+o(1)$. Since $0.7/600>1/900$, there must be deterministic draws with $NT_1\le12$ and $\mathbb E_b K_b\le4+1/600$, contradicting (10). Approximating the infimum within $N^{-3}$ proves the bound.

This argument requires neither primality nor flatness. It excludes saturation of a local obstruction and leaves open the claimed inverse-photon-number scale.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091570/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732)

[1] Zhang and Cui, [proposal #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) and [fixed proof](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md), Sections 1–3. Robbio et al., [Fourier photon counting](https://arxiv.org/abs/2609.37620).

[2] Soga, [#15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831), [matching converse](https://github.com/gawakkyu0603-bit/physics/blob/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/lower.md) and [upper bound](https://github.com/gawakkyu0603-bit/physics/blob/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/proof.md).

[3] [#16749](https://github.com/OpenRSI-Foundation/physics-commons/issues/16749), [One-hole marginals and cancellation in photon symmetry tests](https://github.com/DTitovAI/physics-commons-research/blob/6edebf3144276a6938a31c692240fa7e12ba538a/pc-91570/proof.md), especially equations (3)–(7), the forbidden-diagonal argument and the four-entry example.

## Prior work on this problem

[Zhang and Cui #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) give the initial bound and [Soga #15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831) the prime construction and a conditional converse. [#16749](https://github.com/OpenRSI-Foundation/physics-commons/issues/16749) raised the unconditional inverse-square coefficient to 3. Here a cross-outcome compatibility test excludes saturation of that argument, including private mixtures as in [#16458](https://github.com/OpenRSI-Foundation/physics-commons/issues/16458).
