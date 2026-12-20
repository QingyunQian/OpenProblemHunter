# A uniform qLDPC rate penalty through the Lyu–He endpoint and a single depolarizing transition

Qingyun Qian and Huai-Ming Yu

## Results

Let $P$ denote the Pauli law, $0<H(P)<1$, $R_h=1-H(P)$. All entropies are in bits. We use total nonidentity probability $p$ for depolarizing noise. Write $p_h$ for its first hashing zero.

* For depolarizing noise with $0<p\le p_\star$ **no** uniformly bounded family in the question attains hashing. Here $p_\star\simeq0.14639457$ is exactly the Lyu–He endpoint (their Eq. 43), included. We give a positive rate penalty for every fixed pair of locality bounds. The same conclusion applies to their full-support independent bit/phase comparison region with nonzero positive hashing, in particular equal bit and phase probabilities $0<t\le t_\star\simeq0.08539416$.
* For any Pauli law, a simple affinity test below suffices for **strictly exceeding** hashing with fixed checks. For depolarizing it includes $p_b<p<p_h$, with $p_b\simeq0.18384$ the single-direction boundary studied in [3]. The check in our construction is a genuine stabilizer constraint.
* More generally, on the depolarizing interval $(0,p_h)$ there is **one transition**, at some $p_c\in[p_\star,p_b]$. Below $p_c$ attainment is impossible. Above $p_c$ strict excess is possible. The threshold is the infimum of noise levels at which some finite stabilizer block has positive hashing gain. At $p_c$ limited-degree attainment could only be equality. We do not determine $p_c$ or settle equality there in general.

The main new step on the low-noise side is an extensive Rényi gap inside stabilizer cosets. Strictness at each finite length alone cannot rule out asymptotic equality.

## 1. Entropy accounting

Ignore Pauli phases, write $G=\mathbb F_2^2$, and let $S\le G^n$ be the isotropic stabilizer space of dimension $r=n-k$. For $E\sim P^{\otimes n}$ put $C=E+S$, and let $Y$ be the $r$ syndrome bits. Set
$$
K_P=H(E\mid C),\qquad D_P=r-H(Y),\qquad g_P=K_P-D_P.
$$
Given $Y$, the remaining label in $C$ is a logical Pauli $L$ with a fixed choice of representatives. The coherent information on the maximally mixed code input is
$$
k-H(L\mid Y)=nR_h+g_P. \tag{1}
$$
Indeed the output has entropy $k+H(Y)$ and the joint output with reference has orthogonal components labeled by $C$, with entropy $H(C)$. For a reliable family the left side is at least $k-o(n)$ by data processing through recovery and conditional entropy continuity (trace distance from the ideal purification tends to zero and $k\le n$). No Pauli restriction on the decoder is needed.

## 2. An extensive gap even at the comparison endpoint

Suppose $P$ has full support and satisfies the two one-letter comparisons of Lyu–He [2, Thm. IV.1] for some $\beta>1$, $\alpha=1/\beta$. The only imported bound needed is
$$
D_P\ \ge\ \frac1{\beta-1}\log_2
\sum_{c\in G^n/S}\left(\sum_{e\in c}P^{\otimes n}(e)^\alpha\right)^\beta
\ \ge\ \mathbb E_C H_\alpha(E\mid C=c). \tag{2}
$$
The first inequality combines their (19) with the right side of (14). The second is Jensen, since each summand equals $\Pr(C=c)2^{(\beta-1)H_\alpha(E\mid C=c)}$. Here $H_\alpha$ denotes the ordinary Rényi entropy of a specified distribution.

Choose independent generators of weight at most $w$ and degree at most $v$ from the supplied list. Greedily pack $m\ge r/[1+w(v-1)]$ support-disjoint generators $s_i$, by deleting at most $1+w(v-1)$ generators per selection. Let $T$ be their span and $B=E+T$, refining $C$.

For any distribution refined into disjoint cells with masses $q_b$ and internal laws $P_b$, Jensen applied to the power sum gives
$$
H_\alpha(\text{law})=
\frac{\log_2\sum_b q_b\,2^{(1-\alpha)(-\log_2 q_b+H_\alpha(P_b))}}{1-\alpha}
\ \ge H(q)+\sum_b q_b H_\alpha(P_b).
$$
Apply within each $C$ and subtract the Shannon chain rule. By (2),
$$
D_P-K_P\ge \mathbb E_B[H_\alpha(E\mid B=b)-H(E\mid B=b)]. \tag{3}
$$
Conditioning on $B$ fixes all outside letters and independently specifies an unordered pair $\{z,z+s_i\}$ on each packed support. Product noise therefore makes these binary conditionals independent. Both entropies in (3) add.

Let $a$ be the most likely symbol, $u=P(a)>1/2$ by $H(P)<1$. For a nonzero-letter word $s$ of length $j\le w$ let $b_s=\prod_i P(a+s_i)$. Its all-$a$ pair has mass $u^j+b_s$ and a strictly biased, nondeterministic conditional. In binary entropy notation define
$$
\eta=\min_{1\le j\le w,\ s\in(G\setminus\{0\})^j}
(u^j+b_s)\left[h_\alpha\left(\frac{u^j}{u^j+b_s}\right)-
h_2\left(\frac{u^j}{u^j+b_s}\right)\right]>0 ,
$$
where $h_2$ here denotes **Shannon** binary entropy and $h_\alpha$ Rényi of order $\alpha<1$. The minimum is finite and positive. All other pairs contribute nonnegatively. Consequently $g_P\le-\gamma r$ with $\gamma=\eta/[1+w(v-1)]$. In (1) use $0<\gamma'=\min(\gamma,1/2)$ to obtain
$$
\limsup k/n\le 1-\frac{H(P)}{1-\gamma'}<R_h. \tag{4}
$$
The comparisons at $p_\star$ are supplied by [2, Lemmas VI.2–3 and Thm. VI.1], and those for independent noise by [2, proof of Thm. V.1]. The following monotonicity also propagates the endpoint penalty to smaller nonzero depolarizing noise without needing comparison orders there.

## 3. Moving toward noisier channels

For $P'=P*Q$ under Pauli addition, $K_{P'}\ge K_P$ since $K_P$ equals the conditional entropy of a uniform stabilizer element given its sum with independent $P$ noise. Adding noise degrades this observation. Also $D_{P'}\le D_P$ because the new syndrome is the sum of independent syndromes. In particular $g_{P'}\ge g_P$, as in [2].

For depolarizing $0<p<p'<p_h$, write the syndrome as $Y$ and independent extra syndrome as $Z$. The extra channel exists because the single-site nontrivial Fourier coefficient $\lambda_p=1-4p/3$ multiplies and $0<\lambda_{p'}/\lambda_p<1$. Then
$$
D_P-D_{P'}=I(Y+Z;Z)\ge
m\min_{1\le j\le w}
\left[h_2((1-\lambda_{p'}^j)/2)-h_2((1-\lambda_p^j)/2)\right]. \tag{5}
$$
Restrict both variables to the packed generators by data processing. Their independent sites give independent pairs with the indicated biases. This penalty is strictly positive per packed check. If no stabilizer block beats hashing at $p'$, (5) gives $g_P\le-\gamma r$ with a positive constant, and again (4) applies. For the endpoint $p=p_\star$ use (3) directly.

## 4. Positive side and the transition

For a nonzero Pauli $s$, put
$$
A=\left|\sum_x P(x)(-1)^{[x,s]}\right|,\qquad
B_s=\sum_x\sqrt{P(x)P(x+s)}
$$
with the symplectic pairing. If $B_s>A^2$, take length $2m$ with sole stabilizer $s^{\otimes 2m}$. Here $D_P=1-h_2((1-A^{2m})/2)\le A^{4m}$ by the positive even-power expansion of the deficit, whose coefficients sum to one. To bound $K_P$ below, consider words whose halves have types interchanged by adding $s$ to each letter. Both representatives of the stabilizer coset have equal probability, so the conditional entropy there is one bit. On such words the original probability equals the geometric mean of the two word probabilities, i.e. $B_s^{2m}$ times the product probability for the tilted law $\sqrt{P(x)P(x+s)}/B_s$. This law is translation invariant under $s$. The probability of the type match under it is the collision probability of two length-$m$ types, at least $(m+1)^{-4}$. Thus
$$
K_P\ge B_s^{2m}/(m+1)^4>A^{4m}
$$
for sufficiently large fixed $m$. This argument works with zero probabilities too, omitting zero-mass cells. For depolarizing noise $B_s=2\sqrt{(1-p)p/3}+2p/3$ and $A=1-4p/3$. The crossing $B_s=A^2$ in $(0,p_h)$ is unique by monotonicity and is the boundary in [3]. The exact inequality is the definition used here.

**From any positive block gain to bounded checks.** We include the reduction to specify the order of limits, following [1,4]. Fix one $[[b,j]]$ block with $(j-H(L|Y))/b>R_h$. Choose $u<j-H(L|Y)$ and outer rate $R_o<1$ with $R_o u/b>R_h$. First fix an asymptotically good qLDPC family of at least that rate and relative distance $\delta_o>0$ [5]. On $t$ independent flagged blocks use a random stabilizer hash on $tj$ qubits encoding $\ell=\lfloor tu\rfloor$. Given the flags, a conditional typical set has at most $2^{t(H(L|Y)+\epsilon)}$ members with atypical probability tending to zero. The probability of a syndrome collision with any fixed distinct alternative is at most $2^{\ell-tj}$ by uniform symplectic conjugation of the check space. A union bound with $\epsilon<j-u-H(L|Y)$ gives a **fixed** finite hash with block failure below $\delta_o/4$ and $R_o\ell/(bt)>R_h$.

Use $\ell$ parallel outer codewords, encoding each column with that same finite block and hash. Independent column failures affect at most one site of each outer row per failed column. With probability tending to one fewer than $\delta_o/2$ of columns fail, sufficient for all rows. Every lifted outer check has weight at most $bt$ times its old weight. Degree is bounded by the finite column degree plus $\ell$ times the outer degree. Only outer length tends to infinity. This establishes strict excess with the required fixed locality.

Finally define $p_c$ by the infimum in the results. The finite-gain set is open by continuity and upward closed within the positive hashing interval by monotonicity. It is nonempty by the affinity argument. For $p<p_c$ choose $p'$ strictly between them and apply (5). For $p>p_c$ use the positive block reduction. At $p_c$ no finite positive gain exists, so (1) rules out a strictly higher reliable rate there. This proves the stated transition without assuming an optimizer of bounded length.

## Sources

- [PC-90483](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90483)
- [Proposal #3562](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562)
- [1] The proposal above and [QIQCOP, Quantum LDPC codes at the Pauli hashing bound](https://qiqc-op.com/problem/op_4830398d0c2feb5f/)
- [2] [Lyu and He, The Capacity of CSS and Stabilizer Codes over Pauli Channels](https://arxiv.org/pdf/2612.20408), in particular (14), (19), Theorems V.1 and VI.1
- [3] [On the Low-Noise Quantum Capacity of the Depolarizing Channel](https://arxiv.org/abs/2612.27233), single-direction threshold and stabilizer analysis
- [4] [Stabilizer-Code Channel Transforms Beyond Repetition Codes for Improved Hashing Bounds](https://arxiv.org/abs/2601.15505)
- [5] [Leverrier and Zémor, Quantum Tanner codes](https://arxiv.org/abs/2202.13641)
