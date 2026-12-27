# A polynomial sampler for lossless threshold GBS at full filling

## Theorem

For every fixed positive squeezing $r$ and $k=m$, the conjectured hardness in PC-9841 fails. For any fixed $\epsilon,\delta>0$ a randomized classical algorithm of polynomial cost in $m$ samples the **joint click law** to TV error $\epsilon$ for a Haar fraction at least $1-\delta$ of the interferometers. No physical loss is added. For $\sinh^2 r<1$ the conclusion also holds throughout an interval $1-\xi(r)<\alpha\le1$ with $\xi(r)>0$. See [the extension](filling.md). The proof is asymptotic, with the usual efficient specification of fixed physical parameters, e.g. take $\tanh^2 r=1/3$. I do not resolve every lower filling.

The algorithm is polynomial for **fixed** tolerances only. The exponent can be large. The essential distinction is between resolving a clicked mode's occupation and learning only that it was positive. At fixed total number the latter operation strongly contracts typical high angular degrees, even though it preserves some nonconstant functions exactly.

I use the harmonic viewpoint in [Angrisani and Mhiri, Appendices B and G](https://arxiv.org/pdf/2611.08444). Instead of their loss multiplier, I prove a trace estimate for threshold projection. I give the sector weights explicitly to avoid a size-dependent truncation. The [threshold and parity BosonSampling abstract](https://arxiv.org/abs/2608.24008) concerns probability estimation, a different accuracy question.

### 1. Conditioning and the harmonic identity

Write $(u)_j$ for rising factorials, $u^{\underline j}$ for falling factorials, $D_j(m)=\binom{m+j-1}{j}$, $D_{-1}=0$. Sample the total photon number $n=2s$ with probabilities
$$
 (1-z)^{k/2} (k/2)_s z^s/s!,\qquad z=\tanh^2r .
$$
This follows by multiplying the single-mode squeezed-vacuum generating functions. Conditional on $n$, the input is the normalized vector
$(\sum_{i\le k} a_i^{\dagger 2})^s|0\rangle$ in $\operatorname{Sym}^n\mathbb C^m$. Number coherence does not affect these measurements. By the generating function, $n/m$ has mean $(k/m)\sinh^2 r$ and variance $O(1/m)$. Keep $am\le n\le Bm$ for fixed $0<a<B$ bracketing the limiting mean strictly. Exceptional sectors can be replaced by any output at vanishing TV cost.

Use uniform probability $\nu$ on the $D_n$ weak compositions of $n$. Let $f_U$ be the number-resolved density relative to $\nu$ for the conditional experiment. Let $C$ denote conditional expectation in $L^2(\nu)$ given the support mask. Its image is identified with functions of clicks under the mask marginal of $\nu$. Thus the desired density is $Cf_U$.

Split the diagonal space into orthogonal polynomial degrees $H_j$, $0\le j\le n$, in the occupations on this simplex. Write $\Pi_j$ for the projector and $z_j=D_j-D_{j-1}$ for its rank. The angular identities proved just below give
$$
 \mathbb E_U\left\|C\left(f_U-\sum_{j\le L}\Pi_j f_U\right)\right\|_2^2
 =\sum_{j>L} W_j\,\frac{\operatorname{Tr}(\Pi_j C)}{z_j},
 \qquad
 W_j=\frac{\|g_j\|^2}{\lambda_{m,n,j}(D_j+D_{j-1})},
 \quad \lambda_{m,n,j}=\frac{n^{\underline j}}{(m+n)_j}. \tag{1}
$$
Here $g(v)=D_n\langle v^{\otimes n}|\rho|v^{\otimes n}\rangle$ on the complex unit sphere for the input $\rho$, with uniform probability norm and phase-invariant spherical degree $(j,j)$ component $g_j$.

**Derivation.** Identify operators with their symbols $\langle v^n|A|v^n\rangle$, using $v^n=v^{\otimes n}$. After homogenization this is a linear bijection to bidegree $(n,n)$ polynomials. The harmonic decomposition under $U(m)$ is multiplicity free. Indeed each traceless bidegree $(j,j)$ kernel of $\sum_i\partial_i\bar\partial_i$ has dimension $D_j^2-D_{j-1}^2$ by adjointness to multiplication by $|v|^2$ in the factorial norm. It contains the highest weight vector $v_1^j\bar v_m^j$ whose Weyl dimension for weight $(j,0,\ldots,0,-j)$ is that same difference. Multiplying by $|v|^{2(n-j)}$ puts these spaces at common degree. The zero-weight part corresponds to number-diagonal operators, with dimension difference $z_j$. Symbols of $\prod_i\binom{x_i}{\beta_i}$ are $n^{\underline{|\beta|}}\prod_i |v_i|^{2\beta_i}/\beta_i!$ by multinomial moments (the denominator is the product of the factorials). Thus the zero-weight pieces are exactly $H_j$.

The symbol map with operator norm from normalized Hilbert–Schmidt inner product has squared singular value $\lambda_{m,n,j}$. Indeed its product with its adjoint on the sphere is the kernel $D_n|\langle v,w\rangle|^{2n}$. Apply it to $w_1^j\bar w_m^j$. The complex sphere moment pairs the $n+j$ factors with their conjugates with denominator $(m)_{n+j}$. Each distinguished factor must pair with a kernel factor because indices $1,m$ differ, giving $(n^{\underline j})^2(n-j)!$ pairings. Multiplication by $D_n$ gives the stated eigenvalue. Finally Haar conjugation isotropizes each irreducible component of $D_n\rho$, with vanishing cross moments between inequivalent components. Its mean squared diagonal norm at $j$ is $(\|g_j\|^2/\lambda_{m,n,j})z_j/(D_j^2-D_{j-1}^2)$. This proves (1), including cross terms after applying $C$.

### 2. Uniform degree weights at full filling

For $k=m$, $g$ is proportional to $t^s$ with $t=|\sum_i v_i^2|^2$. Here $t$ has law $\operatorname{Beta}(1,b)$ with $b=(m-1)/2$. For instance, for iid standard complex normal $w_i$,
$\mathbb E|\sum_i w_i^2|^{2l}=4^l l!(m/2)_l$ by multinomial expansion and $\sum_{h\ge0}\binom{2h}h x^h=(1-4x)^{-1/2}$. Divide by $(m)_{2l}$ to get the beta moments. Rotation-invariant balanced polynomials restrict to polynomials in $t$ of degree at most $\lfloor j/2\rfloor$ at bidegree $(j,j)$, by contracting real orthogonal indices in pairs (equivalently, use the Gram invariants of the real and imaginary parts and phase invariance).

Only $j=2l$ occurs. The orthogonal polynomial is $P_l^{(b-1,0)}(2t-1)$, with squared norm $b/(b+2l)$ and value $(b)_l/l!$ at one. Integration by parts in the shifted Jacobi Rodrigues formula gives, against $t^s$ divided by its mean,
$$
 A_l=\frac{(b)_l}{l!}\frac{s^{\underline l}}{(s+b+1)_l}.
$$
Thus $\|g_{2l}\|^2=(1+2l/b)A_l^2$. By duplication,
$$
 \frac{[s^{\underline l}/(s+b+1)_l]^2}{\lambda_{m,2s,2l}}=
 \frac{s^{\underline l}}{(s-1/2)^{\underline l}}
 \frac{(s+m/2)_l}{(s+(m+1)/2)_l}\le 2l+1 .
$$
The first ratio is largest at $s=l$, where it is $4^l/\binom{2l}l\le2l+1$. Also
$$
 \frac{[(b)_l/l!]^2}{D_{2l}(m)}
 =\frac{\binom{2l}l}{4^l}\frac{(b)_l^2}{(m/2)_l((m+1)/2)_l}\le 1.
$$
In particular $W_j\le (1+2j)(1+j)$ for $m\ge2$, uniformly in $n$. These are sector weights before thresholding.

### 3. Contraction by an ideal click measurement

I prove that for fixed $a,B$ and all large $m$ in the retained sectors, some $K,c>0$ independent of $m,n$ give
$$
 \operatorname{Tr}(\Pi_j C)/z_j\le K e^{-cj} \qquad(1\le j\le n). \tag{2}
$$
This is a trace bound. An operator-norm contraction would not follow from the proof.

Take $0<\gamma<\min(a/2,1/256)$. For $j\ge\gamma m$, conditional on a given mask, a factorial monomial of degree $j$ has mean zero unless its support is included, and otherwise a function only of mask size for that monomial. Consequently the rank of the projected degree space is at most $(m+1)\sum_{i\le\min(j,m)}\binom mi$. Here $z_j/D_j=(m-1)/(m+j-1)$ stays bounded below. Set $h=\min(j,\lfloor m/2\rfloor)$. Dividing by $D_j\ge D_h$, the trace fraction is bounded by a polynomial times
$$
 \binom mh/D_h=\prod_{i<h}\frac{m-i}{m+i}\le e^{-h(h-1)/m}.
$$
Since $j\le Bm$, this proves the large-degree part.

For $1\le j<\gamma m$, introduce independent geometric counts with mass $(1-q)q^x$, where
$$
 q=(n-j)/(m+n+j),\qquad u=q/(1-q).
$$
Their conditional law at total $n$ is $\nu$. Here $q$ is bounded away from zero and one. Use univariate polynomials $P_e(x)$ generated by
$$
 \sum_e P_e(x)t^e=(1+(1+u)t)^x/(1+ut)^{x+1}.
$$
Multiplying two generating functions and averaging gives $1/(1-u(1+u)tt')$. Thus the normalized product polynomials $e_\beta=\prod_i P_{\beta_i}/[u(1+u)]^{j/2}$ (a single denominator for the product), $|\beta|=j$, are orthonormal for the independent law.

For coefficients $b_\beta$ obeying $\sum_i(\eta_i+1)b_{\eta+e_i^{\rm unit}}=0$ for every $|\eta|=j-1$, the polynomial
$$
 h_b(x)=\sum_{|\beta|=j}b_\beta\prod_i\binom{x_i}{\beta_i}
       =\sum_\beta b_\beta\prod_i P_{\beta_i}(x_i)
$$
is independent of $u$. Indeed the coefficient expansion of $P_e$ uses $\binom e l(-u)^{e-l}\binom xl$, and the constraints say the homogeneous generating polynomial of $b$ is invariant under common translation. These constraints have kernel dimension $z_j$ by eliminating a translation coordinate. Orthogonality to every lower polynomial holds under every geometric product law, so also at each fixed total by extracting coefficients. Likewise
$$
 \sum_{|x|=n}|h_b(x)|^2
 =\|b\|^2 [y^n]\,y^j(1-y)^{-m-2j}
 =\|b\|^2 D_{n-j}(m+2j).
$$
This establishes a tight restriction to $H_j$.

Write $R_n$ for restriction to total $n$. The preceding identities give
$$
 \operatorname{Tr}(\Pi_j C)
 \le \frac{1}{p_*}\sum_{|\beta|=j}
 \mathbb E_q[{\bf1}_{\{\sum X_i=n\}} |C R_n e_\beta(X)|^2],
\quad p_*=(1-q)^{m+2j}q^{n-j} D_{n-j}(m+2j).
$$
Indeed first sum over an orthonormal basis of the translation kernel in coefficient space, then extend that basis to all coefficients and use invariance of the squared Hilbert–Schmidt norm. The restricted kernel vectors have squared norm $p_*$ under the subprobability in this display. Here $p_*$ is the probability of the mean of a sum of $m+2j$ geometrics and is at least $c_0/\sqrt m$ by Stirling uniformly in the retained range.

Fix $\beta$ with $t$ singleton entries, meaning $\beta_i=1$. Pair each singleton with a distinct zero-degree site. In addition to the mask reveal the unordered pair of counts in each such pair and the exact counts of all unpaired sites. This is more information and includes the total, so projecting onto it only **increases** the displayed squared norm. The projection replaces the normalized linear factor $(X-u)/\sqrt{u(1+u)}$ by the average of the two linear factors if both entries are positive. Otherwise the mask and unordered pair give the exact assignment. The mean squared norm of this factor becomes
$$
 1-\mathbb E[{\bf1}_{X,Y>0}(X-Y)^2]/[4u(1+u)]=1-q^2/2
$$
by memorylessness. Conditional on the revealed data all unresolved swaps are independent. The other positive-degree factors remain unchanged. There are at least $m-2j$ unused independent geometric sites contributing no polynomial. Even after fixing the other sites, the chance of hitting the required total is at most $C_0/\sqrt m$ by the maximum point mass of their negative binomial law (also by Stirling, at its mode). This cancels the restriction cost $1/p_*$. Each summand after division is therefore at most a constant times $(1-q^2/2)^t$.

Finally a uniform weak composition $\beta$ of $j$ may be generated by a Pólya urn with one ball of each color initially, adding a copy after each draw. Each ordered sequence with counts $\beta$ has probability $\prod \beta_i!/(m)_j$. At each step the chance of repeating an occupied color is at most $2j/m$. If $t<j/2$ there were more than $j/4$ repeats, since a repeat reduces the singleton count by at most two compared with all distinct choices. This has probability at most $2^j(2\gamma)^{j/4}$ by a union bound. Also $D_j/z_j$ stays bounded. Together these estimates prove (2).

### 4. Consequence

Equations (1) and (2) give a uniformly vanishing squared tail as $L\to\infty$, bounded by $\sum_{j>L}K(1+2j)(1+j)e^{-cj}$. Section [Algorithm](algorithm.md) constructs the sampler and handles precision. In particular $L$ is independent of $m$ for the question's fixed tolerances. The method does not assert hardness or simulability of the corresponding lossless number-resolving experiment.
