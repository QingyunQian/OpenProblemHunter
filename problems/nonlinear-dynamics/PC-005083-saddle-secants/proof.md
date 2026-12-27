# PC-5083 · Density for nonlinear two-expansion horseshoes with moving survival weights

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We prove the density conclusion at a family of maps with **nonlinear, fully coupled planar inverse branches** and a separated stable coordinate. Perturbations change the Gibbs weights, both expansion exponents and escape rate. We allow both off-diagonal derivatives and arbitrary entropy regimes. The neighborhood $U$ stays fixed throughout approximation.

## Statement and realization

Let $D=[0,1]^2$, and let $g_i:D\to\operatorname{int}D$, $1\le i\le N$, $N\ge2$, be $C^2$ embeddings on neighborhoods with pairwise disjoint images. For constants $0<b_i<a_i<1/2$ assume
$$
 \max_i\left(\|Dg_i-\operatorname{diag}(a_i,b_i)\|_\infty+
                       \|D^2g_i\|_\infty\right)<\eta
$$
for sufficiently small $\eta$ depending on the diagonal parts. These are open conditions on inverse branches. Put $g_{i,t}=g_i+t_i$ for small independent planar translations. Write $J_t=\bigcup g_{i,t}(D)$. On $J_t\times[0,1]$ take the diffeomorphism between neighborhoods given by
$$
 F_t(g_{i,t}(x),z)=(x,\ell_i(z)),
$$
where $\ell_i$ are increasing affine contractions with disjoint images strictly inside $(0,1)$. The maximal invariant set is the full two-sided shift, interior by the strict inclusions, since future symbols specify $x$ by inverse contraction and past symbols specify $z$. It is hyperbolic with two expanding directions and one contracting direction. The gap between branches and shrinking planar inverse cylinders make this a nonattracting saddle.

Fix $U=J_0\times[0,1]$. On disjoint neighborhoods of $g_i(D)$ translate by $t_i$ and leave $z$ unchanged, obtaining $B_t$ (smooth cutoffs extend these maps near the identity if needed). Use $\widetilde F_t=B_t^{-1}F_tB_t$ on a neighborhood of $U$, taking the extension of $B_t$ over the image as well. Then $\widetilde F_t\to F_0$ in $C^2$. Since $B_t$ translates each initial strip, it preserves its volume and the dimension of the initial survivor law. The midpoint exponents and escape rate are unchanged by the conjugacy. We prove the requested identity for almost every small $t$, hence density at $F_0$ in the required fixed-neighborhood sense.

## Survivor laws

Suppress $t$ temporarily. Write $g_w=g_{i_1}\circ\cdots\circ g_{i_n}$, $J_w(x)=|\det Dg_w(x)|$, and define
$\mathcal L f(x)=\sum_i J_i(x)f(g_i x)$ on $D$. All contractions have norm at most some $\rho<1/2$. The logarithms of $J_w$ have a common Lipschitz bound by summing a geometric series. We record the transfer argument to specify exactly which measure occurs.

There is a positive Lipschitz $h$, positive $\lambda$ and probability $m$ such that
$\mathcal L h=\lambda h$, $\mathcal L^*m=\lambda m$, $m(h)=1$, and
$\lambda^{-n}\mathcal L^n f\to h m(f)$ uniformly for every continuous $f$. Indeed normalize at a fixed point of $D$ and apply the Schauder fixed point theorem to the operator divided by its value there on the compact convex set of positive functions with log-Lipschitz constant at most $\max_i\operatorname{Lip}\log J_i/(1-\rho)$ and that normalization. Conjugating by $h$ gives a Markov operator $P f=\mathcal L(hf)/(\lambda h)$. Its iterates on a Lipschitz function are equicontinuous by the uniform log distortion of the word probabilities $J_w(x)h(g_w x)/(\lambda^n h(x))$. Their maxima decrease and minima increase. If the limiting oscillation were positive, choose a fixed length $k$ so that each $g_wD$ of that length has oscillation for all iterates below one quarter of the limiting oscillation. Two distributions of $k$-words from any two starts have uniformly positive common mass (finitely many continuous positive weights). Pairing that mass on identical words forces a strict reduction below the limiting oscillation for all sufficiently late iterates, impossible. This proves convergence to a constant for Lipschitz functions and then continuous ones by approximation. The constant functional is an invariant probability $\pi$ by positivity. Taking $m$ proportional to $\pi/h$ and renormalizing $h$ proves the assertion.

Surviving $n$ forward iterates gives planar starting sets $g_wD$ of length $n+1$. Thus the initial limiting measure is $m$ times uniform in $z$, by integrating $\mathcal L^{n+1}f$ over $D$ and normalizing. Escape is $\kappa=-\log\lambda>0$, since removing the first-level gap removes a uniform positive fraction of each cylinder by bounded distortion. The invariant planar law is $\pi=hm$ on the Cantor set. Indeed $m$ is supported there by the transfer identity, and deleting the first symbol preserves $\pi$ by the Markov normalization. This law is mixing since for continuous observables the correlation with a future observable reduces by duality to integrating the latter against $P^n$ of the first, which converges uniformly to its mean. The midpoint converges to its two-sided natural extension. For a finite symbol window starting after $k$ steps and leaving $l$ steps after that starting point, the planar test integral is the integral over $D$ of $\mathcal L^l(f\,\mathcal L^k1)$, where $f$ is a continuous function indicating that window on its disjoint closed cylinders. Divide by the total mass and take $k,l\to\infty$. The transfer limits give $\pi(f)$. Such windows determine the midpoint law by contraction of the two coding tails.

On symbolic cylinders $[w]$ we have
$$
 m([w])=\lambda^{-n}\int J_w\,dm\asymp \lambda^{-n} J_w(x)
 \quad(x\in D).                                                    \tag{1}
$$
Let $\lambda_1\le\lambda_2$ be the two positive expansion exponents. By the multiplicative ergodic theorem for the forward derivative on the invariant law, for almost every code (also for $m$, since $h$ is bounded above and below), the singular values of $Dg_w$ at the coded tail have logarithms $-n\lambda_j+o(n)$ in decreasing order. From (1) the negative log cylinder mass divided by $n$ tends to
$H=\lambda_1+\lambda_2-\kappa$. It is positive because each child of any cylinder has mass bounded below by a fixed fraction by (1) and bounded distortion. Define $L(q)=q\lambda_1$ for $0\le q\le1$ and $L(q)=\lambda_1+(q-1)\lambda_2$ for $1\le q\le2$. We will prove that the planar information dimension equals $L^{-1}(H)$ for almost every $t$. The stable interval contributes one by the product rule, yielding exactly the proposed dimension.

## Secants and distortion

Here and below comparisons are uniform on a sufficiently small closed parameter ball. For any two tail points $X,Y$ and common prefix $w$, their image difference is $M(X-Y)$, with $M$ the ordered product of the matrices $Dg_i$ averaged along the segments joining the two successive input points. This is the fundamental theorem of calculus at each step. It includes a derivative product for coinciding points.

For such products denote by $R_w$ the first entry of the first row, by $u_w$ the ratio of its second entry to its first, and by $S_w=\det M/R_w$. Then $\sigma_1(M)\asymp R_w$, $\sigma_2(M)\asymp S_w$, and $|u_w|=O(\eta)$. Here is the verification.

* Multiplication of the row $(1,u)$ by a matrix $A$ gives factor $A_{11}+uA_{21}$ and new slope $(A_{12}+uA_{22})/(A_{11}+uA_{21})$. On $|u|\le1$ the slope maps contract uniformly with constant $\theta<1$ and send zero to $O(\eta)$, by the strict diagonal gaps. The same holds for transposes. Thus the first column also has lower-to-upper ratio $O(\eta)$. The determinant divided by $R_w^2$ is at most $\theta^{|w|}$ by multiplying the slope derivatives. The remaining entry follows from the determinant, proving the comparisons.
* Different choices of tails or secants at fixed parameter give log $R_w$ and log $S_w$ differing by $O(1)$. Indeed the change of the $j$th matrix is $O(\rho^{n-j})$ by suffix contraction on $D$. Changes in slopes obey $|\Delta u_j|\le\theta|\Delta u_{j-1}|+C\|\Delta A_j\|$, so their sum is bounded, as are the changes in the sums of log row factors and log determinants.
* For fixed infinite codes the corresponding tail points are Lipschitz in all translations, with constant at most $1/(1-\rho)$ in the maximum parameter norm. Thus every secant matrix varies by at most $C\eta|t-t'|$, and the final slope by at most $C'\eta|t-t'|$, uniformly in word length, by the slope recursion. In particular these bounds do not require control of the eccentricity of the product.

Consequently the singular exponents above hold for any tails. In formulas involving $R_w,S_w$ without specified tails take the derivative at a fixed point of $D$.

## Universal upper bound

The curved cylinder $g_w D$ has boundary length $O(R_w)$ and area $O(R_w S_w)$ by the derivative comparisons. It meets
$O(1+R_w/\epsilon+R_w S_w/\epsilon^2)$ grid squares of side $\epsilon$ by counting contained squares and covering the boundary by length-$\epsilon$ arcs. Condition on prefixes of length $n$. Their Shannon entropy is $nH+o(n)$ by (1) and bounded convergence (all negative log cylinder masses are $O(n)$). The mean log of this covering bound gives an upper bound for the remaining entropy. Taking $n=\lfloor\log(1/\epsilon)/\lambda_j\rfloor$ for $j=1,2$ and using bounded convergence again gives upper dimension at most
$\min(H/\lambda_1,1+(H-\lambda_1)/\lambda_2)=L^{-1}(H)$.

## A uniform small-distance estimate

Write $\Pi_t$ for the coding into $D$. Consider fixed codes with common prefix $w$ and next letters $i\ne k$. Their tails after $w$ have difference $\Delta=X-Y$. Separation gives $|\Delta|\ge c>0$. Vary translations by $t_i=v+d$, $t_k=v-d$ with other parameters and $v$ fixed. As a function of $d$, $\Delta$ equals $2d$ plus a function with Lipschitz constant at most $2\rho/(1-\rho)<2$. The map
$$
 d\longmapsto (\Delta_1+u_w\Delta_2,\Delta_2)
$$
is uniformly bi-Lipschitz for sufficiently small $\eta$, by the slope bounds (using the actual secants). Thus if on a measurable parameter subset $R_w\ge r_*$ and $S_w\ge s_*$, the parameter volume on that subset giving coded distance at most $\epsilon$ is
$$
 \le C\min(1,\epsilon/r_*)\,{\bf 1}_{\{\epsilon\ge c' s_*\}}
 \ \le\ C_q\epsilon^q/
 \begin{cases}
 r_*^q,&0<q\le1,\\
 r_*s_*^{q-1},&1<q<2.
 \end{cases}                                                       \tag{2}
$$
Indeed the first-row equation confines the first output coordinate to a strip of width $O(\epsilon/r_*)$, while the least singular value and separation give the cutoff. Integrate in the remaining parameters. Constants absorb all distortion comparisons.

## Varying the probabilities

Write $m_t$ also for the symbolic probability. On a parameter ball of diameter $\xi$, for any reference parameter $t_0$ in the ball,
$$
 m_t([w])\le C e^{C\xi |w|}m_{t_0}([w]).                          \tag{3}
$$
For the determinants at a fixed tail this follows termwise from the uniform Lipschitz dependence of finite suffixes and the positive determinant bound. Summing the determinants over words and taking $n$th roots gives the same log-Lipschitz estimate for $\lambda$ by the transfer limit. Use (1).

Fix rational $0<q<2$ and a parameter subset where $H>h_0$, $\lambda_1<l_1,\lambda_2<l_2$, with
$L_0(q)<h_0$, where $L_0$ uses the upper bounds $l_j$. Such rational choices with positive $l_j$ cover $q<L^{-1}(H)$. On each parameter restrict $m_t$ to codes satisfying simultaneously for all $n\ge m$
$$
 m_t([w_n])\le e^{-nh_0},\qquad R_{w_n}\ge e^{-nl_1},
 \qquad S_{w_n}\ge e^{-nl_2}.
$$
Call the restricted measure $\gamma_t$. Its mass tends to one as $m$ increases. All restrictions are measurable by finite-cylinder limits.

At dyadic $\epsilon=2^{-j}$ take prefix length $k=\lceil C_0\log(1/\epsilon)\rceil$ such that each cylinder diameter is at most $\epsilon$ by contraction. For pairs of distinct $k$-words replace their tails by fixed continuations at cost at most $2\epsilon$ in distance. Estimate the average over the subset of the $\gamma_t\times\gamma_t$ mass of coded pairs at distance $\le\epsilon$. For a pair with common prefix of length $n<k$ use (3) twice at length $k$, then (2) at radius $3\epsilon$ on the parameters where the prefix restrictions hold. For $n\ge m$ the latter costs at most $C\epsilon^q e^{nL_0(q)}$. The sum of reference pair probabilities for eligible common prefixes is at most
$C e^{-n(h_0-C\xi)}$ since eligibility at even one parameter implies this bound on that reference cylinder by (3) in reverse. For $n<m$ use (2) with a constant depending on $m$. Equal $k$-words contribute at most $e^{-kh_0}$ directly. Therefore the average is bounded by
$$
 e^{-kh_0}+C_m\epsilon^q e^{2C\xi k}
 \left(1+\sum_{n=m}^{k-1} e^{-n(h_0-C\xi-L_0(q))}\right).
$$
Choose $C_0$ also large enough that $C_0h_0>q$. For any $0<q'<q$, shrink the parameter ball so the series is bounded and this expression is $O_m(\epsilon^{(q+q')/2})$. A countable cover suffices. Markov's inequality and summability on dyadic scales imply pair mass at most $\epsilon^{q'}$ eventually for almost every parameter. Hence, by using a grid of side at most $\epsilon/2$, the normalized restriction has Shannon entropy at least $q'\log(1/\epsilon)+O_{m,t}(1)$, since the sum of squared cell masses is bounded by the normalized pair mass. Comparable grid sizes change entropy by at most a constant by bounded overlap. Concavity passes the bound to the full measure with the factor $\gamma_t(1)$. Take countably many $m$ and rational $q',q$, and let the restricted masses increase to one. This proves the matching lower bound and the theorem.

The arguments use a product stable coordinate and two expanding coordinates with a dominated cone near diagonal contractions. They leave open density at arbitrary maps of the question.
