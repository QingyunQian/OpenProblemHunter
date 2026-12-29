# Two independent speeds exclude bounded-check depolarizing hashing through 0.1538015625

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## 1. Result

For iid $P_p=(1-p,p/3,p/3,p/3)$ on qubit Pauli labels let $S$ be any stabilizer space of rank $r_S$, $Y=[E,\cdot]|_S$ its syndrome, and $w_i$ the minimum weight of a stabilizer supported nontrivially at the active site $i$. Measure entropy in bits in this statement.

**Theorem.** For each of the following two pairs
$$
 (p_0,\alpha)=\left(\frac{98433}{640000},\frac{29}{10^7}\right)
          \quad\text{or}\quad
          \left(\frac{246081}{1600000},\frac{65}{10^7}\right),
$$
and for every $0<p\le p_0$,
$$
 H(E\mid E+S)+H(Y)-r_S\le
       -\alpha\sum_{i\ {\rm active}} b_0^{w_i-1},\qquad
        b_0=\frac{523}{1000}.                 \tag{1}
$$
The first endpoint is $0.1538015625$. The second gives a larger penalty up to $0.153800625$. Consequently a reliable stabilizer family with generating weight at most $w$ satisfies
$$
       \limsup k/n\le 1-\frac{H(P_p)}{1-\alpha b_0^{w-1}}<1-H(P_p).
$$
There is no degree restriction. The entropy inequality itself holds for every binary linear space of Pauli labels.

This advances the general exclusion for [PC-90483](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562) by $0.0003715625$ over [the signed four-letter comparison through $0.15343$](https://github.com/OpenRSI-Foundation/physics-commons/issues/13555). It leaves a gap to the single-direction positive side of [Khodaiemehr and Feng](https://arxiv.org/abs/2612.27233), and leaves open the location of the transition, attainment there and the general Pauli classification.

We build on [Lyu and He, Lemma VI.2](https://arxiv.org/pdf/2612.20408#page=16), [Hassani, Kudekar, Mondelli and Urbanke](https://arxiv.org/abs/2612.21208), [Yueheng Shi's hybrid interpolation](https://github.com/OpenRSI-Foundation/physics-commons/issues/11537) and the [sitewise penalty argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/12754). The new step is to choose the rate of leaving a four-letter observation and the speed of weakening a binary observation independently. This retains the full odd series. A single four-letter prior inequality suffices at each time without estimating the distribution of past binary observations. We derive the comparison below and give the directed numerical details in the [certificate](certificate.md).

## 2. Observation process

Use nats from here through §5. Take a uniform input in $S$. Its conditional entropy after additive noise equals $H(E\mid E+S)$, since the observation given $E$ is uniform in $E+S$, and given the observation, input and error determine each other.

The intact four-letter noise has bias $z$ on each nontrivial character, with probabilities proportional to $(r,1,1,1)$. Use
$$
 r=\frac{1+3z}{1-z},\quad a=\tfrac12\ln r,\quad y=\tfrac12a,\quad
 b=\tanh a=\frac{2z}{1+z},\qquad \lambda=\frac{1+z}2.
$$
Start at $z_0=1-4p_0/3$, respectively $635945/800000$ or $635946/800000$ and evolve by $\dot a=-a$, so $\dot z=-y(1+3z)(1-z)$. All rates below depend on the common current $z$. Sites evolve independently using histories independent of the input.

* On an intact site, reveal the entire input at rate $2y\rho F$. At rate $y\rho x$ **for each character**, instead reveal that character of the input, leaving a binary observation in the pair of compatible letters. Here $F+x=z$ and $F,x\ge0$. At birth choose a binary bias $g$ from a prescribed distribution, record that choice, and put $u=\operatorname{atanh}g$. The new observation replaces the old observation.
* On each live binary site, $\dot u=-\sigma u$. Reveal the remaining input at rate $\sigma u\tanh u$.
* Fully disclosed sites stay disclosed. The first jump on each stage ends that stage.

We use $\rho>0$ and $\sigma=\rho(1+h)$, $h\ge0$. These are the two speeds. A fixed-time observation includes the histories, the disclosed values and the current noisy readings. It retains no past noisy readings. Disclosed linear equations restrict the input to an affine subspace, which may be translated to a linear one. Differentiation below consists of the variation of the current channel laws plus hazard times the change of conditional entropy in a jump. For fixed finite length, rates are bounded on finite time intervals and there are at most two jumps per site. Thus the derivative computations apply almost everywhere and integrate on each such interval.

## 3. A joint inequality on the posterior

For $X\in[-1,1]$ write
$$
 O(X)=\tfrac{1+X}2\ln\tfrac{1+X}2-\tfrac{1-X}2\ln\tfrac{1-X}2
 =\sum_{j=3,5,\ldots}\frac{X-X^j}{(j-1)j}.
$$
The identity follows by expansion on the interior and absolute convergence on the closed interval. We use $0\ln0=0$. At a fixed observation (including histories), the error posterior $\nu$ is on an affine space. Its log density there is a constant plus $\sum_\chi l_\chi\chi$, where the error signs on an intact site have coefficients $y$ and the single binary error sign has coefficient $u$. Indeed the ratio of the two intact probabilities is $\exp(4y)=r$. With $X_\chi=\mathbb E_\nu\chi$,
$$
                   \sum_\chi l_\chi O(X_\chi)\ge0.                  \tag{2}
$$
For each odd $j$, the convolution $\nu^{*j}$ stays on the same affine space. Substitution into the log density gives
$$
 \sum_\chi l_\chi (X_\chi-X_\chi^j)
 =H(\nu^{*j})-H(\nu)+D_{\rm KL}(\nu^{*j}\Vert\nu)\ge0,
$$
where adding independent random shifts cannot decrease entropy. This proves (2). Individual sites need not make nonnegative contributions.

For a binary site, fix the other observations and let the input sign have prior mean $\xi$. Write $d(t)=((1+t)\ln(1+t)+(1-t)\ln(1-t))/2$ and $c_u=\tanh u$. The conditional entropy after this channel is
$$
 H_{\rm bin}=\ln 2-d(\xi)-d(c_u)+d(c_u\xi).
$$
Multiplying its drift by the specified speed and including the cost of disclosure gives
$$
 \sigma u\left\{(1-c_u^2)(u-\xi\operatorname{atanh}(c_u\xi))-c_uH_{\rm bin}\right\}
                         =\sigma u\,\mathbb E O(X).                 \tag{3}
$$
For the equality substitute $X=(c_u\pm\xi)/(1\pm c_u\xi)$ with probabilities $(1\pm c_u\xi)/2$. The part of the input entropy remaining after revealing this site is unchanged by the channel and its disclosure, so (3) applies to the full conditional entropy.

## 4. The intact-site test

Fix the remaining observations and let $w=(w_0,w_1,w_2,w_3)$ be the conditional prior at an intact site. Define, with $f(t)=t\ln t$ and all six unordered pairs included,
$$
 \begin{aligned}
 H&=-\sum_i f(w_i),&
 A&=\sum_{i<j} f(w_i+w_j),&
 D&=A+2H,\\
 J_c&=\sum_{i<j}(w_i+w_j)
       \left[d(c)-d\!\left(c\,\frac{w_i-w_j}{w_i+w_j}\right)\right],\\
 t_i&=1+(r-1)w_i,&
 I&=\frac{f(r)-\sum_i f(t_i)}{r+3},\\
 R&=(1+3z)(1-z)\,\frac{\partial I}{\partial z}
   =\frac{4r}{(r+3)^2}\left[3\ln r-\sum_i(4w_i-1)\ln t_i\right].
 \end{aligned}                                                     \tag{4}
$$
Zero pair masses contribute zero. $I$ is the mutual information through this site and $yR$ is the entropy drift before any disclosures. The sum of the six pair masses times their input entropies is $A+3H=H+D$. The three possible character disclosures partition these pairs. After character disclosure, the within-pair mutual information summed over the three choices is $\mathbb E_g J_g$. Thus the total loss by jumps divided by $y\rho$ is
$$
 L=2F(H-I)+x\{3(H-I)-(H+D)+\mathbb E_g J_g\}
   = F(D+I)-z A-3z I+x\mathbb E_g J_g.                           \tag{5}
$$

For the three intact error signs write $O_A=\sum_\chi\mathbb E O(X_\chi)$, conditional on the outside observations. The exact identity is
$$
 O_A=z A-\lambda J_b+3z I+R.                                     \tag{6}
$$
Indeed at output $i$, of probability $t_i/(r+3)$, each sign pairs $i$ with one other letter $j$. Its positive and negative posterior masses have numerators $r w_i+w_j$ and $w_k+w_l$, with common denominator $t_i$. Summing over ordered pairs gives
$$
 (r+3)O_A=
 \sum_{i\ne j} f(rw_i+w_j)-2A
       -\sum_i[(3r+1)w_i-1]\ln t_i .
$$
In the first sum group both orders of each pair. The result is $(r+1)(A-J_b)+3f(r)$. Using (4) proves (6).

Set $c=zh$ and $\omega=1+h-1/\rho$. It suffices that every prior satisfy
$$
 \boxed{\quad
 N=F D+(F+3c)I+c A+x\mathbb E_g J_g-(1+h)\lambda J_b+\omega R\le0 .
 \quad}                                                           \tag{7}
$$
In fact (5) and (6) show $N=L-R/\rho+(1+h)O_A$. The intact contribution to the derivative of expected conditional entropy is $y(R-\rho L)=\sigma y O_A-y\rho N$. Adding (3) over live binary sites and using the **same** factor $\sigma$ everywhere in (2) proves that the derivative is nonnegative. This argument requires no comparison between distributions of different binary cohorts.

## 5. Controls

For $0<z<7/40$ take $F=h=\omega=0$, so $\rho=\sigma=1$. Use a deterministic binary birth with $u\tanh u=a$ and $g=\tanh u$. Then $g\ge b$ and $J_g/(g\operatorname{atanh}g)\le J_b/(b\operatorname{atanh}b)$. For each pair the ratio, after division by its mass, is an average of $(1-\xi^{2k})/(2k)$ with weights proportional to $g^{2k}/(2k-1)$ for $k\ge1$, where $\xi$ is the prior bias of that pair. These values decrease with $k$ and increasing $g$ shifts the weights to larger $k$. Since $\lambda b=z$, this proves (7).

On $7/40\le z\le 4/5$, use the [table](shape_table.h) and [certificate](certificate.md). Each row gives $40z$, followed by $10^6$ times $F,g,h,\omega_{\rm raw}$. At each node $z=i/800$ first interpolate the four table entries linearly between surrounding rows and undo the scaling. Subtract the signed integer at index $i-140$ in the zero-based offsets array divided by $10^6$ from $\omega_{\rm raw}$ to obtain $\omega$. This gives a single $g$ at that node. Put $c=zh$. Between consecutive **nodes** interpolate $F,c,\omega$ linearly and use the corresponding linear interpolation of the two measures $x\delta_g$ at the endpoints. Their interpolated total mass equals $x=z-F$. Normalize by $x$ for the birth distribution. This makes $x\mathbb E_g J_g$ affine in the node interval for each fixed prior. Set $h=c/z$ and $\rho=1/(1+h-\omega)$. The certificate proves (7) on the full range, including all limiting priors.

At infinite time all surviving observations are fair. Indeed $\sigma$ is eventually one, and a late binary birth in the low range also starts with bias tending to zero. Given histories, conditional entropy tends in bits to the dimension of the intersection of $S$ with the product of the local subspaces surviving disclosure. This follows by continuity on finite alphabets for each history with eventual disclosure status fixed and bounded convergence. Let $P,J$ be the terminal probabilities of the entire plane and of one specified line, respectively. The three lines have the same probability by symmetry. A binary birth at half log odds $u$ survives to the end with probability $\operatorname{sech}u$, since the integrated remaining hazard is $\int_0^u\tanh s\,ds$, independent of the speed. The [terminal calculation](certificate.md) gives directed bounds in bits. Write $m_*=1-h_2(2p_0/3)$ and $d_*=2-H_2(P_{p_0})$. At the larger endpoint,
$$
 \begin{aligned}
 P+J &\le 0.5230187428453047580,&
 2P+3J&\le 1.1369487207887454196,\\
 m_*-(P+J)&\ge 0.0000029838231500422,&
 d_*-(2P+3J)&\ge 0.0000090558033652690.
 \end{aligned}                                                     \tag{8}
$$
At the smaller endpoint the last two margins are at least $0.0000065925519319260$ and $0.0000160785735320925$. In both cases $m_*-\alpha>0.523$.

## 6. Penalty and rates

Let $\Phi$ denote the expected intersection dimension against an independent product of local subspaces. We have bounded error ambiguity in bits from above by $\Phi$ for the terminal law. The syndrome deficit in bits is at least $\Phi$ for the symmetric law with containment probability $m_*$ for a specified nonzero vector and mean dimension $d_*$. This uses [Lyu and He, Lemma VI.2](https://arxiv.org/pdf/2612.20408#page=16). Indeed the syndrome entropy is $H(E+U_{S^\perp})-\dim S^\perp$ with independent uniform $U_{S^\perp}$. Condition on the other outputs at each site to replace the noise by uniform noise on the local orthogonal complement selected by their lemma, averaging the resulting entropy over the flag. Repeat at every site. Conditional on all flags the new output is uniform on a sum of subspaces, of codimension exactly the relevant intersection dimension. Ordinary and symplectic complements give the same local law by symmetry.

For a fixed realization of the other restrictions, let $T'$ be the projection onto the current site of the still-allowed part of $S$. The expected remaining dimension is the dimension of the kernel plus $0,m$ or $d$ when $\dim T'=0,1,2$, respectively, for a symmetric law with statistics $m,d$. Move mass $\alpha$ from planes to zero in the syndrome law. This is possible since the plane mass is $3m_*-d_*\ge2m_*-1>\alpha$, using that a single error character has entropy at most the whole error. By (8), even $m_*-\alpha,d_*-2\alpha$ dominate the terminal statistics. Restoring the mass one site at a time gives an extra $\alpha\mathbb E\dim T'$ per site. A word realizing $w_i$ has all of its other letters admitted with probability at least $(m_*-\alpha)^{w_i-1}\ge b_0^{w_i-1}$. Then $\dim T'\ge1$. This proves (1) at each stated endpoint with its own constant. Additional independent depolarizing noise reaches that endpoint from any smaller positive $p$ by multiplication of Fourier biases. It weakly increases both the uniform-input ambiguity and syndrome entropy, proving (1) throughout.

More generally the same entropy bound holds for independent site-dependent errors with laws $Q_i$ when for each $i$ there is an independent additive noise law $B_i$ with $Q_i*B_i=P_{p_0}$. For example, write $\theta_{i,\chi}$ for the three real nontrivial Fourier coefficients of $Q_i$. For nonzero coefficients, this hypothesis holds exactly when
$$
 1 + z_0\sum_{\chi\ne1}\chi(g)/\theta_{i,\chi}\ge 0
 \quad\text{for every Pauli label }g
$$
at each site. The left side divided by four is the only possible law $B_i$ by Fourier inversion. Adding this noise only decreases information about the uniform input in $S$ and only increases syndrome entropy. This extension concerns the entropy inequality and does not require the $Q_i$ to be symmetric.

For a stabilizer at least $r_S=n-k$ sites are active by isotropy. A generating set of weight at most $w$ implies $w_i\le w$ at all of them. Apply the coherent-information converse in [Qian and Yu, §1](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md) to get the rate claim. More generally (1) permits at most $o(n)$ sites touched by a stabilizer of any fixed bounded weight in a reliable family approaching hashing here.
