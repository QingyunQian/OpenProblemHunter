# PC-1538 | A row gap from two sheared tori

**Yes.** At every finite positive inverse temperature the periodic-limit two-spin function decays exponentially in graph distance, uniformly over the limits in [PC-1538](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1538). We prove a modulus gap for a normal row transfer matrix. Only auxiliary tori have to have comparable dimensions. This gives the arbitrary-direction and arbitrary-aspect-ratio conclusion without using an axis asymptotic.

## Row transfer

Use lattice steps $`(1,0),(0,1),(1,-1)`$ and their negatives. Dropping a configuration-independent factor gives Ising coupling $J=-\beta/2$. At row circumference $m$ set

$$
 T(s,t)=\exp J\left[\frac12\sum_i(s_i s_{i+1}+t_i t_{i+1})
                   +\sum_i s_i(t_i+t_{i-1})\right].
$$

All subscripts are cyclic. For the row permutation $R$ sending $`t_i`$ to $`t_{i+1}`$ (new entry at $i$ is $`t_{i+1}`$), let $`U|t\rangle=|Rt\rangle`$. Then $`T^*=TU`$ by inspection, and $T$ commutes with $U$. Thus $T$ is normal. Its strictly positive entries give a simple Perron root $\lambda$ with unit vector $p$, invariant under translations and global spin flip. For even $h$,

$$
 \operatorname{Tr}|T|^h=\operatorname{Tr}(T^h U^{h/2}).
$$

Expanding the trace gives $`\sum_{\sigma^{(0)},\dots,\sigma^{(h-1)}} T(\sigma^{(0)},\sigma^{(1)})\cdots T(\sigma^{(h-1)}, R^{h/2}\sigma^{(0)})`$, so the terminal row $`\sigma^{(h)} = R^{h/2}\sigma^{(0)}`$ satisfies $`\sigma^{(h)}_i = \sigma^{(0)}_{i+h/2}`$. Thus the trace identifies vertex $`(i,h)`$ with $`(i+h/2,0)`$, and the sheared torus period lattice is $`\Lambda_{m,h} = \mathbb Z(m,0) + \mathbb Z(-h/2,h)`$ — i.e., second period generator $`(s,h)`$ with the specific sign $s = -h/2$ rather than an arbitrary $`|s|=h/2`$. Choosing $s = +h/2$ with the same edge steps $`(1,0),(0,1),(1,-1)`$ corresponds instead to $`\operatorname{Tr}(T^h U^{-h/2})`$ and produces a distinct finite torus partition function whenever $h \not\equiv 0 \pmod m$ (e.g., at $`(m,h)=(6,4)`$), although the asymptotic estimate (1) below holds for either sign $s=\pm h/2$.

## Exponentially small relative error for the auxiliary traces

We show for $m\ge 3$, even $h\ge 4$, and $m/5\le h\le m$ that

$$
 \operatorname{Tr}|T|^h=\exp(mh b_J)(1+O_J(e^{-c_Jm})). \tag{1}
$$

We give details because control of just the limiting free energy would not suffice. Factoring out $`2^{|V|}\prod_{e\in E}\cosh J = (2\cosh^3 J)^{mh}`$, we apply the toroidal Kac–Ward formula of [Cimasoni, Theorem 3.3](https://arxiv.org/pdf/1101.5559) and verify each of its hypotheses for the sheared torus $`G_{m,h} \subset \Sigma_{m,h}`$:
- **Flat surface with trivial holonomy and odd-$`2\pi`$ cone angles:** Equip $\mathbb R^2$ with the equilateral triangular Euclidean metric in which the six lattice steps $`(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)`$ are unit vectors at consecutive angles $\pi/3$. The quotient $`\Sigma_{m,h} = \mathbb R^2/\Lambda_{m,h}`$ is a closed orientable flat torus ($`g=1`$) with trivial holonomy and no cone singularities, so every point has total angle $2\pi$, an odd multiple of $2\pi$.
- **Straight-line cellular embedding with no self-loops or parallel edges:** The lattice edges give a straight-line embedding of $`G_{m,h}`$ on $`\Sigma_{m,h}`$ whose faces are equilateral triangular discs. For $m\ge 3$ and even $h\ge 4$, $`G_{m,h}`$ has no self-loops and no parallel edges: any nonzero period $`(am-bh/2, bh)\in\Lambda_{m,h}`$ has $`|bh|\ge h\ge 4>2`$ when $b\ne 0$ (exceeding the maximum second-coordinate magnitude $2$ of any difference $`d_j-d_k`$ of step vectors), while when $b=0$ its horizontal coordinate $`|am|\ge m\ge 3`$ cannot equal $1$ or $2$. In the gap argument below with $q=2\lfloor m/8\rfloor$ and $h\in\{q,2q\}$, taking $m\ge 40$ ensures $m\ge 3$, even $h\ge q\ge 10\ge 4$, and $`m/5\le q<2q\le m/2\le m`$.
- **Extension to negative couplings and Arf signs:** Cimasoni, Theorem 3.3 is a polynomial identity in the high-temperature edge weights $`x_e`$, so it extends directly to negative couplings $`x_e = \tanh J = t \in (-1,0)`$ (for every finite $`\beta>0`$, $`J=-\beta/2<0`$). On the flat torus ($`g=1`$) with trivial holonomy, the four discrete spin structures correspond to periodic or antiperiodic boundary characters $`(\pm 1, \pm 1)`$ along the two period generators $`(m,0)`$ and $`(-h/2,h)`$. The periodic–periodic sector is the unique spin structure with Arf invariant $1$ (contributing a minus sign in $`\frac12\sum_\lambda (-1)^{\operatorname{Arf}(\lambda)}(\det K_\lambda)^{1/2}`$), whereas the other three sectors have Arf invariant $0$ (plus signs), and each square-root branch $`(\det K_\lambda)^{1/2}`$ is specified by having constant term $+1$ at $t=0$.

For clarity the one-site determinant in this convention is, with $t=\tanh J$,

$$
 P(x,y)=(1+t^2)^3+8t^3
 -2t(1-t^2)^2(\cos x+\cos y+\cos(x-y)).
$$

See also the triangular-lattice calculation of [Athanasopoulos and Ueltschi](https://arxiv.org/pdf/2407.05303). To reproduce this directly order the six directions starting with $`(1,0),(0,1),(-1,1)`$ and then their negatives. Take $`D_{jj}=\exp(i(x,y)\cdot d_j)`$ and $`B_{jk}=e^{i\pi r/6}`$ for $r=k-j\bmod 6$ represented in $`[-2,2]`$, zero for opposite directions. Expanding $`\det(I-tDB)`$ in principal minors gives the coefficients in degrees 0 through 6 as $1,-2S,3,8+4S,3,-2S,1$ where $S$ is the cosine sum. Indeed $S\ge-3/2$ by $`|1+e^{ix}+e^{iy}|^2\ge0`$ and for $`u=-t\in[0,1)`$

$$
 P(x,y)\ge(1-u)^4(1+u+u^2)>0,
$$

using only finite $\beta$. Each sector determinant $`\det K_\lambda`$ is a product of $`P(x,y)`$ over its $mh$ torus frequencies, hence remains strictly positive throughout $`t\in(-1,0]`$; by continuity from $t=0$ using this strict positivity of $`P(x,y)`$, the $`+1`$-constant-term square-root branch coincides with the positive real square root $`\sqrt{\det K_\lambda}>0`$ everywhere on $`(-1,0]`$.

Each determinant is a product of $P$ over the $mh$ frequencies with specified signs on the period lattice $`\Lambda_{m,h}`$. The shear changes these frequencies but preserves the local symbol. The periodic logarithm of $P$ is analytic on a complex strip of positive width by compactness and strict positivity. Its Fourier coefficients are exponentially decreasing by contour translation. In the frequency average of $\log P$, character orthogonality keeps only indices in the period lattice, each multiplied by a unit scalar. Every nonzero such index has $\ell^\infty$ length at least $`\min(m,h)`$. The average thus differs from the constant Fourier coefficient by $`O(e^{-cm})`$ uniformly in the signs. Multiplication by $mh/2$ and exponentiation still give exponentially small relative error with a smaller rate. The signed coefficients of the four roots sum to one ($`\tfrac12(1+1+1-1)=1`$). This proves (1) with $`b_J=\log(2\cosh^3J)+\tfrac12\widehat{\log P}(0)`$, where the hat denotes normalized torus average at zero.

## Recovering a uniform gap

Let $q=2\lfloor m/8\rfloor$ for $m\ge 40$ (so $q\ge 10$ is even and $`m/5\le q<2q\le m/2\le m`$) and let $`a_i`$ be the moduli of all eigenvalues, $`a_1=\lambda`$. From (1) at $q,2q$,

$$
 1-O(e^{-cm})\le\frac{\sum_i a_i^{2q}}{(\sum_i a_i^q)^2}
 \le \frac{\lambda^q}{\sum_i a_i^q}\le1.
$$

In particular $`\sum_{i>1}(a_i/\lambda)^q=O(e^{-cm})`$. Taking $`q`$-th roots gives $`a_i/\lambda\le\theta_J<1`$ for every $`i>1`$ and all sufficiently large $m$. Write $A=T/\lambda$ and $`\Pi=|p\rangle\langle p|`$. Normality gives

$$
 \|A^r-\Pi\|\le\theta_J^r\quad(r\ge1),\qquad
 \|A^r-\Pi\|_1\le C e^{-cm}\quad(r\ge q).
$$

## Passing to periodic limits

Take the shorter side as row width $m$ and the longer as height $H\ge m$. Exchanging the two coordinates preserves the lattice. For a fixed displacement $`(a,b)`$ with $b\ge0$ (invert both coordinates if necessary), let $`S_i`$ multiply a row by its spin at $i$. The ordinary torus correlation is

$$
 \frac{\operatorname{Tr}(S_0 A^b S_a A^{H-b})}{\operatorname{Tr} A^H}
 =\langle p,S_0 A^b S_a p\rangle+O(e^{-cm}).
$$

Indeed $H-b\ge q$ eventually, and the other factors are contractions. This applies also at odd $m,H$. Spin flip kills the Perron contribution between the insertions, so the absolute value is at most $`\theta_J^b+O(e^{-cm})`$ with the trivial bound at $b=0$.

For this same width the square $m\times m$ gives the **same** Perron matrix element to exponential accuracy. On the square exchange axes to get the other bound $`\theta_J^{|a|}+O(e^{-cm})`$. Hence every subsequential limit is bounded by $`\theta_J^{\max(|a|,|b|)}`$, which is at most $`\theta_J^{\operatorname{dist}(0,(a,b))/2}`$. The rate is independent of the displacement. We take the thermodynamic limit for each fixed displacement, as required.

The [posing survey](https://arxiv.org/abs/2001.11566) discusses decay in frustrated systems. The conclusion here is for periodic thermodynamic limits. It makes no claim of strong spatial mixing under arbitrary exterior conditions.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted Codex session trajectory](trace/session_trajectory_redacted.jsonl) and [research log](trace/log.md).
