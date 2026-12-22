# PC-1538 | A row gap from two sheared tori

**Yes.** At every finite positive inverse temperature the periodic-limit two-spin function decays exponentially in graph distance, uniformly over the limits in [PC-1538](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1538). We prove a modulus gap for a normal row transfer matrix. Only auxiliary tori have to have comparable dimensions. This gives the arbitrary-direction and arbitrary-aspect-ratio conclusion without using an axis asymptotic.

## Row transfer

Use lattice steps $(1,0),(0,1),(1,-1)$ and their negatives. Dropping a configuration-independent factor gives Ising coupling $J=-\beta/2$. At row circumference $m$ set
$$
 T(s,t)=\exp J\left[\frac12\sum_i(s_i s_{i+1}+t_i t_{i+1})
                   +\sum_i s_i(t_i+t_{i-1})\right].
$$
All subscripts are cyclic. For the row permutation $R$ sending $t_i$ to $t_{i+1}$ (new entry at $i$ is $t_{i+1}$), let $U|t\rangle=|Rt\rangle$. Then $T^*=TU$ by inspection, and $T$ commutes with $U$. Thus $T$ is normal. Its strictly positive entries give a simple Perron root $\lambda$ with unit vector $p$, invariant under translations and global spin flip. For even $h$,
$$
 \operatorname{Tr}|T|^h=\operatorname{Tr}(T^h U^{h/2}).
$$
This is an ordinary partition function with the last row joined to a translate of the first. The period lattice has generators $(m,0),(s,h)$ with $|s|=h/2$ up to choice of conventions.

## Exponentially small relative error for the auxiliary traces

We show for $h$ even and $m/5\le h\le m$ that
$$
 \operatorname{Tr}|T|^h=\exp(mh b_J)(1+O_J(e^{-c_Jm})). \tag{1}
$$
We give details because control of just the limiting free energy would not suffice. Use the toroidal Kac–Ward identity ([Cimasoni, Theorem 3.3](https://arxiv.org/pdf/1101.5559)) after taking out $(2\cosh^3 J)^{mh}$. This is a half sum of four square roots, three with plus signs and one with a minus sign. Each root has constant term one. The polynomial identity extends to negative weights. In the flat frame the four matrices use periodic or antiperiodic characters on the two generators.

For clarity the one-site determinant in this convention is, with $t=\tanh J$,
$$
 P(x,y)=(1+t^2)^3+8t^3
 -2t(1-t^2)^2(\cos x+\cos y+\cos(x-y)).
$$
See also the triangular-lattice calculation of [Athanasopoulos and Ueltschi](https://arxiv.org/pdf/2407.05303). To reproduce this directly order the six directions starting with $(1,0),(0,1),(-1,1)$ and then their negatives. Take $D_{jj}=\exp(i(x,y)\cdot d_j)$ and $B_{jk}=e^{i\pi r/6}$ for $r=k-j\bmod 6$ represented in $[-2,2]$, zero for opposite directions. Expanding $\det(I-tDB)$ in principal minors gives the coefficients in degrees 0 through 6 as $1,-2S,3,8+4S,3,-2S,1$ where $S$ is the cosine sum. In particular the root sign can be fixed by continuation from zero. Indeed $S\ge-3/2$ by $|1+e^{ix}+e^{iy}|^2\ge0$ and for $u=-t\in[0,1)$
$$
 P\ge(1-u)^4(1+u+u^2)>0.
$$
This uses only finite $\beta$.

Each determinant is a product of $P$ over the $mh$ frequencies with specified signs on the period lattice. The shear changes these frequencies but preserves the local symbol. The periodic logarithm of $P$ is analytic on a complex strip of positive width by compactness and strict positivity. Its Fourier coefficients are exponentially decreasing by contour translation. In the frequency average of $\log P$, character orthogonality keeps only indices in the period lattice, each multiplied by a unit scalar. Every nonzero such index has length at least $\min(m,h)$. The average thus differs from the constant Fourier coefficient by $O(e^{-cm})$ uniformly in the signs. Multiplication by $mh/2$ and exponentiation still give exponentially small relative error with a smaller rate. The signed coefficients of the four roots sum to one. This proves (1) with $b_J=\log(2\cosh^3J)+\tfrac12\widehat{\log P}(0)$, where the hat denotes normalized torus average at zero.

## Recovering a uniform gap

Let $q=2\lfloor m/8\rfloor$ for large $m$ and let $a_i$ be the moduli of all eigenvalues, $a_1=\lambda$. From (1) at $q,2q$,
$$
 1-O(e^{-cm})\le\frac{\sum_i a_i^{2q}}{(\sum_i a_i^q)^2}
 \le \frac{\lambda^q}{\sum_i a_i^q}\le1.
$$
In particular $\sum_{i>1}(a_i/\lambda)^q=O(e^{-cm})$. Taking $q$-th roots gives $a_i/\lambda\le\theta_J<1$ for every $i>1$ and all sufficiently large $m$. Write $A=T/\lambda$ and $\Pi=|p\rangle\langle p|$. Normality gives
$$
 \|A^r-\Pi\|\le\theta_J^r\quad(r\ge1),\qquad
 \|A^r-\Pi\|_1\le C e^{-cm}\quad(r\ge q).
$$

## Passing to periodic limits

Take the shorter side as row width $m$ and the longer as height $H\ge m$. Exchanging the two coordinates preserves the lattice. For a fixed displacement $(a,b)$ with $b\ge0$ (invert both coordinates if necessary), let $S_i$ multiply a row by its spin at $i$. The ordinary torus correlation is
$$
 \frac{\operatorname{Tr}(S_0 A^b S_a A^{H-b})}{\operatorname{Tr} A^H}
 =\langle p,S_0 A^b S_a p\rangle+O(e^{-cm}).
$$
Indeed $H-b\ge q$ eventually, and the other factors are contractions. This applies also at odd $m,H$. Spin flip kills the Perron contribution between the insertions, so the absolute value is at most $\theta_J^b+O(e^{-cm})$ with the trivial bound at $b=0$.

For this same width the square $m\times m$ gives the **same** Perron matrix element to exponential accuracy. On the square exchange axes to get the other bound $\theta_J^{|a|}+O(e^{-cm})$. Hence every subsequential limit is bounded by $\theta_J^{\max(|a|,|b|)}$, which is at most $\theta_J^{\operatorname{dist}(0,(a,b))/2}$. The rate is independent of the displacement. We take the thermodynamic limit for each fixed displacement, as required.

The [posing survey](https://arxiv.org/abs/2001.11566) discusses decay in frustrated systems. The conclusion here is for periodic thermodynamic limits. It makes no claim of strong spatial mixing under arbitrary exterior conditions.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
