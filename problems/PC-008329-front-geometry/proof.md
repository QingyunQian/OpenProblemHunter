# PC-8329 · Bulk chaos and finite range alone do not fix a contour exponent

## Statement of the obstruction

Use the usual ballistic-front premise of the question. If the class contains a nonintegrable spin system with a ballistic scrambling front for a local spin probe along a fixed generic ray, it cannot be true that **all** such fronts have the proposed KPZ widths. In fact, either the starting front already fails the proposed scaling, or one of four fixed, short-range, time-independent reassignments of the *same* spins has a ballistic front with two fixed contours separated by at least a constant times $\sqrt t$ along an unbounded sequence. The construction works in either dimension. It requires no rate of approach of the original front speed.

This is a negative answer about sufficiency of the listed hypotheses. It is a closure argument, not a derivation of the exponent for a spatially homogeneous chaotic magnet. The difference matters here because no homogeneity, fixed unit cell or regular microscopic geometry of the interaction graph relative to the observation metric is imposed. The example has bonds that turn back at increasingly separated planes.

By a ballistic single crossover we mean that there is a position $R(t)=v t+o(t)$ in ray steps with $v>0$, a scrambled side bounded below by a constant $c>0$ and a small-signal side, with the transitions between fixed levels confined to a sublinear window. We only need these bounds in a fixed fractional neighborhood of the front. If a KPZ scaling profile holds, for fixed sufficiently small $\eta>0$ the signal is at least $c$ behind $R(t)-w(t)$ and at most $\eta$ ahead of $R(t)+w(t)$ there, with $w(t)=o(\sqrt t)$. This follows by taking two levels of the crossover, since both exponents in the question are below one half. A violation of this single-front KPZ premise by the starting front would already preclude the proposed general inference. Take contours by linear interpolation between lattice sites. Bounded changes to the positions of the crossings are immaterial.

## 1. A static arrangement on an ordinary lattice

Choose coordinates in which the first component of the specified ray is largest and positive. Write its lattice points as $(s,h(s))$, with $h(s)=\lfloor s b\rfloor$ componentwise, $|b_i|\le1$. Arbitrary nonaxial slopes, including irrational ones, are allowed. Use a single-site probe $V$, a permitted special case, and a bounded local $W$. Normalize operator norms to at most one, so the squared commutator is bounded by four.

Partition the positive first coordinate into consecutive blocks $[3a,3a+3m)$ of integer length $3m$. For $0\le k<m$ use the following bijection from old first coordinates to new columns and registers.

|old $s$|new $u$|register|
|---|---|---|
|$3a+k$|$a+k$|0|
|$3a+m+k$|$a+m-1-k$|1|
|$3a+2m+k$|$a+k$|2|

Use ordinary triples, $m=1$, for negative columns and a bounded initial region around zero. Map an old point $(s,z)$ to register $j$ at

$$
(u,\ z-h(s)+h(u)).
$$

This is an exact bijection to three spins per new site. An original unit step in the first coordinate changes $u$ by at most one, including at turns and seams, and changes each transverse coordinate by at most two. A transverse unit step stays a unit step. Consequently any finite-range Hamiltonian remains finite range with bounded interaction density and site dimension $d^3$ for original dimension $d$. No time dependence appears. The image of the initial operator remains local at the origin.

This is one connected system whenever the original interaction graph is connected. On unions of complete blocks the open finite-volume Hamiltonian is a tensor-factor permutation of the original one (take the corresponding preimage volume, or periodic transverse coordinates). All energy levels, symmetry decompositions, and spectral tests of nonintegrability agree exactly. The dynamics is conjugated, with no independent integrable sector, extra degrees of freedom or extra conservation laws inserted. We use nonintegrability in the ordinary many-body spectral sense. The permutation preserves locality in the forward direction only. An assumption requiring a uniformly local **inverse** identification of nearby probes, or homogeneous chaotic interaction geometry at all scales, would exclude this construction.

At new ray point $(u,h(u))$ the two outer registers see precisely the old ray locations $s_0=3a+k,\ s_2=3a+2m+k$ with $k=u-a$. They lie $2m$ ray steps apart. Normalized infinite-temperature traces are unchanged, first in finite volumes and then in the thermodynamic limit by locality.

## 2. A fixed probe, with no decorrelation assumption

Let $V_0,V_2$ be the same spin probe on those two registers. Use the same local probe $a_* V_0+V_2$ at every new ray site, where $a_*=\sqrt c/8$. It is Hermitian if the starting probe is. Dividing it by $1+a_*$ if desired rescales all new squared contours by the same constant. Let $C_i$ be the old squared commutators and $C'$ the new one. By the two triangle inequalities for the normalized Hilbert–Schmidt norm,

$$
|\sqrt{C_2}-a_*\sqrt{C_0}|\le\sqrt{C'}\le\sqrt{C_2}+a_*\sqrt{C_0}.
$$

Take $\eta=a_*^2 c/64$, and new contour levels $l=a_*^2 c/4$ and $H=c/4$. The original $c$ can be taken strictly below the interior value. With $0<c\le4$ the following are strict.

* If both old points are behind, $C'\ge(\sqrt c-2a_*)^2>H$.
* With register 0 behind and 2 ahead, $(a_*\sqrt c-\sqrt\eta)^2\le C'\le(2a_*+\sqrt\eta)^2$, strictly between $l$ and $H$.
* When both are ahead, $C'\le(1+a_*)^2\eta<l$.

Thus nothing about scrambling of cross terms is being assumed. Alternatively, for Hermitian starting operators the complex probe $(V_0+iV_2)/\sqrt2$ gives exactly $(C_0+C_2)/2$, because the Hilbert–Schmidt product of two anti-Hermitian commutators is real. The real-probe argument suffices.

## 3. Four choices independent of the dynamics

For offset $\theta=0,1/4,1/2,3/4$ take positive block boundaries $3a_j$, with $a_j=\lfloor(j+\theta)^2\rfloor$ for sufficiently large integer $j$ and $m=a_{j+1}-a_j$. These give four specified Hamiltonians. For every one of them, $s_i=3u+O(\sqrt u)$ for both registers. Hence the new front is ballistic at ray-step speed $v/3$. In particular outside a window $O(\sqrt t)+O(w(t))$ around $R(t)/3$ in the front region both probes are on the same side. Euclidean distance multiplies ray steps by a fixed positive factor up to bounded rounding.

At any large time, put $x=\sqrt{R(t)/3}$. Some offset has fractional part $\{x-\theta\}$ between $3/8$ and $5/8$. For that choice $j=\lfloor x-\theta\rfloor$ gives

$$
\frac{R(t)-3a_j}{3m}=\{x-\theta\}+O(1/j).
$$

In particular the front center is strictly inside the middle third by a margin of order $m\asymp\sqrt t$. For every site of the new block, register 0 is behind and register 2 is ahead by more than $w(t)$ for all large enough times. Throughout the preceding block both registers are behind and throughout the following block both are ahead. The intervening entire block therefore has signal strictly between the two fixed contours. The high and low crossings occur at its opposite ends. Their separation is $m+O(1)$.

At least one of the four **fixed** offsets does this for infinitely many integer times. Neither a smooth drift nor a specific subleading centering law is needed. This contradicts either proposed asymptotic power. In particular the conclusion is about contour positions themselves. It does not rely on assigning a fluctuating random height to deterministic unitary evolution.

## 4. Direction and interpretation

The raster shift in Section 1 gives the exact one-ray argument without any regularity in angle. There is also a version that does not tailor the transverse shift to a ray when the seed has a regular growing droplet. To make this precise, suppose the old crossing is described on an angular patch by a differentiable positive degree-one arrival time $F(s,z)$, up to a uniform $o(\sqrt t)$ error in arrival time for fixed levels. Omit both $h$ shifts, leaving the transverse coordinates unchanged. For a new ray $z=b u$ let $u_*$ satisfy $F(3u_*,bu_*)=t$. Choose an offset as above with $R=3u_*$. At the two outside registers of the selected block, $s_0-3u_*\le-(1/8-o(1))m$ and $s_2-3u_*\ge(1/8-o(1))m$. Also $|u-u_*|\le m$. Thus whenever $F_s>0$ and $|b\cdot\nabla_z F|<F_s/16$ at $(3,b)$, first-order expansion gives a strict order-$m$ margin in arrival times throughout the block. The adjacent blocks are farther away and give the same before/after bounds. These strict conditions hold on an open cone near a regular forward axis with positive arrival time. For each direction at least one offset works infinitely often, so one of the four arrangements works on a set of positive angular measure. This strengthening uses the additional regular shape assumption only here.

This does not contradict the noisy growth description in [Nahum, Vijay and Haah](https://arxiv.org/abs/1705.08975) or settle the chaotic homogeneous problem discussed in the [scrambling tutorial](https://arxiv.org/abs/2202.07060). The mechanism is purely geometric. Uniform microscopic upper bounds on propagation distance per interaction allow the two parts of one local probe to be separated by growing distances in the original interaction graph. A statement restricted to statistically homogeneous, locally well-connected media would ask a different question.

[Small checks](check_output.txt) verify the relabelling, bounds and trace identity. They are not evidence for a particular microscopic front law.
