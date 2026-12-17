# Periodic coincidence words at energy 11/2

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

## Results

I use the setup of [PC-90173, #1913](https://github.com/OpenRSI-Foundation/physics-commons/issues/1913), motivated by [Krishnaswami and Rameshan, §7 question (2)](https://arxiv.org/pdf/2606.25766v2). Assume only isolated pair events and no triple. With event labels $e_i$ put
$$
 b_i=[e_{i-1}\ne e_{i+1}].
$$
Adjacent labels differ by the [no-repeat lemma of the proposers](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2fe614c1f0059af36caa598201d97cc07961708c/rotor/grammar.md). Thus 0 means returning to the preceding label and 1 choosing the third label. Read periodic strings across the join, including multiple copies for short strings.

* **Necessary.** No occurrence of 11111, 111100, 001111 or 0011100. The first was already proved in #1913. I give a joint certificate and use both directions of time. The exclusions apply even to finite portions of nonperiodic trajectories.
* **Sufficient.** Every bi-infinite label sequence with unequal neighbors and no 111 in its bits occurs. For periodic labels a cyclic construction suffices. Also, every code whose bits repeat 1110 occurs.
* **Consequences.** All periodic inputs of lengths 1 through 6 and 8 are decided. For example, 12123 cannot repeat indefinitely, although it passes the previous tests. Exactly 354 distinct eight-letter blocks and 678 nine-letter blocks occur across trajectories. These finite counts do not assert periodic extension. The exponential growth factor per event for the language of all such trajectories lies between the tribonacci constant and $6828981/3562073$.

This is a partial result. For example the tests here leave the periodic input 1213123 undecided. No ergodicity or typical-orbit statement is made.

## 1. Charts and crossings

Use the proposers' coordinates $x=(\theta_1-\theta_2)/2$, $y=(\theta_1+\theta_2)/2-\theta_3$ and velocities $p,q$. The center-of-mass velocity is zero. Put
$$
 z=(2x,y-x,-y-x),\quad V=3-\cos(2x)-2\cos x\cos y,\qquad p^2+q^2/3+V=11/2.
$$
Labels 3,1,2 correspond respectively to a coordinate of $z$ in $2\pi\mathbb Z$. The equations are
$$
 x''=-\sin(2x)+[\sin(y-x)-\sin(y+x)]/2,\qquad
 y''=-3[\sin(y-x)+\sin(y+x)]/2.
$$
At an entry labeled 3 followed by 1, take the triangle $0<x<\pi,\ x<y<2\pi-x$. Its entry side is $x=0$ and the next side is $y=x$. Indeed the two equal rotors can be given equal lifts and simultaneous reflection of all angles can make $p>0$. The remaining angle can be lifted to arrange $0<y<2\pi$. The energy fixes
$$
 p=\sqrt{7/2+2\cos y-q^2/3}.
$$
The walls are transverse. A tangency would keep two rotors together identically by uniqueness. In fact two visits to the same lifted wall have separation at least $\pi/\sqrt3$. After relabeling and shifting lifts the wall displacement is $2x$ and solves $u''+a(t)u=0$, $a=(\sin x/x)(2\cos x+\cos y)\le3$. Integrating against $u$ between zeros and using the Dirichlet Poincaré inequality gives the assertion. For each difference $|z_i'|\le\sqrt{22}$ and $|z_i''|\le4$. These estimates also underlie the proposers' [exit calculation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2fe614c1f0059af36caa598201d97cc07961708c/rotor/exit.md).

## 2. Two exclusions from a half-section

For **all** launches above with $q\ge0$ the first events starting at time zero cannot be either 3123 or 31212.

Here is what is checked by [reject.cpp](reject.cpp). The [interval proof](numerics.md) justifies the tests over the continuum. For the first word one must stay in the hexagon $|z_i|\le2\pi$ until meeting $x=0,\ y<0$. Indeed the first two exits have $z_2=0$ and $z_3=0$ in turn. Now $z_1,z_3>0$, $-2\pi<z_2<0$, so the next 3 would have $z_1=0$. The certificate exits the hexagon without having met this opposite ray.

For the second word one must stay in
$$
 0<z_1<2\pi,\quad -4\pi<z_2<2\pi,\quad z_3>-2\pi
$$
after launch through the last event, and reach $z_3=2\pi$. Indeed after the same first two exits the next 1 requires $z_2=-2\pi$. On the far side $z_1,z_3>0$ and $z_1+z_3>2\pi$, so the final 2 must be $z_3=2\pi$. The certificate leaves the indicated corridor while keeping $z_3<2\pi$ up to and including its exit test. Each alternative is tracked until separately ruled out. The two tests need not stop at the same time.

Now center at a bit 1, with labels 2,3,1. Reverse time and interchange rotors 1 and 2. This restores the same chart with $x,p,y$ at entry unchanged and $q$ negated. Thus at least one orientation has $q\ge0$. In either orientation a tail of bits 11 immediately after the center would require 3123, and a tail 100 would require 31212. There cannot be such a tail on **both** sides. Concatenating the reversed left tail, the central 1 and the right tail gives exactly the four forbidden patterns. No phase recurrence is used.

## 3. A family realized for all time

At exit $y=x$ define $Y=x+y$, $Q=(3p+q)/2$ at the hit. There are two chart choices for the next flight, selected by the bit at the exit event:
$$
 F_1(y,q)=(Y,Q),\qquad F_0(y,q)=(2\pi-Y,-Q).
$$
For the third distinct label as next target, use new coordinates $x'=(x-y)/2,\ y'=(3x+y)/2$ near the hit. The new incoming speed is positive. The adjacent edge $y'=x'$ corresponds to $x+y=0$. For a return to the previous label take $y'=2\pi-(3x+y)/2$ instead, with the same $x'$. Now the edge $y'=x'$ corresponds to $x=\pi$. These are relabelings and isometries of the lifted system. A chart choice does not change a velocity physically. In particular, concatenation of successful flights gives one solution of the original ODE by uniqueness.

Use coordinates
$$
 y=\pi+u+s,\qquad q=1.4(u-s)-0.514.
$$
The following three closed rectangles are specified in **thousandths**.

| state | $u$ | $s$ |
|---|---:|---:|
| A | $[-130,40]$ | $[-40,157]$ |
| B | $[-200,40]$ | $[-444,-330]$ |
| C | $[-76,40]$ | $[-612,-388]$ |

In each row of the next table restrict the starting rectangle to the displayed $u$ interval, retaining its whole $s$ range. Again the endpoints are in thousandths.

| source | target | bit | restricted $u$ |
|---|---|---:|---:|
| A | A | 0 | $[-60,40]$ |
| A | B | 1 | $[-130,-10]$ |
| B | A | 0 | $[-74,40]$ |
| B | C | 1 | $[-200,-35]$ |
| C | A | 0 | $[-76,40]$ |

[cover.cpp](cover.cpp) certifies the following properties for each row.

1. On the entire restricted rectangle the launch exists and the first event is strictly inside the prescribed side.
2. The image $s$ coordinate on all four boundary edges lies strictly between the target bounds.
3. For bit 0 the left edge maps strictly to the right of the entire target in $u$ and the right edge strictly to the left. For bit 1 left maps strictly left and right strictly right.

In (2) the same holds throughout. The section map is a local diffeomorphism in the interior by transverse flow, smooth hitting time and its local inverse obtained by reversing the flow. Our chart changes are nonsingular. Thus an interior extremum of either image coordinate is impossible. The whole-domain part of (1) is essential.

To see why these checks suffice, prescribe a cyclic path of rows. Take the product of the restricted source rectangles, indexed cyclically. Write $(U_i,S_i)=F_{b}(u_i,s_i)$ in these coordinates for the row $i$ with bit $b$. Define a continuous self-map of this product. The new $s_{i+1}$ is $S_i$, while the new $u_i$ is
$$
 \operatorname{clip}_{[l_i,r_i]}\big(u_i+(-1)^b(U_i-u_{i+1})\big)
$$
using the restricted interval for $i$. By (2) and (3) the map is well defined and at a fixed point no $u_i$ can equal an endpoint, since on each face the correction points strictly inward. Brouwer gives a fixed point. The clipping there is inactive, so $U_i=u_{i+1}$ and $S_i=s_{i+1}$. This realizes the prescribed flights.

The graph counts consecutive ones since the last zero. Every periodic binary input avoiding 111 is thus a cycle, with an edge for each bit. A given periodic label word supplies those bits and the first two labels. Relabeling the initial chart matches that ordered pair, and the prescribed bits give all remaining labels in both directions. For a nonperiodic admissible sequence, approximate its central blocks by periodic bit sequences with zeros at the join, or take longer and longer finite paths closed via A. Compactness and a diagonal subsequence give an exact orbit of the charts. Flight times on the five compact source strips are continuous and strictly positive, hence uniformly bounded below. The resulting physical trajectory extends in both directions with no extra events.

## 4. The 1110 cycle

Let $L(y,q)=(Y,-Q)$ reverse a successful arc using its common vertex. Then $L^2=I$ on these arcs by time reversal. Write $T_1(y,q)=(y,-q)$ and $T_0(y,q)=(2\pi-y,q)$, so $F_b=T_b L$.

Start at $z_0=(y,0)$ for $2.40\le y\le2.42$ in section coordinates. [extra.cpp](extra.cpp) certifies that both steps to $z_1=F_1z_0$, $z_2=F_0z_1$ are valid throughout. The first coordinate of $z_2$ minus $\pi$ is positive at the left endpoint and negative at the right. At an intermediate zero, $T_0z_2=z_2$ while $T_1z_0=z_0$. Hence $z_2=Lz_1$, $F_1z_2=T_1z_1=Lz_0$ and $F_1Lz_0=z_0$. The last two flights are reversals of valid arcs. This is the claimed cycle 1011, a rotation of 1110.

## 5. Counts and growth

For an ordered block of length $n\ge2$, every bit string of length $n-2$ specifies exactly six label strings once an ordered pair of distinct initial labels is chosen. The exclusions leave 59 and 113 bit strings at $n=8,9$. All those without 111 extend by zeros and occur by Section 3. Up to reversal the remainder has 8 and 17 representatives. [finite.cpp](finite.cpp) checks the corresponding [seeds](seeds.txt) by enclosing every step forward and backward, and [words.py](words.py) compares the actual bit sets. Each strict witness persists on an open set of the energy shell by continuous dependence and transversality. The compact regular reduced energy shell has a smooth invariant measure with full support. The states ever at triple coincidence are null, since flowing a circle of velocities over each vertex for bounded times gives at most a two-dimensional image in a three-dimensional shell. Use a countable union over time bounds. Persistent pair coincidences are likewise null. Almost every point of a small witness tube returns to it in both time directions by recurrence, so the block occurs with infinitely many isolated pair events in both directions.

For **periodic input** the same script enumerates all $3^n$ ordered words, allowing imprimitive periods, and tests across all joins. Here are the counts before quotienting by cyclic shift.

| length | realized | excluded | undecided |
|---:|---:|---:|---:|
|1|0|3|0|
|2|6|3|0|
|3|0|27|0|
|4|18|63|0|
|5|0|243|0|
|6|60|669|0|
|7|42|2103|42|
|8|210|6351|0|
|9|180|19395|108|

For all finite occurring blocks the growth factor exists by submultiplicativity. Binary strings avoiding 111 have the tribonacci recurrence by final run length and all occur. For an upper bound take the adjacency matrix $M$ of the allowed six-bit suffixes, shifting by one bit and rejecting any of the four forbidden patterns. The script uses $v=M^{24}\mathbf1>0$ and checks $\max_i(Mv)_i/v_i=6828981/3562073<1.91714$ by integer arithmetic. Iteration bounds the number of extensions, giving the claimed growth bound. Its logarithm concerns symbolic language per event, without any claim on entropy per unit time.
