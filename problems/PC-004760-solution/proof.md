# A rectangular guided-wave mirror imager with protected reverse ports

## Result and specification

There is a construction. Use a spatially sampled, single-wavelength imager. Fix the two technologies to the **same** guided transport standard described below. Even with all the access paths present, the ratio of the necessary reciprocal thickness to the achieved nonreciprocal thickness can be made as close to two as desired. The two designs for each comparison have identical rectangular footprints, identical pixel coordinates and the same optical frequency. In the proof of the reciprocal lower bound I even allow the reciprocal designer to use every transport cell across the entire width.

Here is the optical task. At e.g. vacuum wavelength $`1.55\,\mu\mathrm m`$, place a row of $`2N`$ matched, orthogonal single-mode inputs $`A`$ on the top and a row of $`2N`$ resolved single-mode output pixels $`B`$ immediately under the same lateral coordinates on the bottom. The row has a left and right half. Image with unit magnification and inversion across the central plane. Thus $`P`$ interchanges pixels at opposite signed positions, including the reversal of spatial order. For the power-normalized amplitude matrix require


```math
\|S_{BA}-P\|_2\le 0.01
```


in spectral norm for arbitrary coherent superpositions, with a common phase removed. Require at least $`98\%`$ throughput and at least $`99.9\%`$ normalized coherent fidelity. Indeed for a unit input, the norm of the projection of the output onto the ideal image is at least $`0.99`$ and the norm orthogonal to the ideal image is at most $`0.01`$. The squared overlap after normalization is at least $`1-(0.01/0.99)^2`$. The same inequalities apply, in particular, to the point image of every input. Each site also has a bottom auxiliary port $`D`$ on a separate lead next to the image pixel, idle on illumination. All terminals have both incident and outgoing waves. The targets allow the reverse response to differ.

Engineering model. Use lossless, matched guided-wave network optics at the design frequency. Each transport cell of side $`d`$ supports a straight or turned single spatial channel with one polarization mode, bidirectional, with no inter-guide coupling. There is at most one such through channel per $`d`$ by $`d`$ square across the central section. Equivalently fix a central guide backplane with one available rail per square. No exterior wire, side return, free-space path, uncounted polarization, near-field bus, other frequency, gain or time multiplexing crosses around this section. At the ends allow finite volume components, including local two-polarization optics. The same pitch, steering rules, port masks and backplane apply to both circuits. The pitch allows matched elbows and cladding, and the dimensions below are mechanical outer dimensions in units of this pitch. The wavelength is fixed throughout. Phase trims can be included in the terminal packages. Pixel leads extend to the two faces. The specified modes and pixels are ports at these faces, so no depth for imaging to or from additional external planes is presumed.

This is an existence result with explicit component specifications, in the channel model of the question. It does not give a material-independent Maxwell thickness bound or a fabricated device. In particular, the comparison will remain valid for arbitrarily large **fixed finite** terminal packages relative to a guide pitch. Lateral area and lossless path length matter to the practicality of this example.

![Crossing and folded access geometry](layout.svg)

## Why the reciprocal device needs twice the crossing rank

Cut between the two halves. The rank from external incident channels on the left to external outgoing channels on the right is bounded by the number of independent right-going waves at the cut. For instance solve the complete linear scattering problem, record the right-going amplitudes there, then solve just the right part driven by them with no exterior excitation on the right. Multiple traversals change the first map but leave this factorization intact. A decoupled trapped mode cannot add an external response. Equivalently use the passive limiting solution or the rank bound for a network with vanishing positive loss, then take a limit. The same argument applies in reverse.

The block $`A_L\to B_R`$ already has least singular value at least $`s=0.99`$, hence rank $`N`$. Likewise $`A_R\to B_L`$. For reciprocal optics use the time-reversal paired port bases, so that $`S=S^T`$. In the larger left-to-right block use columns $`(A_L,B_L)`$ and rows $`(B_R,A_R)`$. Its diagonal blocks are the first image transfer and the **transpose of the other**. Both have least singular value at least $`s`$. The two off-diagonal blocks each have norm at most $`\sqrt{1-s^2}`$ by passivity applied to those two groups of columns. The off-diagonal matrix itself has norm at most the same number. Thus the least singular value of this $`2N`$ square is at least


```math
s-\sqrt{1-s^2}>0.
```


This prevents a false rank addition if the unused subblocks are nonzero. It also allows arbitrarily many other ports or absorption in the reciprocal comparison. The same bound holds from right to left. No passive reciprocal realization can use fewer than $`2N`$ guide modes per direction here. For nonreciprocal optics the lower bound is $`N`$ per direction. Balanced lateral traffic is important. In particular a strictly one-way image block by itself would already require every forward rank it has.

## An optical realization of the terminal

For each mirror pair take a single lateral guide and denote its local end by $`X`$ on each side. Build the same four-port on either side with local action


```math
A\mapsto X,\quad X\mapsto B,\quad B\mapsto D,\quad D\mapsto -A.
```


One implementation uses two reciprocal polarization mode combiners, a static Faraday rotation and a reciprocal rotation. On the first side combine the two scalar channels $`(A,B)`$ as the two linear polarizations of one local path. At the other end use order $`(X,D)`$. In fixed transverse axes let $`R(\alpha)`$ be the real two by two rotation. Take the Faraday section to have Jones matrix $`F=R(\pi/4)`$ each way and the reciprocal section to have $`U=R(-\pi/4)`$ forward and $`U^T`$ in reverse, with overall propagation phases trimmed. Their forward matrix is $`UF=I`$, the reverse one is $`FU^T=R(\pi/2)`$. These are lossless couplers between equal dimensional spaces. The dual-polarization segment lies entirely inside the local box. Only a single scalar channel $`X`$ leaves it laterally. Polarization mode combiners here mean the unitary change between two scalar guide modes and two polarization modes. If made using splitters with additional unused modes, these are isolated orthogonal local channels and can be closed locally by mirrors. No hidden dump is used. Permanent static bias, any polarization handling, local elbows, shielding and phase pads all belong to the finite package.

For background, [Conradi et al.](https://ict-3peat.eu/images/J02_PW2020_Circulator_Conradi.pdf) describe an experimental four-port optical implementation with polarization splitters, Faraday rotators and wave plates. The simpler one-polarization-per-port specification and ideal matrices here are analytical design assumptions. No measured insertion loss or tolerances are attributed to that experiment.

Connect the $`X`$ ports by a through guide of unit complex transmission after trimming. The complete external action on the pair is

```math
A_L\to B_R,\quad A_R\to B_L,\qquad
 B_\sigma\to D_\sigma,\quad D_\sigma\to -A_\sigma\quad(\sigma=L,R).
```

It is a signed permutation on six modes. For example a source at the right image pixel now illuminates its own auxiliary, and the emitting partner of the left input is supplied locally from its auxiliary. All six singular values are one. There is no net unbalanced flow across the cut, even when the two images are illuminated at once. Closing the auxiliary by dissipation is unnecessary.

For the reciprocal reference take two independent guides per pair. At the left end connect $`A`$ and $`B`$ to guide 0 and 1 respectively by reciprocal bends. At the right end interchange the assignment. Reflect $`D`$ back to itself. This makes two bidirectional imaging pairs and two local reflections. The reference too is unitary on the same six exterior channels. Differences in guide length are immaterial at one frequency. A reciprocal phase pad on each input cancels its forward phase and preserves reciprocity in the reference. Auxiliary output phases can be arbitrary.

## Paying for the fanout in a full rectangle

A drawing with $`N`$ overlapping vertical stems could use up the entire saving. Here are disjoint routes. Use integer cell coordinates with $`z`$ increasing downward. The plane of the cut is centered in a straight guide slice. Use $`x`$ for **distance** in cells on either side of it. Reflect the routing about that slice. Set


```math
g\ge5,\quad h\ge1,\quad m\ge1,\quad W=m+g,\quad
 N=mW,\qquad t=1\ \text{(circulating)},\quad t=2\ \text{(reciprocal)} .
```


All these counts are integers. Reserve $`0\le y<W`$ and $`0\le z<H_t=tW+2h`$. The two constants $`g,h`$ are chosen once to house the larger terminal, including lead attachment and turns. A terminal at $`(X,z_0)`$ has the entire box

```math
[X-h,X+h]\times[0,g-2]\times[z_0-h,z_0+h].
```

Its size is $`(2h+1)(g-1)(2h+1)`$ cells. It takes one or two matched side feeds at $`(X,g-2,z_0+u)`$ with $`0\le u<t`$. The top stem $`A`$ and bottom stem $`B`$ are at $`(x,y)=(X,2)`$, and the bottom auxiliary $`D`$ at $`(X+1,2)`$, from the corresponding box face to the package face. One can enlarge $`h,g`$ to assemble the two combiners, rotators and three vertical leads with their bends. For example orient the central local dual path along $`y`$, with the $`A,B`$ combiner facing the top and bottom stems and the $`X,D`$ combiner facing the side and offset bottom stem. Inside-box ports may use short matched bends, including a lateral offset to separate the auxiliary. Neither the number of ports nor the local network grows with $`m`$. For any fixed realization with finite clearance requirements, translation and a finite rerouting to this port mask suffice. The terminal is a packaged component with this port mask in the construction, just as a matched elbow is a transport component.

**Assignments.** Index sites on each side by $`0\le a<m`$, $`0\le k<W`$. Write

```math
p=2h+3,\quad b=2+2gm,\quad
 X=b+h+p(aW+k),\quad z_0=h+tk,\quad
 x_{\max}=b+p(N-1)+2h.
```


The footprint of either circuit is the full $`(2x_{\max}+1)d`$ by $`Wd`$ rectangle. Pixel positions do not depend on $`t`$. Even the face locations in the two lateral coordinates agree. The total thickness is $`H_t d`$. No vertical stack of terminal heights is added per guide.

**Rearrange the cross section.** At the cut use every column $`0\le y<W`$ in each of the $`tm`$ rows

```math
z=h+t(g+j)+u,\qquad 0\le j<m,\quad 0\le u<t.
```


Columns $`y\ge g`$ go straight out. In each column $`i<g`$, assign the rail $`(j,u)`$ a private turning station

```math
X'=1+2(im+j)+u<b .
```

Run straight to it. At fixed $`x=X'`$ turn up to $`z=h+ti+u`$ in the same column, then move laterally to $`y=g+m-1-j`$ at this new height and continue along $`x`$. This frees the first $`g`$ columns completely. The vacated columns have been moved into $`tg`$ spare rows and fill those rows over the remaining $`m`$ columns.

For disjointness, within each input column the shallower starts turn up first. There is no remaining straight rail above the start in that column at its station. All earlier relocated rails traveling along $`x`$ have $`y\ge g`$. In a given spare row, farther lateral targets are served before nearer ones, so the lateral segment cannot hit an earlier outgoing rail. The stations themselves are distinct. None of these segments enters the bulky terminals.

**Connect the sites.** Beyond the turning stations there is one rail at $`(y,z)=(g+a,h+tk+u)`$ for each triple $`(a,k,u)`$. A relocated rail has $`k=i`$, $`a=m-1-j`$. An unrelocated rail has $`k=g+j`$, $`a=y-g`$. At its assigned $`x=X`$ turn toward decreasing $`y`$ until reaching $`y=g-1`$, adjacent to the side port. The columns nearer to the terminal strip have already terminated at smaller $`x`$. Any co-station rails differ in height, and all remaining rails in that column have different heights too. All the routing up to the port lies in $`y\ge g-1`$. Stems and boxes are confined to $`y\le g-2`$, with disjoint longitudinal intervals for different sites. The allowance $`h`$ bounds their vertical extent above and below the rail bundle even at its two edges. Reflecting the routes makes each guide join precisely the mirror partners. The order of the two reciprocal connections is swapped inside the far terminal.

## Absolute comparison for the chosen standard

Even with ideal zero-height auxiliary equipment the reciprocal channel bound demands thickness at least $`2md`$, since there are only $`W`$ rail slots per pitch of height. For the nonreciprocal design the analogous lower bound is $`md`$. Our upper bounds including terminals are

```math
T_\mathrm{nr}=(m+g+2h)d,\qquad
 T_\mathrm{ref}=(2m+2g+2h)d.
```

For $`m>g+2h`$ even the **minimum** possible reciprocal thickness exceeds $`T_\mathrm{nr}`$. The squeeze between $`2m/(m+g+2h)`$ and $`(2m+2g+2h)/(m+g+2h)`$ puts the improvement relative to the best reciprocal device asymptotically at two. With arbitrary extra constant face caps one adds their actual thickness and increases $`m`$ accordingly. No comparison changes the footprint between designs. Taking larger examples to approach the limit does increase the common footprint.

For instance, take $`g=7,h=3`$ with packages qualified for the indicated $`7`$ by $`6`$ by $`7`$ boxes. Choose $`m=64`$. This is a fixed $`83583d`$ by $`71d`$ footprint and 9,088 pixels. There are 4,544 versus 9,088 required lateral channels in **each** direction. Complete thicknesses are $`77d`$ and $`148d`$ with a reciprocal lower bound of $`128d`$. For $`m=256`$ they are $`269d`$ and $`532d`$. These numbers exhibit the lateral-area cost explicitly. They do not assign optical performance to any commercial pitch.

## Tolerances with reflections included

All couplings above attain the target exactly in the ideal model. A sufficient component budget helps distinguish the channel argument from a loss budget. Group the access leads and terminals as a contractive scatterer

```math
\binom{b_{\rm ext}}{b_{\rm link}}=
 \begin{pmatrix}U&R\\ V&W'\end{pmatrix}
 \binom{a_{\rm ext}}{a_{\rm link}},\qquad a_{\rm link}=Q b_{\rm link}.
```

Here $`Q`$ includes the entire network of through guides, with its elbows and phases. Both ideal designs have $`W'_0=0`$. Reference planes may be rephased so the ideal transmission phases are included in the block specifications. Require a spectral norm error of at most $`\epsilon`$ on the joint terminal matrix and at most $`\epsilon`$ on the link matrix, both remaining contractive. For disjoint pairs this is a bound on the worst pair. Including all bounces, the external scattering matrix is

```math
U+RQ(I-W'Q)^{-1}V .
```

Its difference from the ideal is bounded by $`4\epsilon+\epsilon/(1-\epsilon)`$, by telescoping $`U+RQV`$ and then bounding the geometric tail. At $`\epsilon=1/600`$ this is below $`0.00834`$. The estimate applies to image errors and leakage into unintended reverse paths alike. For nonideal absorption, loss ports must of course be included to recover a unitary dilation. Exact lossless operation is already exhibited. The budget is sufficient and stringent, especially over long paths. Fixed nonzero loss per unit length is not compatible with sending $`m`$ to infinity at fixed throughput. The limiting statement concerns lossless transport with the given component standard.

## Checks and interpretation

Run `python3 -IB check.py` with NumPy. The program constructs the Jones and scattering matrices, joins the ports including feedback, tests 128 perturbed networks of each kind and verifies both crossing ranks. The voxel checker marks every cell along every half-path including the turns, the full terminal solids and lead columns, flagging any cell reuse or missing port. It tests 36 layouts, including minimum clearance cases. Larger dimensions in the table are formula evaluations. The construction for arbitrary size follows from the ordering proof. Run `python3 -IB figure.py` to regenerate the schematic.

The question in [Miller, supplementary note on non-reciprocal systems, p. 15 of the arXiv PDF](https://arxiv.org/pdf/2209.03552#page=15) motivates separating the backward channels. The extra work here is the robust two-sided rank bound, a unitary optical routing with the missing partners identified, and a full-width rearrangement whose additional thickness stays bounded at fixed component size. Neither the rank bound nor the example says that an arbitrary continuous, high-NA free-space camera can be halved in thickness. A different admissible spectrum of through channels would require its own transverse capacity estimate.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
