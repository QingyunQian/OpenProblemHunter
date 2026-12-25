# What reverses the expansion in the directional-area prescription?

The relevant effect is **mixed signs of the cosines, with matter-driven changes of the directional momenta**. In the large-volume episodes the third triad area can be shrinking while the first two are growing. Its negative rate overtakes their sum. A large value of the third sine is unnecessary. In fact the contribution proportional to that sine, when terms are grouped by sine instead of by triad rate, is *positive* at the maxima below. There is a sharp difference from a massless scalar.

I use precisely the prescription in the question. For the initial values in [the source](https://arxiv.org/abs/2311.08465), Figs. 12–15, I find repeated volume maxima for radiation, but only **one** post-bounce maximum for the displayed dust data. The explicitly specified dust variant has six maxima through $`t=500`$. In [the long-time proof](winding.md) I connect the examples to two forward-invariant regimes with a finite interval certificate. Radiation and the dust variant have infinitely many maxima with relative losses asymptotic to $`4/[3(1-w)(2\pi n)^4]`$ at turn $`n`$. The displayed dust data have just one. Extrema of directional scale factors or shear need not be extrema of volume.

![Signed expansion, volume and long-time check](recollapse.svg)

The top panels resolve the first radiation maximum and minimum. Below, symbols are from quadrature between extrema. Lines use the correction in [Eq. (5)](winding.md#3-resolution-within-one-turn) with the state at the center of the turn. Regenerate with `python3 -IB plot.py`.

## Equations on the constraint surface

Write $`\lambda=\sqrt\Delta`$ and use positive triads, with the torus coordinates absorbed into them. Define

```math
P_i=p_i^{3/2},\quad b_i=\lambda c_i/\sqrt{p_i},\quad
 K_i=P_i\sin b_i,\quad C_i=\cos b_i,\quad
 V=(P_1P_2P_3)^{1/3},\quad S_i=K_j+K_k,\quad \{i,j,k\}=\{1,2,3\}.
```

For $`\rho=\rho_0(V_0/V)^{1+w}`$ put

```math
Q=8\pi G\gamma^2\lambda^2\rho V^2,\qquad
 D=\frac{1-w}{3}Q,\quad
 \kappa=\frac{3}{2\gamma\lambda},\quad \frac{d\tau}{dt}=\frac{\kappa}{V}>0 .
```

Here $`t`$ is proper time and primes below mean $`d/d\tau`$. The proper-time Hamiltonian is $`(Q-\sum_{i<j}K_iK_j)/(8\pi G\gamma^2\lambda^2 V)`$ from (3.3). Since $`\{b_i,P_j\}=12\pi G\gamma\lambda\,\delta_{ij}`$ and $`P_i\partial_{P_i}Q=D`$, Hamilton's equations on the zero constraint are

```math
\sum_{i<j}K_i K_j=Q,\qquad
 (\log P_i)'=C_i S_i,\qquad b_i'=(D-K_i S_i)/P_i,\qquad K_i'=D C_i .
```

These incorporate the $`p_i`$ dependence of the polymerization scale. In particular $`K_i`$ is not generally conserved, even for pressureless matter.

Define

```math
R=\sum_i C_i S_i,\qquad \Theta=\dot V/V=\frac{\kappa}{3V}R.
```

For positive density none of the $`S_i`$ can vanish, since then $`Q=-K_j^2\le0`$. They all have the same sign: $`(\sum K_i)^2=\sum K_i^2+2Q`$ implies $`|\sum K_i|>|K_i|`$ for each $`i`$. In the initial small-angle contracting regime all $`S_i<0`$ and these signs are fixed. Thus once **all** $`C_i`$ are negative the instantaneous expansion is positive. Recollapse requires a competing positive cosine, or a degenerate simultaneous zero. In the examples the zeros are simple.

## What determines the direction of the crossing?

The exact slope test, with $`s_i=\sin b_i`$, is

```math
\begin{aligned}
 R'&=G_0+J+T,\\
 G_0&=\sum_i s_i^2 S_i^2,\qquad
 J=-D\sum_i s_i S_i/P_i,\qquad
 T=2D(C_1C_2+C_2C_3+C_3C_1).
 \end{aligned}
```

Indeed $`C_i'=s_i^2 S_i-Ds_i/P_i`$ and $`S_i'=D(C_j+C_k)`$. At a zero of $`R`$, $`\dot\Theta=\kappa^2 R'/(3V^2)`$. A maximum requires negative slope for a transverse crossing. The nonnegative $`G_0`$ alone cannot give this. The two terms proportional to $`D`$ can. The term $`J`$ comes from the angle drift, $`T`$ from the changing $`K_i`$ in the rates.

For example when $`K_1=-A,K_2=-B`$ with $`A,B>0`$, $`K_3=Z`$ and $`C_1,C_2`$ close to $`-1`$, the exact identity

```math
R=(A+B)(1-C_3)-2Z
 -(B-Z)(1+C_1)-(A-Z)(1+C_2)
```

is useful. Away from the positive peak of $`C_3`$ the first term favors expansion. Near $`C_3=1`$, the first term becomes small and $`Z'=DC_3`$ is positive. The term $`-2Z`$ is falling even as the other two momenta become more negative. At the idealized signs $`(-1,-1,+1)`$ one has $`T=-2D`$. The small offsets in the cosines matter for the exact instant of crossing. Afterward $`C_3`$ can fall again and the volume resumes growth. Because $`b_3'=(D+(A+B)Z)/P_3`$, a small third area can give fast angle variation even at very large $`V`$. In the winding examples it repeatedly returns to the positive-cosine sector. At $`b_3=3\pi/2\bmod 2\pi`$ a forward crossing requires $`D>(A+B)P_3`$ for nonzero speed, a useful check on the competition. Large total volume alone imposes no such condition in either direction.

There are two distinct ways of attributing the terms:

```math
R=\underbrace{\sum_i C_i S_i}_{\text{by triad log rate}}
 =\underbrace{\sum_i K_i(C_j+C_k)}_{\text{by sine factor}}.
```

The negative term $`C_3 S_3`$ in the first sum is essential in the observed late crossings. Reversing just the sign of that cosine at fixed $`K`$ preserves the constraint and changes $`R=0`$ to $`-2C_3 S_3>0`$. This is a comparison of instantaneous branches, not a replacement trajectory. In contrast, $`K_3(C_1+C_2)>0`$ at each maximum measured below. The third sine can be very small. The dynamics of that direction, its branch relative to the others, and the matter source in $`R'`$ give a more specific mechanism than the size of a holonomy correction.

## Direct tests, with the normalization of the published examples

In Planck units use $`G=1,\gamma=0.2375,\lambda^2=4\sqrt3\pi\gamma`$, $`(p_1,p_2,p_3)=(1000,2000,3000)`$ and $`c_1=c_2=-0.03`$. Set $`\rho_0=10^{-6}`$ at the starting volume $`V_0=\sqrt{p_1p_2p_3}`$. Take $`K_3=(Q_0-K_1K_2)/(K_1+K_2)`$ and the small principal initial $`b_3=\arcsin(K_3/P_3)`$. The initial $`K`$ is approximately $`(-68.2084,-136.4169,-169.4063)`$. All initial $`|b_i|<0.003`$.

Here are **all detected maxima** up to $`t=800`$ with these data. The fractional drop is $`1-V_{\rm next\ min}/V_{\rm max}`$. The three signed terms are in the common normalization $`R`$.

| matter | $`t_{\rm max}`$ | $`V_{\rm max}`$ | $`C_1 S_1`$ | $`C_2 S_2`$ | $`C_3 S_3`$ | $`R'`$ | fractional drop |
|---|---:|---:|---:|---:|---:|---:|---:|
| dust |321.2128|6652|73.534|49.889|−123.424|−2482|0.01137|
| radiation |222.3897|3731|85.911|67.632|−153.543|−3149|3.22e−5|
| radiation |323.4865|23545|150.345|132.207|−282.552|−8949|4.77e−6|
| radiation |427.4082|54663|195.973|177.841|−373.814|−15544|1.85e−6|
| radiation |549.5257|101326|238.573|220.442|−459.015|−23405|8.84e−7|
| radiation |691.2702|166588|279.882|261.751|−541.633|−32579|4.78e−7|

Radiation gives lifted $`b_3`$ approximately $`-0.01268,6.28266,12.56626,18.84952,25.13273`$ at these maxima. They occur **near** even multiples of $`\pi`$. At the first, $`(G_0,J,T)=(20.37,-583.08,-2586.63)`$. At the last these are $`(0.084,-19.53,-32559.78)`$ and the term grouped by the third sine is only $`+0.000161`$. The dust maximum has $`b_3=-0.01795`$, $`(G_0,J,T)=(153.69,-119.18,-2516.60)`$ and third sine contribution $`+1.429`$. The sign of $`R'`$ is well separated from zero even though some drops are very small.

For a **repeated dust** example change only $`\rho_0`$ to $`8.5\,10^{-7}`$ and recompute the constrained $`c_3`$. Up to $`t=500`$ the six maxima occur at $`249.9878,354.9093,387.8755,419.3444,450.2224,480.7975`$. The first has two contracting terms, $`(50.636,-24.972,-25.664)`$. The other five have the single contracting term in direction three. The respective fractional drops range from $`0.429`$ at the first to $`5.46\,10^{-7}`$ at the last. The full decomposition for each event is in [output.txt](output.txt). This variation illustrates the initial-data dependence and is separate from the source run.

## A sufficient no-return condition for the source dust run

For dust put $`U_i=-K_i`$ and $`d_i=-C_i`$. Suppose that all $`U_i>0`$, $`\min U_i>\max U_i/4`$ and $`\min d_i>1/4`$. Then these inequalities persist. In fact $`U_i'=D d_i`$, and

```math
(\log(U_i/P_i))'=d_i(D/U_i-U_j-U_k).
```

Here $`D=Q/3`$, so $`D<U_i(U_j+U_k)`$ follows from $`U_i>U_jU_k/[2(U_j+U_k)]`$, ensured by the ratio bound. Consequently $`|\sin b_i|=U_i/P_i`$ decreases and $`d_i`$ cannot decrease. The derivative of each $`U_i-U_j/4`$ is $`D(d_i-d_j/4)>0`$. This closes the invariant-region argument and $`R>0`$ thereafter. At $`t=800`$ the computed $`U`$ is $`(302.29,323.79,218.12)`$ and $`d`$ is about $`(1,0.99976,0.99348)`$. The margins are large. Thus the continuation of this state stays expanding. The [interval check](winding.md#4-validated-connection-with-the-initial-data) already puts the exact state within that region by $`t=629`$.

## Massless scalar and checks

With $`w=1`$, $`D=0`$ exactly. All $`K_i,S_i`$ are constant and $`R'=G_0>0`$ at finite regular times with $`Q>0`$. Indeed at least one sine and all $`S_i`$ are nonzero. There can be no expanding-to-contracting crossing. This conclusion needs no assumption that every triad has simultaneously returned to a classical regime. The matched scalar run has a single minimum at $`t=112.1258`$.

For numerical stability I evolved $`K_i,Y_i=P_i\cos b_i`$ with $`Y_i'=P_i S_i-DK_i/P_i`$ and recovered $`P_i`$ by a hypotenuse. An independent chart evolves unwrapped $`b_i`$ and $`\log P_i`$. [check.py](check.py) brackets sign changes of $`R`$ with adaptive DOP853, checks the analytic slopes and the Hamiltonian constraint, and repeats with different maximum steps and the second chart. The primary maximum time step is 0.045. All three integrations agree on event counts, with times within $`5\,10^{-4}`$ and relative extremal volumes within $`2\,10^{-6}`$. The primary relative constraint residual stays below $`10^{-9}`$ at the integration nodes. The sign changes, slopes and separately resolved extrema are the diagnostics for shallow episodes. These finite-time integrations are numerical. The same command also runs [certify.py](certify.py) for validated entry and [continue_angle.py](continue_angle.py) for an independent check of the late-time formula. Their direct outputs are in [certification.txt](certification.txt) and [continuation.txt](continuation.txt), respectively. The proof of indefinite recollapse under an explicit sufficient condition is in [winding.md](winding.md).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
