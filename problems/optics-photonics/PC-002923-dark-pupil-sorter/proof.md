# A lossy two-plane pupil sorter with a uniform minimax advantage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result and statistical experiment

Take angular units $\lambda/D$, a clear circular aperture, fixed equally bright mutually incoherent point sources, and independent photon arrivals (Poisson, with known mean budget). Fix in advance

$$
 N=10^{11},\qquad [a,b]=[0.0005,0.001],\qquad w=b-a .
$$

The centroid $c$ and even the orientation of the separation vector $d$ are unknown. Write $s=|d|$. Use scalar paraxial propagation, a sufficiently wide image plane (the ideal unvignetted model), and ideal phase profiles with the calibration envelope specified below. The construction gives

$$
  \sup_{s,c,d:\,s\in[a,b],\,|d|=s}
      E[(\widehat s-s)^2]
  \ \le\ 5.044\,10^{-10}
  \ <\ 9.183\,10^{-10}
  \ \le\ \inf_{\widehat s_{\rm DI}}\sup_{s\in[a,b]}
              E[(\widehat s_{\rm DI}-s)^2].
$$

The left bound holds for every permitted calibration offset. As a constant upper confidence limit on the worst-case risk it has coverage one in this experiment. It uses no estimated test-set means, grid interpolation or fitted bias correction. The right side gives direct imaging the centroid, orientation and the same interval. This is an analytical construction. Realizing the tolerances on a bench is a separate task.

## A two-plane mode sorter

Use pupil coordinates $u$ of unit radius. A source at angle $x$ gives the normalized field $\pi^{-1/2}\exp(i\pi u\cdot x)$ on the disk. Spend the first quarter of the acquisition time on direct imaging with detection efficiency 0.8. Use the coordinate medians of detected positions to estimate $c$. For each of the two Cartesian axes $j$, spend $3/8$ of the total time on the following sorter. A tilt applied in the pupil removes the estimated centroid. Let $e$ denote the residual centroid, including registration error.

1. In the tilt plane add a phase step, multiplying the field by $i$ on $u_j<0$ and by 1 elsewhere.
2. In the Fourier plane of a 4f relay apply the phase-only mask
   $G(k)=\exp[i\theta\,\operatorname{sgn}(\cos k_j)]$, with $\tan\theta=\pi/2$. Here $k$ is dual to $u$ in the convention $\exp(-ik\cdot u)$. Thin-lens quadratic phases and free-space intervals implement the two Fourier transforms. Undo the known output inversion by relabeling the detector.
3. Count photons in the overlap lens $L_j=\{u:|u|<1,\ |u-\mathbf e_j|<1\}$ in the output pupil, with $\mathbf e_j$ the unit vector of axis $j$. Discard all other outputs.

Indeed $G=\cos\theta+i\sin\theta\,\operatorname{sgn}(\cos k_j)$. Its zero-order and first-order Fourier coefficients are $h=\cos\theta$ and $ih$, since the coefficients of the square wave at $\pm1$ are $2/\pi$. Each order produces a pupil translated by an integer. Almost everywhere on $L_j$ only orders 0 and 1 can contribute. The two input points have opposite signs of $u_j$. The output on $L_j$ is exactly $h[f(u)-f(u-\mathbf e_j)]$ for the tilt-corrected input $f$. The reflected lens gives the sum up to a common phase. Thus every symmetric/antisymmetric pair of functions on the two lenses is sorted to distinct ports, with probability $2h^2$ in the intended port for a normalized paired mode. Higher orders and all unpaired area are already charged as losses in what follows.

Let $A=|L_j|/\pi=2/3-\sqrt3/(2\pi)$ by circular segment area. Conditional on $e$, the two source intensities add. The probability per incident photon in stage $j$ of detection at the difference port is

$$
 p_j=2\eta A h^2[1-\cos(\pi e_j)\cos(\pi d_j/2)],
 \quad \eta=0.75\cdot0.80 .
$$

Here 0.75 accounts for relay and mask insertion loss before diffraction-order selection, 0.80 for the detector. This formula follows by squaring the difference of the two plane-wave values, which have relative phase $\pi(e_j\pm d_j/2)$. It automatically accounts for photons outside both overlap regions and avoids a high-throughput assumption about an abstract ideal mode projection.

## Fixed rule and calibration

Let $Y$ be the sum of both difference-port counts. Define
$\alpha=(3N/8)2\eta A h^2\pi^2/8$ and $T_j=8[1-\cos(\pi e_j)\cos(\pi d_j/2)]/\pi^2$.
Allow a relative calibration factor $1+\delta_j$ on each channel with $|\delta_j|\le0.005$, and a registration offset per coordinate of magnitude at most $2\cdot10^{-5}$ in the chosen angular units. The combined independent Poisson background has mean $D_0+\Delta$, $D_0=1500$, $|\Delta|\le20$. Thus conditional on the first stage,

$$
 Y\sim {\rm Poisson}\left(\alpha\sum_j(1+\delta_j)T_j+D_0+\Delta\right).
$$

This is a set of engineering specifications, including their allowed bias. It includes the exact masks and positive losses. Arbitrary wavefront errors or extra light outside this response envelope are not covered.

If the first stage returns fewer than $n=0.16N$ photons, report the midpoint. Otherwise use

$$
        Z=(Y-D_0)/\alpha,\qquad
        \widehat s=\sqrt{\operatorname{clip}_{[a^2,b^2]} Z}.
$$

The count threshold, background subtraction, calibration, source orientation handling and interval are fixed without any test separations. All first-stage photons including those lost or discarded count toward $N$.

## Centroid control without assuming a finite Airy variance

The normalized coherent Airy amplitude is $f(x)=(2\sqrt\pi)^{-1}\int_{|u|\le1}e^{i\pi u\cdot x}\,du$. From the cosine lower bound and $E u_j^2=1/4$ in a uniform disk,
$f(x)\ge\sqrt\pi(1-\pi^2|x|^2/8)/2$. In either coordinate within 0.05 of the true centroid, integrate intensity over a strip of width 1 in the other coordinate centered on each component's own location. The amplitude lower bound is positive throughout the strip. Averaging its square and using Jensen with the mean squared transverse coordinate $1/12$ gives a marginal density for each component of at least

$$
 \frac{\pi}{4}
 \left[1-\frac{\pi^2}{8}(0.0505^2+1/12)\right]^2>m=0.60 .
$$

Symmetry makes the centroid coordinate a median. Conditional on any first-stage count at least $n$, the sample median error $X_j$ therefore obeys
$\Pr(|X_j|>u)\le 2\exp(-2nm^2u^2)$ for $0<u\le0.05$, by applying the Bernoulli Hoeffding bound to either side. Take either central order statistic in a tie. Write $G$ for the event of adequate counts and both errors at most 0.05. A Poisson lower-tail Chernoff bound and a union bound give

$$
 \Pr(G^c)\le e^{-(0.2N)(0.2)^2/2}+4e^{-2nm^2(0.05)^2}<10^{-15}.
$$

Tail integration gives $E[1_G X_j^4]\le4/(2nm^2)^2$ (integrate $8u^3e^{-2nm^2u^2}$ on the positive half-line). Thus $\|1_G |X|^2\|_2\le4/(2nm^2)$. With registration bias vector $v$ satisfying $|v|^2\le D=2(2\cdot10^{-5})^2$, take the bound
$\|1_G|e|^2\|_2\le2\|1_G|X|^2\|_2+2D\le 8/(2nm^2)+2D=:U$.

## Uniform risk

The elementary cosine estimates give
$0\le T_j\le d_j^2+4e_j^2$ and
$|T_j-d_j^2|\le\pi^2 d_j^4/48+4e_j^2$.
Let $U$ bound $\|1_G|e|^2\|_2$ and $\epsilon=0.005$. Conditional Poisson variance and the triangle inequality for the conditional bias give

$$
 E[1_G\,\mathrm{Var}(Z\mid\text{first stage})]\le
 V=\frac{(1+\epsilon)(b^2+4U)+(D_0+20)/\alpha}{\alpha},
$$
$$
 \|1_G(E[Z\mid\text{first stage}]-s^2)\|_2\le
 J=\epsilon b^2+(1+\epsilon)(\pi^2b^4/48+4U)+20/\alpha .
$$

Projection onto the interval of squares cannot increase the distance to $s^2$. Both reported and true distances are at least $a$. Thus risk is at most $(V+J^2)/(4a^2)+10^{-15}w^2$. No unbiasedness or large-count approximation is used.

## Uniform direct-imaging lower bound, including Airy zeros

Rotate the separation axis to the horizontal coordinate $x$. A prime denotes its spatial derivative. For $t=s/2$, write

$$
 A_t=(f(x+t,y)+f(x-t,y))/2,\quad
 C_t=(f(x+t,y)-f(x-t,y))/2 .
$$

Suppress subscripts below. Then the direct density is $p=A^2+C^2$, with $\partial_s p=AC'+CA'$. By Parseval for the circular pupil,
$L=\|f'\|_2=\pi/2$ and $H=\|f''\|_2=\pi^2/\sqrt8$, using $E[u_x^4]=1/8$ for the unit disk. In particular
$\|A'\|_2\le L,\ \|A''\|_2\le H,\ \|C'\|_2\le tH$.
Also $\|C-tA'\|_2\le t^2 H$. Indeed $C/t$ is the average of $f'$ over the segment, while $A'$ is its endpoint average. The average of the two distances from any point in that segment to the endpoints is $t$, and translations of $f'$ are $H$-Lipschitz in $L^2$.

The following estimate avoids dividing by an unshifted Airy density at its zeros. For $r=t|A'|$,

$$
 \frac{|A'C|}{\sqrt{A^2+C^2}}
 \le \frac{|A'| r}{\sqrt{A^2+r^2}}+\frac{|C-tA'|}{t}.
$$

This follows by monotonicity if $|C|\le r$. Otherwise the derivative of $v/\sqrt{A^2+v^2}$ for $v\ge r>0$ is at most $1/r$. Terms with $A'=0$ are immediate. For the norm of the first term let $z=A/(t|A'|)$. Differentiate

$$
 \partial_x\left(A'|A'|\arctan z\right)=
 \frac{(A')^2}{t(1+z^2)}
 +|A'|A''\left(2\arctan z-\frac{z}{1+z^2}\right).
$$

The flux extends by zero where $A'=0$, with derivative zero there by the quadratic factor. It is integrable since $A'\in L^2$. Integrating against cutoffs tending to one thus gives zero on the left. The parenthesis on the right is monotone in $z$ with limiting values $\pm\pi$. Cauchy–Schwarz now yields
$\int (A')^2/(1+z^2)\le\pi t L H$. Consequently the direct Fisher information satisfies

$$
 \sqrt{F(s)}
 =\left\|\frac{\partial_s p}{\sqrt p}\right\|_2
 \le 2tH+\sqrt{\pi t L H}.
$$

The possible zero sets of the denominator have area zero, and the displayed bounds are integrable in square. This gives $F(s)\le0.0093103201$ over the full interval using outward bounds. The Poisson count is parameter independent, so the total information is $NF(s)$. The cosine-squared prior in the question vanishes at the endpoints and has prior information $4\pi^2/w^2$. For completeness, integration by parts against the joint prior and likelihood gives expected product of estimation error with joint score equal to one. Its score second moment is the sum of prior and prior-averaged data information. Cauchy–Schwarz bounds the maximal risk below by the reciprocal of that sum. One can first clip any direct estimator to the interval so integrability is immediate.

## Certificate and interpretation

The [exact rational calculation](verify.py) rounds constants only in the unfavorable direction. It gives $U\le2.295\cdot10^{-9}$, $\alpha>6.257\cdot10^9$, $V<2.009\cdot10^{-16}$ and $J<1.742\cdot10^{-8}$. See the [run output](check.txt) for both sides of the strict comparison. The interval and large photon budget are chosen to exhibit the advantage with finite nonzero errors, with no claim of optimal throughput or integration time.

[Ozer et al.](https://arxiv.org/pdf/2409.04323) use adaptive phase modulation after a preliminary image. Their supplemental loss audit reports about 98% measured loss. Here the relay transmittance and calibration are explicit design requirements. The result makes no inference that the published hardware meets them. The [upheld comparison challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/6267) motivated the common-interval criterion. The bound here includes every direct estimator with that knowledge.
