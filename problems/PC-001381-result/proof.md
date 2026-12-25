# A hidden five-pulse return in the PXP automaton and its continuous-time clock

Explain the approximate factor of two by a mechanism connecting the automaton to the continuous return signal.

The period-three state has an exact return after five alternating single-sublattice pulses. Sampling only after pairs misses it. A translation-assisted square root of the circuit gives that same return amplitude at every pulse count, with a controlled continuous-time limit. The corresponding time estimate is $`5\pi/4`$. At $`L=24`$ the actual PXP peak lies between 3.54888 and 3.54891.

## A square root with physical matrix elements

Number sites from zero. Put $`A=(001)^{L/3}`$ and work in the sector invariant under translation by six sites. There $`R=T^3`$ is an involution exchanging even and odd terms, and $`RA=A`$. Write $`O=e^{-i\tau H_o}`$, $`E=e^{-i\tau H_e}`$. Then


```math
G=RO,\qquad G^2=EO=U_\tau,\qquad
G^m=R^m W_m ,
```


where $`W_m`$ consists of $`m`$ physical pulses, odd first, alternating. This holds at every angle, by commuting translations to the left. In particular $`\langle A|G^m|A\rangle=\langle A|W_m|A\rangle`$ even when $`m`$ is odd.

At $`\tau=\pi/2`$, ignoring an overall phase, the physical words on a six-site cell are


```math
001001\to001000\to100010\to100010\to001000\to001001 .
```


Each pulse toggles exactly those addressed sites whose two neighbors are empty. The second five pulses give the translated list, since the starting parity is exchanged. Thus the return probability on the single-pulse clock is exactly the indicator of $`5\mid m`$. The conventional strobe $`m=2k`$ first sees $`m=10`$. The intermediate peak is already present at the automaton point.

The five successive $`G`$ images before the return are distinct basis rays (translate the odd entries in the list). Their span is cyclic and $`G^5`$ there is scalar. If its phase is $`e^{i\theta}`$, the root eigenphases are $`(\theta+2\pi j)/5`$ with equal spectral weights by the cyclic shift. Squaring visits the conventional phase labels in the order $`0,2,4,1,3`$ modulo five up to a common offset. Thus successive harmonics on the resolved clock advance by $`4\pi/5`$ per conventional step before reduction modulo $`2\pi`$. This is an exact aliasing relation. The unordered set of five Floquet phases alone loses the distinction.

## Which clock survives?

A single sublattice exponential carries angle $`\tau`$ but supplies only one summand of $`H`$. Set $`\tau=2t/m`$ and use the scalar function


```math
f_m(t)=\langle A|G(2t/m)^m|A\rangle .
```


For fixed finite $`L`$ this converges to the physical return amplitude $`f(t)=\langle A|e^{-itH}|A\rangle`$ with error $`O_{L,t}(m^{-2})`$ on compact time intervals, for either parity.

For even $`m=2k`$, the log of $`EO`$ at small angle is $`-i\tau H-\tau^2[H_e,H_o]/2+O_L(\tau^3)`$. In the exponent of its $`k`$-th power the first correction is odd under $`R`$ and of order $`1/m`$. The linear response in this correction vanishes between $`A`$ and itself, by conjugation with $`R`$. For odd $`m=2k+1`$ the product is $`O(EO)^k`$. Use a symmetric factorization


```math
O(EO)^k= O^{1/2}(O^{1/2}E O^{1/2})^k O^{1/2}.
```


The symmetric inner product differs from $`e^{-i\tau H}`$ by $`O_L(\tau^3)`$ by Taylor expansion. Telescoping costs $`O_L(k|\tau|^3)`$. The two outside half pulses supply $`-i\tau H_o/2`$ on either side of $`e^{-ik\tau H}`$ to first order. Between $`A`$ states one may replace each $`H_o`$ there by $`H/2`$ by translation. This advances time by precisely $`\tau/2`$ to first order, giving the stated bound. These expansions also hold on bounded complex time disks for fixed $`L`$ (the partial products have bounded norms there), hence for any fixed number of derivatives on smaller disks.

This gives a direct interpolation prescription, adding pulse pairs to the five-pulse experiment at fixed total time. The coarse endpoint assigns $`t=5\pi/4=3.92699\ldots`$ to the hidden return. The shift to about $`3.55`$ is around ten percent of that time. There is no exact frequency doubling theorem. For comparison, $`R`$ exchanges the two alternating patterns. Starting from $`010101`$ the first three physical pulses give vacuum, the opposite pattern, then that same opposite pattern. The root returns at three but its translation is now observable. The physical indicator has primitive period six (residues zero and five), so the paired strobe sees the fundamental six-pulse cycle.

## Quantitative bridge

The accompanying pulse sweep at $`L=18`$ uses time mesh $`3.20+0.04i`$ through 4.00 with $`\tau\le\pi/2`$. For $`m=5,7,9,19,48`$ the maxima on that mesh occur at $`3.92,3.68,3.60,3.56,3.56`$ with probabilities about $`1.000,0.568,0.497,0.466,0.450`$. For $`m=6`$ the corresponding probability is only $`0.019`$. This illustrates the loss at the coarse even strobe and its recovery as the angle is refined. These floating values use real rotations after removing the phase $`(-i)^{\#1}`$ from basis amplitudes. They are illustrative rather than a monotonicity claim.

Independently the script certifies a unique local maximum in $`[3.5,3.6]`$ for each listed continuous chain. Enclosures rounded outwards are

| sites | lower | upper |
|---|---:|---:|
| 12 | 3.55117 | 3.55119 |
| 18 | 3.54898 | 3.54900 |
| 24 | 3.54888 | 3.54891 |

Odd spectral moments vanish by flip parity. Compute $`\mu_{2r}=\|H^r A\|^2`$ by integer propagation, storing the common amplitude per orbit of translation by three and weighting its square by orbit size. The amplitude is real. For derivatives of orders $`j=0,1,2`$ of its Taylor polynomial through degree 340, the real-axis remainder is at most


```math
L^j(3.6L)^{341-j}/(341-j)! < 10^{-20}.
```


This follows by integrating the Taylor remainder of each spectral phase using $`\|H\|\le L`$. All decisions use rationals. On the interval the bounds $`|f'|\le\sqrt{\mu_2}`$ and $`|f'''|\le\sqrt{\mu_2\mu_4}`$ follow by Cauchy-Schwarz. Checking the midpoint with those variation allowances proves $`f>0`$ and $`f''<0`$ throughout. Opposite endpoint derivative signs and thirteen bisections give the enclosures for the probability maxima. Derivative convergence then also implies a unique nearby peak for sufficiently fine pulses of either parity.

The exact root explains the lost factor of two, while the continuous peak certificate measures the shift that the automaton cannot fix by counting. No assignment of individual scar branches across avoided crossings is required.

## Context and sources

The automaton comparison is from arXiv:2312.16288. I resolve the missed return on the half-step clock, derive the quasienergy permutation and certify the finite-size continuous peak directly from integer moments.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1381) · [arXiv 2312.16288](https://arxiv.org/abs/2312.16288)
