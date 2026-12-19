# Sharp two-moment bounds on filament WHIM mass with bounded tracer bias

[PC-140 · Warm-hot intergalactic share of the low-redshift baryon inventory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-140) · Partial result

## Measurements required

Restrict to a filament mask excluding halo interiors at a fixed boundary such as $R_{200}$. Assume ionization and composition corrections have been made so electron column traces mass. Let $M$ be the fraction of cosmic baryon mass in this mask. Use common redshift and geometry weights for the dispersion and thermal moments. A tracer-weighted temperature law $Q$ has density proportional to $b$ relative to true mass law $P$, where $0<b_{\min}\le b\le b_{\max}$ and $\kappa=b_{\max}/b_{\min}$. Inputs are $\mu=E_Q T$ and $v=E_Q T^2-\mu^2$. The second raw moment needs independent information, for example a calibrated thermal spectral correction in the same mask. Squaring a measured mean does not supply it.

## Exact infimum for an interior mean

Write $a<\mu<c$ for the edges and $l=\mu-a$, $r=c-\mu$. For temperatures on the nonnegative line the infimum of $Q(a<T<c)$ is
$$
p=\begin{cases}
0 & v\ge lr,\\
l^2/(l^2+v)&r\ge l+2v/l,\\
r^2/(r^2+v)&l\ge r+2v/r,\\
4(lr-v)/(l+r)^2&\text{otherwise}.
\end{cases}
$$
For the first line use atoms at $a,\mu+v/l$. For the second use $a,\mu+v/l$ again. The polynomial $1-[(T-\mu-v/l)/(l+v/l)]^2$ is below the interval indicator everywhere, including the hot tail by the stated condition. Its expectation gives that line. Reflect for line three. In the last region the minorant $4(T-a)(c-T)/(c-a)^2$ touches at the endpoints and midpoint. Place mass $p$ at the midpoint and split the remainder between the endpoints to match the mean. Nonnegative endpoint weights are exactly the last region's two inequalities. Taking expectations of the polynomial verifies the variance. Inclusive astronomical boundaries have the same infimum for positive variance and $a>0$ by slightly expanding the interval and taking a limit.

Now the sharp cosmic lower bound is
$$ f_{\rm WHIM}\ge M\,p/[p+\kappa(1-p)]. $$
Use $1/b$ to convert $Q$ to $P$, minimizing that weight inside the interval and maximizing it outside. The same two-level bias realizes equality for the open convention.

For $T$ in millions of kelvin take $a=0.1,c=10,\mu=1,v=0.09,M=0.55,\kappa=2$. The limiting masses are 0.1 at the cold edge and 0.9 at 1.1. With only the mean, mixing cold and hot gas suffices. An upper bound on $v$ can replace $v$ throughout since the infimum is nonincreasing.

## Scope

The bound needs a matched filament mask, a calibrated second temperature moment and a separate mass normalization. The numbers illustrate required inputs, without assigning a measured value to the cosmic WHIM census.

## Sources

- [Connor et al., A gas-rich cosmic web revealed by the partitioning of the missing baryons](https://arxiv.org/abs/2409.16952)
- [Locating the missing baryons in the warm-hot intergalactic medium with FRBs and SZ](https://arxiv.org/abs/2608.09014)
