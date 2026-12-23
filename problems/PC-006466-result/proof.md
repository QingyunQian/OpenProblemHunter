# A fragmentation bound and a two-term microcanonical theorem for the grey-galaxy model

The proposed Kerr plus gas variational problem throughout the band, including below extremality of a single hole at the total charges. The count below is defined for an additive area-weighted model. Dominance in the full CFT remains open.

The area bound survives arbitrary fragmentation into additive Kerr cores and has a strict quantitative deficit. In a specified free tower gas model I obtain matching microcanonical bounds through order $`G^{-1/2}`$, without presuming that the complex saddle dominates.

## A sharp kinematic bound

Use unit AdS radius, scaled charges $`m=GE,\ j=GJ`$, deficit $`q=m-j>0`$ and scaled horizon area $`s=A/(4\pi)`$. For any Kerr core with positive area the mass identity is

```math
m^2=\tfrac14 s(1+s)^2+(1+s)j^2/s.
```

Indeed substitute $`s=(r_+^2+a^2)/(1-a^2)`$, $`j=am`$ and $`2r_+m(1-a^2)^2=(r_+^2+a^2)(1+r_+^2)`$. Thus

```math
q^2-\frac{s(1+s)}4=\frac{(j-sq)^2}{s(1+s)} .
```

Put $`f(q)=(\sqrt{1+16q^2}-1)/2`$. The maximum $`s=f(q)`$ requires $`j=j_*(q)=qf(q)`$. This is precisely the angular-velocity-one outer horizon, with $`a=s/(1+s)`$ and $`r_+^2=a`$. It is nonextremal. The band is $`D=j-j_*(q)>0`$, since $`j_*`$ is strictly increasing.

Let cores have deficits $`q_i`$ and put $`Q=\sum q_i\le q`$, allowing matter of nonnegative deficit. Since $`f(0)=0`$ and $`f''(x)=8(1+16x^2)^{-3/2}`$,

```math
f(q)-\sum_i s_i\ \ge\
 f(q)-f(Q)+ f''(q)\sum_{i<k}q_i q_k+
 \sum_i\frac{4(j_i-s_i q_i)^2}{s_i(1+s_i)(1+f(q_i)+s_i)}.
```

This follows by integrating $`f''`$ on rectangles when merging two charges, and factoring the preceding square identity. It holds even for counter-rotating cores and passes to convergent countable sums. Near equality forces almost all deficit onto one core, since $`2\sum_{i<k}q_iq_k\ge Q(Q-\max q_i)`$. The bound concerns area, without assuming fragmented solutions exist.

## An explicit density of states model

Fix $`q,D>0`$ and let $`G\downarrow0`$. Use a fixed nonempty finite collection of boson towers. In each tower take one oscillator per

```math
\ell\ge\ell_0,\quad -\ell\le b\le\ell,\quad n\ge0,\qquad (H,M)=(\ell+\Delta+2n,b)
```

with integer labels and fixed $`\Delta>0`$. These include the scalar spectrum in Eq. (4.5) of the first source. For a Fock configuration let $`H,M`$ now denote the totals and $`U=H-M`$. Sum the weights $`\exp[\pi s(m-GH,j-GM)/G]`$ over configurations with an admissible Kerr outer core, using area zero for a vacuum core. Denote the sum by $`Z_{\rm mic}`$. There is no spin tolerance in this definition. Set

```math
\beta=\pi f'(q),\qquad
A(z)=\sum_{\rm towers}\sum_{p\ge1}
\frac{e^{-p z\Delta}}{p^2(1-e^{-2pz})(1-e^{-pz})}.
```

Then

```math
\log Z_{\rm mic}=\frac{\pi f(q)}G+2\sqrt{A(\beta)D/G}+o(G^{-1/2}).
```


### Gas estimate

Write $`F(z,t)=\log\sum \exp(-zU-tM)`$ for $`z>0`$, $`0<t<z/2`$. In the logarithmic oscillator expansion, set $`u=\ell-b`$ and $`L(u)=\max(\ell_0,\lceil u/2\rceil)`$. Summing over $`\ell`$ gives for each tower

```math
\sum_{p\ge1}\sum_{u,n\ge0}
\frac{e^{-p z(\Delta+2n+u)}e^{-pt(L(u)-u)}}{p(1-e^{-pt})}.
```

Hence $`F=A(z)/t+O(1)`$, with a smooth remainder through three derivatives at $`t=0`$ from the right, uniformly on compact positive $`z`$ intervals. For detail, $`1/(1-e^{-x})-1/x`$ and its first three derivatives are bounded on the positive half-line. For the numerator difference divided by $`t`$ use the integral of its derivative along $`[0,t]`$. All derivatives then cost only polynomials in $`p,n,u`$ against an exponential with at least half the original rate for small $`t`$. This also permits $`z`$ derivatives.

### Upper bound

First discard configurations with $`GU\ge\epsilon`$ or $`|GM-D|\ge\epsilon`$ for a small fixed $`\epsilon>0`$. Their area has a fixed gap below $`f(q)`$ by the square identity and compactness ($`H\le m/G`$, $`|M|\le H`$). The log of the total number at these energies is $`O(G^{-3/4})`$, by tilting with $`e^{-G^{1/4}H}`$ and summing the oscillator series: the one-particle sum at inverse temperature $`x`$ is at most $`C x^{-3}`$ from the geometric sums, giving the same order for log partition function. Thus the discarded part is exponentially negligible compared with the lower bound below.

On the retained set use $`\pi f(q-GU)\le\pi f(q)-zGU`$ for $`z=\pi f'(q-\epsilon)`$. The gas sum after removing the leading factor is at most $`\exp(F(z,t)+t(D+\epsilon)/G)`$. Choose $`t=\sqrt{A(z)G/(D+\epsilon)}`$ and then send $`\epsilon`$ to zero.

### Lower bound and the spin fluctuation scale

Use the gas probability proportional to $`\exp(-\beta U-tM)`$ with $`t=\sqrt{A(\beta)G/D}`$. It has $`\mathbb E U=O(t^{-1})`$, $`\mathrm{Var}(U)=O(t^{-1})`$ and

```math
t^{3/2}(M-D/G)\ \Longrightarrow\ \mathcal N(0,2A(\beta)).
```

Indeed the log moment generating function follows by replacing $`t`$ with $`t-vt^{3/2}`$ and subtracting $`v t^{3/2}D/G`$, giving $`A(\beta)v^2+o(1)`$. Thus for any fixed $`\eta>0`$ the event $`|M-D/G|\le\eta t^{-3/2}`$ and $`U\le C/t`$ has probability bounded below for sufficiently large fixed $`C`$, by Chebyshev and the Gaussian limit.

These configurations have admissible cores for small $`G`$ by nonextremality. Smoothness and stationarity in spin at fixed deficit give

```math
\pi s/G\ge\pi f(q)/G-\beta U-C_1G(U^2+(M-D/G)^2).
```

The last loss is at most $`O(1)+O(\eta^2 G^{-1/2})`$. Undoing the tilt contributes $`F(\beta,t)+tD/G`$ up to $`O(\eta t^{-1/2})`$ and the log event probability. First send $`G`$ to zero, then $`\eta`$ to zero. This last narrowing matters because the cost at the full fluctuation width can be of exactly the order being computed.

Neither bound uses a Kerr solution at the **total** charges. To transfer the result to a CFT would require control of state multiplicities, interactions and other competing sectors. In particular an area inequality for additive cores cannot supply that missing upper bound.

## Context and sources

I take the grey-galaxy picture and the rotating gas singularity from arXiv:2305.08922, with the related context of arXiv:2309.14672. The proposed leading term is theirs. My additions are a global fragmentation inequality and a two-sided counting proof retaining the spin fluctuation cost. No earlier Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6466) · [arXiv 2305.08922](https://arxiv.org/abs/2305.08922) · [arXiv 2309.14672](https://arxiv.org/abs/2309.14672)
