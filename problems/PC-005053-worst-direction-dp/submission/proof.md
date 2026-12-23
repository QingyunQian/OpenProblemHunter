# Exact worst-direction geometry for a prescribed gravitational separation history

Maximizing the minimum DP contrast exponent over orientations at fixed mass, density cap and resolution.

A filled ball maximizes both the worst-direction and mean-direction Markovian DP exponents for every bounded scalar separation history. This holds at arbitrary overlap with a common radial decreasing smearing. The visibility experiment remains open.

## Variational problem

Take $0\le\rho\le c$ of mass $M$ in three dimensions. Smear both translated branches by the same normalized nonnegative radial nonincreasing kernel $g$, for example a Gaussian of standard deviation $r_0$. Put $f=g*\rho$. For separation $du$ with unit vector $u$ the energy divided by Newton's constant is

$$\mathcal E_f(d,u)=\iint f(x)f(y)(|x-y|^{-1}-|x-y-du|^{-1})\,dx\,dy.$$

This includes the half in the signed-density quadratic energy. The exponent is $G/\hbar$ times its time integral. Keep the orientation fixed and unknown for the whole protocol.

## Maximin proof

Average over directions. Newton's shell identity, obtained by direct integration in the polar cosine, replaces the second kernel by $1/\max(|x-y|,d)$. Thus the difference is $K_d(r)=(1/r-1/d)_+$, zero at zero separation. Smearing transfers the kernel to $g*g*K_d$. Convolution preserves radial decrease by layer cake since ball intersection volumes decrease with separation. So the time-integrated kernel $H$ is nonnegative radial decreasing and integrable at bounded separation and duration.

By the Riesz rearrangement inequality the quadratic form increases weakly on replacing $\rho$ by its symmetric decreasing rearrangement $h$. Write $b=c{\bf1}_{|x|\le R}$ with $4\pi cR^3/3=M$. The difference between the values at $b$ and $h$ is

$$\int(b-h)(x)\,[H*(b+h)](x)\,dx\ge0.$$

Subtract the convolution's value at $R$ using mass equality. The factors then have matching signs inside and outside. The worst direction never exceeds the average and for the ball they coincide. This proves both optima, with no claim about one privileged direction.

## Sensitivity boundary

Smearing cannot increase the average by convexity of the signed Newton energy (positive Fourier multiplier proportional to $|k|^{-2}$) and translation invariance. For the filled ball without smearing the dimensionless energy in units $GM^2/R$ is

$$F(x)=\begin{cases}x^2/2-3x^3/16+x^5/160&0\le x\le2,\\6/5-1/x&x\ge2,\end{cases}\quad x=d/R.$$

Insert the overlap volume $\pi(4R+r)(2R-r)^2/12$ through $2R$ into the radial integral against $K_d$. A unit exponent in a constant hold therefore requires at least $\hbar R/(GM^2 F(d/R))$ for an orientation-independent guarantee. With Gaussian resolution replace the Newton kernel by $\operatorname{erf}(r/(2r_0))/r$ by convolution and the shell identity. The check computes that optimum for $r_0/R=.05$. Ordinary losses need independent control.

## Sources

[Physics Commons PC-5053](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5053) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/252.json)

Background abstract — Probing quantum mechanics using nanoparticle Schrödinger cats (https://arxiv.org/abs/2507.21211)

Riesz rearrangement inequality — https://www.math.utoronto.ca/almut/rearrange.pdf#page=33
