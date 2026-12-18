# Three excess-wing harmonics as a moment test of early dipolar clusters

## An early-event theory

Use the steady periodic response. Represent dilute independent early rearrangements while fast local relaxation is possible, before the slow cooperative peak dominates, by reversals with projected moments $\pm m$. A site is refreshed at Poisson rate $1/u$ and chooses its sign with Gibbs weights $\exp(\pm m E/kT)$. The resulting opposite-state rates obey instantaneous detailed balance and their sum is constant. The mean sign obeys
$$u\dot s+s=\tanh(mE/kT).$$
This is an explicit kinetic assumption about the early channel. Facilitation on the slower scale is allowed provided its high-frequency polarization is subleading or removed. Subtract vibrational and unrelated single-molecule backgrounds before applying the tests.

Let $x=u/\tau$, $a\le x\le1$, with $\tau$ the alpha time. Use site measure $d\nu_x(m)\,d\log x$ per volume. If the count per log time is $C x^b$, $0<b<1$, the number of first refreshes per log observation time is
$$ C(t/\tau)^b\int_{t/\tau}^{t/(a\tau)}y^{-b} e^{-y}\,dy $$
by conditioning on u. This gives the power law in log waiting times with the same b. A refresh need not change the sign. For first actual flips in zero field replace t by $t/2$. The power in a density per unit time is $b-1$.

For $E=E_0\cos\omega t$ use the coefficient of $E_0^j$ in the real-part phasor at $j\omega$ of the polarization. Divide by vacuum permittivity if using relative susceptibilities. At $j=1,3,5$ respectively put $c_j=1,-1/3,2/15$. Expanding the source, only the highest harmonic of $\cos^j$ contributes. Thus
$$Y_j={2^{j-1}(kT)^j\over c_j}\chi_j^{(j)}
=\int_a^1{M_{j+1}(x)\over 1+i j\omega\tau x}\,d\log x,\qquad
M_r(x)=\int m^r d\nu_x(m).$$
For a wing $M_{j+1}=A_j x^{b_j}$, $0<b_j<1$, set $z=j\omega\tau$. Then
$$Y_j=A_j z^{-b_j}\left[{\pi e^{-i\pi b_j/2}\over\sin\pi b_j}+\delta_j\right],\qquad
|\delta_j|\le{(az)^{b_j}\over b_j}+{z^{b_j-1}\over1-b_j}.$$
Substitute $v=zx$, extend the integral to the positive axis, and integrate the real and imaginary parts with the beta integral. The omitted ends use $|1+iv|^{-1}\le\min(1,1/v)$. This fixes both loss and phase, including the $j^{-b_j}$ factor when comparing at a common drive. A bounded separate Debye weight at times comparable to $\tau$ has a subleading $O(1/z)$ tail. A finite range or excessively small wing amplitude can mask the prediction. A slope outside $(0,1)$ requires retaining an endpoint. At fixed a this is an intermediate regime, not the infinite-frequency limit.

## Identifiability in the ideal spectrum

For a fixed j, continue the normalized response as $F(s)=\int M_{j+1}(x)(1+sx)^{-1}d\log x$, observed at $s=ij\omega\tau$. Exact complex data on any open frequency interval fix the analytic function off its negative-real cut by the identity theorem. Set $G(z)=F(-1/z)/z$. Then $-\operatorname{Im}G(t+i\epsilon)/\pi$ is the convolution of the positive measure $M_{j+1}(x)\,dx/x$ with the unit-mass Poisson kernel of width $\epsilon$. Integrate over bins with no endpoint atoms and take the limit to determine the bin masses. This proves uniqueness for the ideal model, with no stability claim for analytic continuation from noisy measurements. The count and variance inequalities below also apply to common bins by integrating the site measure first.

## What can be inferred

If projected moments have fixed shape $m=m_0 x^\lambda U$ with x-independent U and count $C x^b$, then
$$ b_1=b+2\lambda,\quad b_3=b+4\lambda,\quad b_5=b+6\lambda,\quad A_j=C m_0^{j+1}\mathbb E U^{j+1}.$$
Equal slopes are possible for fixed local clusters, whatever the growth of the alpha peak. If the model holds, $b=2b_1-b_3$, $2\lambda=b_3-b_1=b_5-b_3$. As a numerical prediction, $b=0.30,\lambda=0.04$ gives slopes 0.38, 0.46, 0.54. Use the phase and the error bound above to test for contamination.

Even without the shape assumption, fit the three spectral weights at the **same relaxation time**, removing the response factors. Then
$$M_6 M_2/M_4^2\ge1,\quad
M_4/M_2=\mathbb E_w m^2,\quad
M_6/M_2-(M_4/M_2)^2=\mathrm{Var}_w(m^2)$$
under weighting $dw=m^2d\nu_x/M_2$ for nonzero signal. Also the count is at least $M_2^2/M_4$ by Cauchy. Extrapolation of pure powers to arbitrarily small x forces $b_5+b_1\le2b_3$ at fixed nonzero amplitudes. In a finite window use the inequality pointwise. Do not take ratios of uncorrected complex spectra.

For rigidly reversing isotropic clusters of net magnitude p, angular averaging gives $M_{2r}=\int p^{2r}d\nu/(2r+1)$. The raw projected ratio is at least $25/21$ by Cauchy, with equality for one active magnitude at each x. In that case $p^2=5M_4/(3M_2)$. A cluster of N equal molecular moments $\mu$ with average pair cosine c satisfies $p^2/\mu^2=N[1+(N-1)c]$. Hence $N\ge p/\mu$, but a cluster of two parallel dipoles and four dipoles with transverse components cancelling and each axial projection $\mu/2$ give identical spectra at equal rates and counts. They even agree to every order. For a narrow population with $N\propto x^\eta$ and correlation factor $1+(N-1)c\propto x^\xi$, only $\eta+\xi=2\lambda$ is measured. In compact three-dimensional clusters the length exponent is $\eta/3$ only with a density assumption.

Finally, a refresh rate multiplied by $1+\alpha(mE/kT)^2$, $\alpha>0$, still obeys detailed balance. At cubic order it adds the highest harmonic of $\alpha(mE/kT)^2[(mE/kT)-s_1]$ to the source, where $s_1$ is the linear solution. Its phasor contains $i\omega u/(1+i\omega u)$. The simple phase and moment inversion are therefore falsifiable kinetic predictions. Detailed balance or a linear wing alone cannot imply them.
