# Two extreme-vortex scales from tail matching and a mixed-exponent cutoff

## A joint test of the two scales

Write $R=Re_\lambda$, $M=\eta_K/r_c$ for the inverse width of the extreme structure, and $G=\tau_K/t_g$ for the associated rotation or gradient rate. Since $\eta_K^2=\nu\tau_K$, any single velocity increment used both to define $t_g=r_c/|\delta u|$ and to set a fixed local Reynolds number requires
\[
 \mathcal R=\frac{r_c^2}{\nu t_g}=\frac{G}{M^2}
\]
to be constant. This is a pair test independent of an overall width or time calibration. For minimum exponent zero one further requires $M\propto R^{1/2}$ and $G\propto R$. The finite-range conclusion here is **no** for this pair. The core width and spin time can belong to the same vortex only with a changing rotation Reynolds number. A longitudinally controlled cutoff can describe that situation.

### Two estimates from published DNS

I use the existing curves in [Buaria and Pumir](https://arxiv.org/pdf/2202.01364). The additional test treats the spatial displacement of the curves as a quantity to be fitted and allows a free amplitude factor rather than setting the spatial displacement by the desired scaling formula.

1. In Fig. 3(b) the marker variable is $b^{1/c}$ from fits to a tail proportional to $\exp(-b x^c)$ with $x$ a squared gradient in Kolmogorov units. A fixed rescaled shape gives $b^{1/c}\propto G^{-2}$. At fixed $c$, take marker displacements from the corresponding symbol at 1300 in logarithmic axis units. Taking the square root of the ordinate ratio gives the ratio of rates $G_{1300}/G_R$. [The vector extractor](extract.py) uses the ten clearly separable colored stroke sequences with consistent geometry across all five Reynolds numbers. A repeated sequence is retained. These give a sensitivity range over plotted fits, **not** ten independent experiments.

|$R$|relative rate from plotted markers|zero-exponent prediction|
|---:|---:|---:|
|140|5.151–5.662|9.286|
|240|3.576–3.787|5.417|
|390|2.501–2.605|3.333|
|650|1.612–1.763|2.000|
|1300|1|1|

2. In Fig. 4 take the first outward contour crossing of the plotted transverse gradient tail at each of $10^{-7}$ through $10^{-11}$. Index curves by $j=0,1,2,3$. The high-$R$ separations are $2^j\eta_K$ and low-$R$ separations $2^{j+1}\eta_K$ as specified in the caption. Let $H_{jp}$ and $L_{jp}$ denote the logarithm of the horizontal contour positions in each panel series at level $p$. To test $m=M_{1300}/M_{140}$, match $r/r_c$ by interpolating low-$R$ log positions at index $j+\log_2(m/2)$. Use only $j=1,2$ on the high side for **all** models to avoid extrapolating over $1\le m\le4$. Compute
\[
 \mathcal E(m)=\min_c\operatorname{rms}_{j,p}
 \left[H_{jp}-\widetilde L_{j+\log_2(m/2),p}-c\right].
\]
Subtracting the mean residual profiles out a common horizontal gain, including any choice of the absolute gradient clock in plotting the two series. This compares their separation dependence on the published vertical convention. The ordinate is retained as plotted. The test does not reconstruct raw PDFs or assert equality of their normalizations.

|Log-density contours|best $m$|best rms|rms at 2|rms at 3.047|
|---|---:|---:|---:|---:|
|−7 through −11|2.069|0.0201|0.0208|0.0659|
|−8 through −10|2.032|0.0044|0.0050|0.0598|
|−9 through −11|1.883|0.0089|0.0122|0.0713|

This gives a direct finite-window check of the figure's nominal matching at 2. At $m=2$ the ten marker series imply $\mathcal R_{1300}/\mathcal R_{140}=1.288$–$1.415$. Even dividing the smallest clock ratio by the square of the largest fitted width ratio gives a ratio above one. In contrast a constant rotation Reynolds number at the median measured clock ratio requires $m=\sqrt{5.542}=2.354$. The source curves are aggregate statistics, with limited separations and correlated tail errors. The comparison is a scaling diagnostic, without a confidence claim about tracking individual tubes.

## Which velocity controls the cutoff?

In a vortex the local compression against viscous diffusion depends on the surrounding strain $s$, while angular velocity is of order the core vorticity $\omega$. The strain balance $r_c^2\sim\nu/s$ yields $M^2\sim s\tau_K$, whereas $G\sim\omega\tau_K$. One can see the distinction even in a Burgers tube with radial velocity $-sr/2$ and swirl $\Gamma[1-\exp(-sr^2/4\nu)]/(2\pi r)$. The width is fixed by $s$ but $\Gamma$ remains free. The large transverse gradient in the core is rotational and does not by itself provide the radial compression.

[Buaria and Pumir](https://arxiv.org/pdf/2202.01364) already identify the conditional strain exponent $\gamma$, the resulting exponents and the circulation objection to a scalar cutoff. In local slope notation their $s\tau_K\sim G^\gamma$ and extreme velocity jump of order $u'$ yield
\[
 2\alpha=\gamma\beta,\qquad \beta-\alpha=1/2,
 \qquad \alpha=\frac{\gamma}{2(2-\gamma)},\quad
 \beta=\frac{1}{2-\gamma}.
\]
The velocity relation follows from $u'/u_K\propto R^{1/2}$ with $u_K=\eta_K/\tau_K$. In the measured range the median rate ratio and nominal width ratio give a relative change of just 0.909 in $G/(M\sqrt R)$. The velocity criterion works much better than the single-increment Reynolds criterion.

### A constructive match to a joint multifractal cutoff

Take a local inertial matching description with longitudinal exponent $h_L$ and transverse exponent $h_T$, as motivated by [the mixed-gradient framework](https://arxiv.org/pdf/2601.12528). Use $L=u'^3/\epsilon$ for the outer length, so $u'L/\nu\propto R^2$ and $L/\eta_K\propto R^{3/2}$. Write $\delta u_i/u'\sim(r/L)^{h_i}$ at matching. Set only the **longitudinal** local Reynolds number to order one. Then
\[
 \frac{r_c}{L}\sim R^{-2/(1+h_L)},\qquad
 \frac{\tau_K\delta u_T(r_c)}{r_c}
 \sim R^{-1+2(1-h_T)/(1+h_L)}.
\]
The joint exponents that reproduce both observed scaling relations are fixed by matching powers:
\[
 h_T=0,\qquad h_L=\frac{1-\beta}{1+\beta}
             =\frac{1-\gamma}{3-\gamma}.
\]
For $\gamma$ from 0.60 to 0.75 these effective longitudinal exponents run from 1/6 to 1/9, distinctly above zero. This is a consistency construction for a finite-range extreme set, with no assertion that the inferred pair is an exact infinite-order saddle of the full joint multifractal spectrum.

The scalar cutoff also misses a distinct length. Let $r_0=\nu/u'$ and approximate the transverse increment **inside** the smooth core by $u'r/r_c$. Then its local Reynolds number reaches unity at
\[
 r_*=\sqrt{r_0 r_c},\qquad
 r_0:r_*:r_c=\mathcal R^{-1}:\mathcal R^{-1/2}:1
\]
up to geometry constants. Thus even if one locates a unit transverse Reynolds number in the core, that length differs both from its swirl width and from the zero-exponent extrapolation. The strain increment reaches its order-one local Reynolds number at the width itself.

### Finite-range exponents

A running exponent needs a convention. If the displayed $\alpha,\beta$ are logarithmic slopes, their predictions must be integrated over $\log R$. Bracketing $\gamma$ by 0.60 and 0.75 gives a width ratio 1.612–1.951. Linear interpolation of $\gamma$ in $\log R$ gives 1.767. Simply putting the two endpoint values into $R^{\alpha(R)}$ with an identical prefactor instead gives 2.981. The latter has a different derivative, containing $(d\alpha/d\log R)\log R$, and does not follow from the local-slope argument. This convention matters numerically. Neither integrated interpolation nor the empirical tail fits justify an exact universal finite-$R$ prefactor.

The evidence therefore distinguishes the paired zero-exponent prediction from a strain/rotation description in the accessible range. [Filtering vorticity](https://arxiv.org/pdf/2607.26896) and changing a dissipation spectrum does not alone make this paired test. Nothing here excludes very slow convergence toward $\gamma=1$ at much higher Reynolds number. Even convergence of the exponent to one would not alone prove that the accumulated scale ratio approaches a constant.
