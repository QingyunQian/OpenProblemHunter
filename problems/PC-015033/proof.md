# Sharp quadratic-tide bounds from the missing spectral moment at 8PN

[PC-15033 · Joint tidal phasing and parameter degeneracies in neutron-star binaries](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15033) · Partial result

## One observable combination

Consider one uncertain star after subtracting the other star's known terms, or identical nonrotating stars. Work in units $G=c=1$ at fixed matching scale. Normalize the linear response by $Q_{ij}=-\lambda(\omega){\cal E}_{ij}$ and take the nonlinear parameter from the coefficient of the cubic electric invariant in the action as in Eq. (8.18) of Chakraborty and Pani. Divide both parameters by fixed reference scales. Keep the logarithmic part at the chosen matching scale and assume any analytic contact terms have independently been fixed. A free contact term at the same power would invalidate the identification below.

At leading analytic order the two terms in Eqs. (8.12) and (8.19) are proportional to the same Fourier phase function $v^{-5}v^{16}=v^{11}$, where $v=(\pi M f)^{1/3}$. Write its residual coefficient as
$$C=\alpha m_1+\beta q,\qquad \alpha\beta\ne0.$$
Here $q$ is the normalized quadratic parameter. The known prefactors include all mass weights, signs and unit conversions. In a linearized noise-whitened waveform fit project the common column $i h v^{11}$ off the other fitted columns, including mass and spin, giving $u$. For unit whitened noise the conditional standard error of $C$ is $1/\|u\|$ when $u\ne0$. The two columns still have rank one, or zero if $u=0$.

## Bounding the unobserved slope

Remove separately evolved resonances from the entire linear response, including their static values and all Taylor coefficients. Equivalently if one starts with total Taylor coefficients and adds full poles, subtract the retained Taylor polynomial of each explicit pole. Assume the remaining conservative response in the band has the form
$$L(y)=\int_a^b\frac{d\sigma(x)}{1-xy},\quad y=(\omega/\omega_0)^2,\quad x=(\omega_0/\omega_{\rm mode})^2,\quad by<1,$$
with nonnegative static weights, $0<a<b$. A sum of stable undamped oscillators with positive residues has this form. Set $m_j=\int x^j d\sigma$. Thus the $y$ coefficient is $m_1$. Assume constraints on $m_0,m_2,m_3$ from independent information or separately resolved shape terms. Reading them off higher PN powers requires controlling all other contributions there.

For candidate $t=m_1$ set
$$H=\begin{pmatrix}m_0&t\\t&m_2\end{pmatrix},\qquad B=\begin{pmatrix}t&m_2\\m_2&m_3\end{pmatrix}.$$
The exact feasible set is the closed interval (possibly empty)
$$aH\preceq B\preceq bH.$$
This low-order moment criterion is classical. Necessity follows by integrating the square of a linear polynomial times $x-a$ and $b-x$. For sufficiency, $H$ is positive semidefinite by addition. On its Gram space with null vectors quotiented out, $B$ defines a self-adjoint operator $T$ by $\langle p,Tq\rangle_H=p^TBq$. Both positive differences annihilate the null space of $H$, so this is well defined. Its spectrum lies in $[a,b]$. Since $T1=x$ as vectors in this space, the spectral measure of the constant vector has moments $m_0,t,m_2,m_3$ by taking its norm squared, pairing with $x$, taking the norm squared of $x$ and pairing $x$ with $Tx$. This constructs at most two poles.

Map both endpoints to $(C-\alpha t)/\beta$ and sort. Every value is attained in this model with unrestricted $q$. With an independent half-width $\delta$ on $C$, expand each side by $\delta/|\beta|$. For correlated summary errors optimize the same linear objective over the joint confidence ellipsoid intersected with the two matrix inequalities. At fixed masses an equation of state predicting $q$ outside the projection is excluded under these assumptions. For uncertain masses recompute and take the union over the joint allowed region. Intersect with further physical relations before projecting if known.

For $[a,b]=[1,4]$, $(m_0,m_2,m_3)=(1,5,14)$ the two determinants are $-34+19t-t^2$ and $-1+34t-16t^2$. Including diagonal constraints yields $[2,(17+\sqrt{273})/16]$. With $C=3$ and $\alpha=\beta=1$ the width in $q$ falls from 3 using only the static weight and support to about 0.09517. The check reconstructs both endpoint spectra and intermediate witnesses.

## Scope

This addresses a restricted adiabatic sector conditional on matched coefficients, a spectral band and independent information on the response curvature. Neither a realistic detector forecast nor a full spinning, dissipative waveform is claimed. The example uses synthetic dimensionless inputs.

## Sources

- [Chakraborty and Pani, Tidal Response of Compact Objects, Eqs. (8.12) and (8.19)](https://arxiv.org/abs/2604.08679)
- [Valletta et al., Impact of dynamical, quadratic, and higher-order tidal effects on gravitational-wave observations of binary neutron stars](https://arxiv.org/abs/2611.14628)
- [Curto and Fialkow, Recursiveness, positivity, and truncated moment problems](https://hjm.math.uzh.ch/v017n4/0603CURTO.pdf)
