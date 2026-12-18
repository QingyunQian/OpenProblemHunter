# Continuous localization by spacetime records for the Klein–Gordon field

This is a covariant **smeared, nondemolition** CSL law. Its data include the chosen real test observable and a scalar exposure measure. It requires no foliation or generator at an ill-defined point field. It does not impose the stronger axiom that each infinitesimal change is an operation in the local algebra of an arbitrarily small neighborhood of its signal point.

## Covariant record and state

Use the interaction picture on the free field algebra of the fixed time-oriented globally hyperbolic background. Let $A=\Phi(f)$ for a real compactly supported smooth test function, nonzero modulo the field equation. Choose nonnegative smooth intensity $\lambda$ with measure $d\mu=\lambda\,d{\rm vol}_g$, finite between the starting surface and each surface considered. One can use a compact exposure or successive finite exposures. The smearing and intensity are part of the physical specification and transform with the geometry. The signal may be restricted to the causal future of the smearing.

For any swept region $D$ use an independently scattered reference Gaussian random measure $Y$ with covariance $\mu$. Write $t=\mu(D)$, $y=Y(D)$ and
$$
K_D=\exp(A y-A^2 t).
$$
At $t=0$ take the identity. On crossing from the initial surface to a Cauchy surface update by
$$
\omega_D(B)=\omega(K_D B K_D)/\omega(K_D^2).
$$
Use a regular quasifree Hadamard initial state in its GNS representation. At positive $t$ the multiplier is bounded and strictly positive in the sense of trivial kernel. The physical signal law up to the surface has density $\omega(K_D^2)$ against the reference law. By the spectral theorem $E_0 K_D^2=1$ weakly since $E_0\exp(2ay-2a^2t)=1$ at each real $a$. These densities form a consistent martingale for increasing regions. More explicitly, draw a real number $a$ with the initial spectral law of $A$ and use $Y=2a\mu+W$ with independent white Gaussian measure $W$ of control measure $\mu$. This is a construction of the record law. State updates still use the full operator, retaining coherences.

Disjoint increments multiply exactly, independent of the order of crossing. Thus all decompositions of a fixed slab agree, and the random measure construction provides consistent joint records even for different surfaces. Along any fixed smooth increasing deformation the swept record is Brownian motion with the above drift in exposure time, with a continuous version. This path statement is for each fixed deformation, without asserting uniform sample continuity over the class of all possible surfaces chosen after seeing the noise. In physical innovations $dB=dy-2\omega_D(A)dt$, the normalized vector equation is
$$
d\psi=(A-\langle A\rangle)\psi\,dB
-\tfrac12(A-\langle A\rangle)^2\psi\,dt .
$$
It follows by Itô differentiation or spectral cutoff and Gaussian moment convergence. All finite-$t$ states along a continuous record vary continuously in norm in the vector realization. At the origin dominated convergence uses Gaussian exponential moments of $A$ on the initial vector.

## Reduction and regularity

For spectral values $a,a'$ the averaged off-diagonal multiplier is $\exp[-t(a-a')^2/2]$. The conditional spectral distribution is the Bayesian reweighting by $\exp(2ay-2a^2t)$. For initial variance $v>0$ the posterior variance is $v/(1+4vt)$ and mean $(m+2vy)/(1+4vt)$, with $m$ the initial mean. With unbounded accumulated exposure it concentrates almost surely at the value drawn from the initial Born law. Infinite-time generalized eigenvectors are not required to be Hadamard states.

Here is the conditional two-point proof. Write $\Omega$ for the initial GNS vector. For every finite $t>0$ and every finite $y$, $F(a)=\exp(ya-ta^2)$ is Schwartz. Use its Fourier representation on **both** sides of the two fields. For real $s,r$, Wick differentiation of the quasifree Weyl characteristic functional gives, for a centered state,
$$
\langle\Omega,e^{isA}\Phi(x)\Phi(x')e^{irA}\Omega\rangle
=e^{-v(s+r)^2/2}\left[W_2(x,x')+
L_{s,r}(x)L_{s,r}(x')\right],
$$
where $W_2$ is the initial two-point distribution and
$L_{s,r}(x)=i s W_2(f,x)+i r W_2(x,f)$.
Indeed the two displayed fields either contract together or separately against the left and right exponential series, retaining their original order. The formula may first be differentiated with all fields smeared. A smooth initial coherent mean contributes its usual linear shift and a scalar phase. The once-smeared functions are smooth by the Hadamard wavefront condition, which has no pair with a zero covector at just one endpoint. The polynomial growth in $s,r$ permits Fourier integration with arbitrary spacetime derivatives of the smooth part on compacts. The singular term gets coefficient exactly $\omega(F(A)^2)$ and this cancels upon normalization. Thus the two-point difference is smooth for every signal value at every positive finite exposure, with the initial case immediate. Point splitting with the same Hadamard subtraction defines the renormalized stress tensor in each conditional state. This does not imply conservation across stochastic updates or solve gravitational backreaction.

## Localized choices and extensions

One can use finitely many mutually spacelike smearings with independent signals, replacing the exponent by a sum over labels and using their joint spectral law. The same argument gives finite Fourier integrals. One may also prescribe a sequence of causally ordered compact exposure zones with different, possibly noncommuting field smearings, each zone wholly earlier than the next and only finitely many encountered up to a surface. Multiply in causal order and use the conditional law at the start of each zone. The product of the Fourier representations on either side still gives a scalar Weyl expectation multiplying the original singular contraction and a polynomial in the once-smeared smooth functions. The scalar has modulus at most one. This proves the same regularity at every finite stage, including inside a zone. The exposure data are additional covariant inputs. No claim is made of a unique natural choice from the metric alone, or of a point-local relativistic noise coupling.
