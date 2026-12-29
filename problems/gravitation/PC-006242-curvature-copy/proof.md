# Flat electrostatic copies of vacuum developments and a chiral curvature square

## 1. What is mapped

Use Lorentzian signature, zero cosmological constant and vacuum. Mark a Cauchy hypersurface and spatial coordinates. Take a simply connected open set $U\subset\mathbb R^3$ and a positive harmonic function $\Phi$ with its additive normalization specified. On flat $\mathbb R\times U$ use
$$A=4(\Phi-1)\,dt.$$
Then $dF=0$ and $\partial_\mu F^{\mu\nu}=0$ for $F=dA$ precisely when $\Delta\Phi=0$. Work in the indicated gauge or equivalently use the field strength and a value at one point or at infinity. This field embeds in a fixed one-dimensional subalgebra of ordinary Yang–Mills.

On the gravitational side take
$$h_{ij}=\Phi^4\delta_{ij},\qquad K_{ij}=0.$$
The momentum constraint vanishes and the Hamiltonian constraint is $R(h)=-8\Phi^{-5}\Delta\Phi=0$. By the vacuum Cauchy theorem these are data of an exact maximal globally hyperbolic development, unique up to marked isometry. Conversely every such marked vacuum development gives back the electrostatic field. This proves a solution correspondence with nonlinear evolution supplied by the Cauchy theorem. It need not identify the two time translations.

With the convention in which the initial electric Weyl tensor is $E_{ij}={}^{(3)}R_{ij}$ at $K=0$, the magnetic Weyl tensor vanishes there by Codazzi. Write $v=d\Phi$ and take trace-free parts in $\delta$. Conformal transformation gives the entire free curvature on the slice,
$$E=-2\Phi^{-1}\partial v+6\Phi^{-2}(v\otimes v)_{\rm TF}.$$
Take $U$ punctured at finitely many distinct points $a_\alpha$,
$$u_\alpha=c_\alpha/|x-a_\alpha|,\quad c_\alpha>0,\quad
\Phi=1+\sum_\alpha u_\alpha,\qquad v_\alpha=du_\alpha.$$
Separate the individual fields by their poles with the decay condition. The Coulomb identity
$\partial^2 u_\alpha=3(v_\alpha\otimes v_\alpha)_{\rm TF}/u_\alpha$
gives
$$
 E=6\left[\frac{v\otimes v}{\Phi^2}
     -\sum_\alpha\frac{v_\alpha\otimes v_\alpha}{\Phi u_\alpha}\right]_{\rm TF}. \tag{1}
$$
Only products of source-free flat field strengths and harmonic scalar data occur. In coordinate components $v_{\alpha i}=F^\alpha_{it}/4$. The cross terms are essential. In an orthonormal gravitational frame the right hand side acquires $\Phi^{-4}$. Together with $B=0$ this fixes the initial Weyl tensor. This is a Cauchy version of Weyl doubling with several copies.

For one centre $c=m/2$ the data are the isotropic Schwarzschild bridge. On the outer end use the usual Schwarzschild identification with areal radius $R=r(1+m/(2r))^2$ for gravity. The flat field on its own radial coordinate is the Coulomb field with potential $2m\,dt/r$, exactly the Schwarzschild Kerr–Schild single copy up to adding the exact form $\pm 2m\,d\log r$ on the flat side. No identification of isotropic and areal metric components is implied. Equation (1) in the orthonormal frame gives eigenvalues $(-2,1,1)m/R^3$.

## 2. A nonsymmetric test

Take the coordinate unit vectors for centres and strengths $1,2,3$. At $x=0$ one has $\Phi=7$, $v=(1,2,3)$ and
$$49 E=\begin{pmatrix}20&12&18\\12&-4&36\\18&36&-16\end{pmatrix}.$$
The determinant of $E$ is $-16/343$ and its characteristic discriminant is $105629184/40353607$. Raising with $h$ just rescales the matrix there. Thus $E+iB$ has three distinct nonzero eigenvalues on a patch and the development is Petrov I near the point. In particular it cannot have the ordinary single flat-background vacuum Kerr–Schild form there. For that ansatz with nonzero Kerr–Schild scalar, vacuum contraction in the null direction gives geodesicity and the geodesic null direction is a repeated principal null direction.

A spacetime Killing field gives a spatial Killing field $X$ and a lapse $N$ satisfying $D_iD_jN=N R_{ij}$ on the time-symmetric slice by the Killing initial-data equations. In three dimensions conformal flatness and scalar flatness imply $D_k R_{ij}=D_i R_{kj}$ by vanishing Cotton tensor. Differentiate the lapse equation, antisymmetrize the first two derivatives and use the three-dimensional Ricci decomposition. In an orthonormal Ricci eigenbasis with eigenvalues $\lambda_i$ the $kii$ components, $k\ne i$, give
$$(2\lambda_i+\lambda_k)D_k N=0.$$
Indeed the commutator on the gradient contributes $-(\lambda_k+\lambda_i)D_kN$, while the differentiated right side gives $\lambda_i D_kN$. Distinct eigenvalues force the gradient to vanish throughout this patch. The lapse equation then gives $N=0$.

The Euclidean conformal Killing field $X$ is a translation plus rotation, dilation and special conformal terms. This local formula follows by differentiating the conformal Killing equation twice, which makes the conformal factor affine. If $\mathcal L_X\delta=2\sigma\delta$, the identity $2X\Phi+\sigma\Phi=0$ extends analytically to the connected punctured domain. At infinity $X=O(r^2)$ and $\partial\Phi=O(r^{-2})$, so the linear part of $\sigma$ vanishes. Then $X=O(r)$ forces its constant part to vanish as well. The leading directional singularity at each pole forces $X(a_\alpha)=0$. A Euclidean Killing field fixing three noncollinear points is zero. Thus both pieces vanish locally. The Killing equation fixes the normal derivative and Killing transport gives vanishing in spacetime.

## 3. A complementary spacetime copy for general vacuum metrics

Use the complex chiral spin connection $A^i$ on the self-dual bundle, locally with orthogonal gauge group $SO(3,\mathbb C)$ on the **physical** conformal manifold. Work in a chiral basis $\Sigma^i$ with
$\Sigma^i\wedge\Sigma^j=\delta^{ij}\Omega$
for the corresponding fixed complex multiple of the oriented volume form. Normalize the curvature components using the corresponding rotation generators. In standard chiral curvature block conventions
$$F^i=\Psi^i{}_j\Sigma^j,\qquad \Psi^T=\Psi,\quad {\rm tr}\,\Psi=0.$$
This is the vacuum curvature decomposition. The mixed block is trace-free Ricci and the trace is proportional to scalar curvature. Thus $*F=iF$ (choose this chirality) and $D_A*F=iD_AF=0$ by Bianchi. This is the full Yang–Mills equation including $A\wedge A$. The conjugate sector gives the real Lorentz connection interpretation.

On a patch with $\det\Psi\ne0$ form
$$X^{ij}=\frac{F^i\wedge F^j}{\Omega},\qquad
M=\frac{X-\tfrac12 {\rm tr}(X)\,I}{s},\qquad s^2=\det X.$$
Use the continuous branch $s=\det\Psi$ fixed at one point. Then $X=\Psi^2$ and the trace-free cubic Cayley–Hamilton identity gives $M=\Psi^{-1}$. As a bilinear curvature kernel on bivectors in these conventions,
$$
 C^+ = \sum_{ij}\Psi_{ij}\,\Sigma^i\otimes\Sigma^j
     =\sum_{ij}M_{ij}\,F^i\otimes F^j . \tag{2}
$$
The normalization of $C^+$ here means lowering the chiral curvature block in the indicated basis. Include the conjugate to obtain the real curvature. Both the coefficient and the three forms $\Sigma=MF$ are determined by gauge data, volume and branch. Orthogonal frame changes cancel. No Weyl tensor is needed as auxiliary data on the right.

An inverse test makes the restricted image clear. From a connection and volume with invertible $X$, require $M$ invertible, $\Sigma=MF$ simple as above and defining a real Lorentzian tetrad with the prescribed orientation and volume, $D_A\Sigma=0$, and $\operatorname{tr}(M^{-1})=0$. Compatibility identifies $A$ with the chiral Levi-Civita connection. The twelve equations for the difference $a$ are $\epsilon^i{}_{jk}a^j\wedge\Sigma^k=0$. Apply the Hodge star to obtain $\epsilon_{ijk}J_k a_j=0$ with normalized chiral endomorphisms $J_iJ_j=-\delta_{ij}+\epsilon_{ijk}J_k$. The first two equations express $a_2,a_1$ in terms of $a_3$ and the third gives $2a_3=0$ up to sign. Thus the curvature has purely chiral symmetric trace-free block, so Ricci vanishes. Conversely the construction verifies these tests for vacuum metrics. Invertibility is open and holds at the example above.

The chiral prescription needs no Killing fields or Petrov restrictions for the Yang–Mills equation itself. Formula (2) requires nonsingular chiral curvature. It is a curved-space matrix doubling with the chiral compatibility restriction. It does not imply a flat-background local Yang–Mills formula for every vacuum wave, a BCJ amplitude identity or an inverse for arbitrary Yang–Mills solutions.
