# Exact maximin information fraction for simultaneous three-axis homodyne collection

Sharing scattered-light modes between continuous displacement records of the same Lorenz–Mie sphere.

For any complex displacement derivative matrix and recoil metric I give an exact semidefinite program, a dual trace-norm formula and a passive mode construction attaining the optimum worst-direction homodyne information. Incompatible axes can cost a factor of two even at complete collection. For a centered sphere under focused linear polarization, reflection symmetry gives exact simultaneous attainability on complete coaxial cones. For silica with both NAs 0.75, both cones together and radius half a wavelength the ideal joint fraction is approximately 0.4191. Actual cooling still requires a feedback experiment.

## Model

Whiten three real displacements by a positive reference Fisher matrix (e.g. the full scattering information used for recoil calibration). After optical collection and known losses let $D$ be the complex matrix of coherent-field derivatives in these coordinates. Only the span of the three columns is needed. Use vacuum quadrature variance $1/2$ and quadrature mean $\sqrt2\Re\alpha$. The design allows passive mixing, vacuum auxiliaries and a real homodyne record at each output. It covers coherent scattering linearized about equilibrium with arbitrary multipole amplitudes.

Let $U$ be the output isometry on the collected span. The real Fisher matrix is

$$F=4\Re(UD)^T\Re(UD)=2\Re(D^\dagger D+D^T S D),\qquad S=U^T U.$$

Here the first transpose acts on the real matrix. Exactly the complex symmetric contractions occur. Necessity follows from isometry. Conversely factor $S=V^T\operatorname{diag}(s_i)V$ by unitary Takagi factorization. Stack $\operatorname{diag}\sqrt{(1+s_i)/2}$ above $i\operatorname{diag}\sqrt{(1-s_i)/2}$ and multiply on the right by $V$. Completing these orthonormal columns to a unitary gives physical mixing. Local oscillator phases are absorbed into its rows.

## Exact joint optimum

Maximize $t$ subject to $F\succeq tI$, $S=S^T$ and the block matrix with identity diagonal and upper off-diagonal block $S$, lower block $S^\dagger$, positive semidefinite. These are real-linear matrix inequalities after realification. Equivalently,

$$t_*=\min_{Y=Y^T\succeq0,\ {\rm tr}Y=1}\left(2\,{\rm tr}(Y\Re D^\dagger D)+2\|D Y D^T\|_*\right),$$

where $Y$ is real and the star denotes sum of singular values. Indeed the smallest eigenvalue minimizes the trace pairing over this compact convex set. Exchange min and max by the bilinear minimax theorem. The inner pairing maximizes $\Re{\rm tr}(S D Y D^T)$ over symmetric contractions. The trace norm bounds it and the Takagi basis of the symmetric product gives an attaining symmetric unitary by conjugating the phases. This also supplies analytical upper certificates without optimizing physical beam splitters.

Choosing $S=0$ guarantees half the full collected Fisher matrix. In the two-complex-mode example $D=\tfrac12[(1,i,0),(0,0,1)]$ written by rows, each axis alone has unit information. For $Y=\operatorname{diag}(1/2,1/2,0)$ the symmetric product vanishes. Thus $t_*=1/2$ exactly. The single-axis efficiencies cannot all be used simultaneously.

## Interface to cooling

For a stipulated rotating-frame scalar quadrature model with diffusion $D_0(1+\xi)$ and observation gain $\sqrt{4D_0\eta}$ in unit white noise, the steady filtering variance solves $4D_0\eta P^2=D_0(1+\xi)$. For two equally controlled quadratures the occupation floor in the ideal zero-delay mean-cancellation limit is $P-1/2$. Sub-unity occupation then requires $\eta>(1+\xi)/9$. In this model with common normalized excess diffusion the joint information bound can be used as a design test after whitening the records. If recoil and imprecision are correlated, modes overlap dynamically or control power is finite, the full filtering and actuation model must replace that illustration. The following calculations test discrete radii in this ideal model.

## Sources

[Physics Commons PC-7330](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7330) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/366.json)

Scattering model and parameters — Quantum theory of light interaction with a Lorenz-Mie particle: Optical detection and three-dimensional ground-state cooling (https://arxiv.org/abs/2212.04838)

## Relation to Gaussian displacement estimation

The Holevo cost bounds a locally unbiased weighted **covariance** risk. For a Gaussian shift it can be attained with a joint Gaussian measurement using auxiliary noise for the noncommuting observables. See [Sec. 3.2 of the multiparameter review](https://arxiv.org/abs/2001.11742). Weak commutativity in the sense of [Ragy, Jarzyna and Demkowicz-Dobrzański](https://arxiv.org/abs/1608.02634) reduces here to $\Im D^\dagger D=0$, since the horizontal coherent-state tangent Gram matrix is $D^\dagger D$. In this case choose an isometry sending the columns to a real square root of their Gram matrix and homodyne those modes. Conversely equality of the entire classical and quantum matrices requires the imaginary part of the output derivative matrix to vanish, so the input Gram matrix is real.

Neither this compatibility criterion, the half-information example nor generic Gaussian attainability is claimed as new. The result supplied here is a direct receiver-design formulation for the smallest normalized **Fisher eigenvalue** in the stated passive class. It gives an explicit polar factorization of the feasible set via the symmetric contraction, a dual design-weight certificate computed directly from the optical field, and a realization with at most twice the complex signal rank in output ports. For nonsingular Fisher information the inverse objective is the largest covariance eigenvalue of efficient linear estimation in the output Gaussian shift. We claim no improvement over the unrestricted Holevo bound or priority for the general estimation principles.

## Centered sphere with focused illumination

Use the single-beam geometry in [arXiv:2212.04838, Table I, Eq. (27) and Fig. 4](https://arxiv.org/abs/2212.04838). For incident direction $s$ integrate the transverse vector

$$
E(s)=\sqrt{s_z}\exp[-(1-s_z^2)/(10\,{\rm NA}_L)^2]
(\cos\phi\,e_\theta-\sin\phi\,e_\phi)
$$

over the positive focusing cap with solid-angle measure. Only a common scalar has been suppressed. For output direction $u$ put $h=(s\times u)/|s\times u|$. The response at unit wavenumber is
$$
H_j(u)=i\int (s_j-u_j)\left[S_1hh^T+S_2(h\times u)(h\times s)^T\right]E(s)\,d\Omega_s.
$$
Translation contributes the phase $\exp(ik(s-u)\cdot x)$. The incident field itself is independent of displacement. Thus the sum over incoming directions precedes squaring, and common factors including $k$ cancel on normalizing each column by twice its full-sphere norm. The code uses ordinary nonmagnetic Mie coefficients for $m=\sqrt{2.07}$, $x=2\pi R/\lambda$ and outgoing Hankel functions. For $c=u\cdot s$ the functions $S_1,S_2$ sum $(2l+1)/(l(l+1))$ times $a_l\pi_l+b_l\tau_l$ and $b_l\pi_l+a_l\tau_l$ respectively, with $\pi_1=1$ and $\tau_l=lc\pi_l-(l+1)\pi_{l-1}$.

**Exact symmetry test.** Under either transverse coordinate reflection $J$ the illumination transforms by $E(Js)=J_{xx}JE(s)$. The Mie dyadic transforms by conjugation with $J$ (both axial signs cancel). Hence $H_j(Ju)=J_{xx}J_{jj}JH_j(u)$. For any different pair of axes a reflection flips exactly one of their coordinate signs. On any reflection-invariant collection domain the complex off-diagonal inner products therefore vanish, including on the full sphere. This proves that the separate column normalization whitens the reference, and that we can use the three normalized collected columns as receiver modes. The weakest axis projector in the dual is a matching upper bound. The joint optimum is **exactly the minimum of the three single-axis efficiencies** in this geometry. A column of zero norm gives zero worst-direction efficiency. This argument needs both polarizations, symmetry-preserving collection and ideal access to the modes.

The backward port L collects about negative z with the focusing NA. The forward port R collects about positive z with NA 0.75. LR uses both disjoint ports. The following values use NA 0.75 on each side.

| Radius / wavelength | Port | x | y | z | Joint |
|---|---|---:|---:|---:|---:|
| 0.10 | L | .15362 | .07551 | .53097 | .07551 |
| 0.10 | R | .10304 | .09746 | .00235 | .00235 |
| 0.10 | LR | .25666 | .17297 | .53331 | .17297 |
| 0.25 | LR | .29331 | .22133 | .27199 | .22133 |
| 0.50 | L | .02960 | .05938 | .34659 | .02960 |
| 0.50 | R | .50043 | .51051 | .07251 | .07251 |
| 0.50 | LR | .53003 | .56988 | .41910 | .41910 |
| 1.00 | LR | .46237 | .45516 | .33900 | .33900 |

At half a wavelength the two-port prediction crosses $1/9$ while both individual ports fall short. Uniform downstream power transmission must exceed about 0.2651 there at zero excess diffusion. Reducing the focusing aperture to 0.10 while retaining the same forward lens gives just 0.10365 for LR at that radius. These are samples, with no claim about all intervening radii, trap stability or realized occupation.

[Program](sphere.py) · [All 30 configurations and two further solver tests](../sphere_output.txt). Quadrature uses Gauss–Legendre in direction cosine and periodic trapezoids in azimuth. Incoming grids 10 by 32 and 16 by 48, outgoing per region 18 by 8 and 26 by 12, with multipole caps 24 and 33, give the reported coarse/fine differences. These differences are convergence checks, not certified error bounds. The general solver compresses to the span of the derivatives and returns a feasible lower design and upper weight after projection up to floating-point error. The two values are independently checked against the symmetry result for each cone. The code also tests a lossless partial-wave identity and transverse output.
