# How source discreteness can separate binary rate, mass scale and evolving scatter

[PC-14509 · Redshift evolution of supermassive black hole binaries from pulsar timing and galaxy maps](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14509) · Partial result

## Ideal tomographic limit

Take a narrow redshift, host stellar mass and frequency bin. Condition on large-scale density and remove clustering terms, so the remaining sources form a marked Poisson process. Use circular quadrupole radiation. At fixed frequency the strain squared scales as chirp mass to $10/3$, and time per log frequency as chirp mass to $-5/3$ from the chirp equation. Write chirp mass as $M q^{3/5}/(1+q)^{1/5}$ for primary mass $M$ and ratio $q$. Assume a lognormal *merger* mass law with log mean $\mu$ and variance $v$, independent of mass ratio. Redshift, frequency, orientation and mass-ratio moments go in known factors $A_j$. For example the mass-ratio factor is the expectation of $[q^{3/5}/(1+q)^{1/5}]^{(2j-1)5/3}$. Assume no mass-dependent subtraction or use a population complete in the modeled range.

For connected source cumulants $\kappa_j$ of intensity, expanding the log characteristic function $\int(e^{itI}-1)d\Lambda$ of the Poisson sum gives
$$L_j=\log(\kappa_j/A_j)=\log R+x_j b\mu+\tfrac12x_j^2 b^2 v,\qquad b=5/3,\quad x_j=2j-1.$$
$R$ is the rate factor. The mean traces the galaxy cross signal under a fixed bias and the second cumulant sets the Poisson angular power. This grants separate shell shot powers, stronger than a single sky-integrated auto spectrum.

At fixed $L_1,L_2$ a variance increment $h$ can be hidden by $\Delta\mu=-2bh$ and $\Delta\log R=3b^2h/2$. Extra frequencies with identical mass scaling cannot help. This is exact per shell or for evolution between two shells. With many shells the distinct functions $z$ and $\log(1+z)$ can already help if their functional forms are imposed globally.

## A third statistic and a design threshold

With a connected shot bispectrum normalized for the same mask, let $D=L_3-2L_2+L_1$. Then
$$v=D/(4b^2),\quad \mu=(L_2-L_1-D)/(2b),\quad \log R=(15L_1-10L_2+3L_3)/8.$$
For fixed host mass and two redshifts the differences of the last two quantities divided by $(z_2-z_1)\ln10$ and $\log[(1+z_2)/(1+z_1)]$ estimate the respective slopes $\nu,\xi$ in the question. A negative $D$ beyond uncertainties rejects this simplified population law.

Let $w=(15,-10,3)/8$ and $C$ be the error covariance of the difference in log cumulants. Include common sky fluctuations, template leakage, foreground and pulsar noise. For Gaussian summary errors and a flat location prior a conservative three-standard-deviation separation of two predicted rate contrasts requires a gap greater than $3\sqrt{w^TCw}+\sum |w_i|d_i$ if the differential log corrections can shift by at most $d_i$ relative to the null. With independent 0.05 log errors per cumulant per shell and $d_i=0.02$, the code computes this threshold. Non-Gaussian sampling calls for calibrating the projected quantile directly. A forecast using only a Gaussian sky covariance misses the connected moments through order six in the bispectrum variance.

## Scope

This is a shell-level identifiability and design result. It requires known or bounded mass-ratio moments, response and selection. The added third cumulant needs information beyond the specified two-point summaries, and no PTA reach or actual detection is claimed.

## Sources

- [Sah and Mukherjee, A formalism of nano-Hertz gravitational waves and galaxy cross-correlation](https://arxiv.org/abs/2407.11669)
