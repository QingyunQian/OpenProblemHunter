# A uniform finite-window coherence gap for a noisy squared-position slit

Distinguishing the conditioned screen law from the corresponding incoherent branches with finite homodyne acceptance and readout blur.

A Gaussian quadratic instrument admits a finite herald interval with probability above 0.003 and a conservative observed cosine contrast gap above 0.045 from sign dephasing. The proof keeps the quartic wavefunction without a two-Gaussian slit approximation. Realizing the instrument remains open.

## Model

Use half a sphere diameter as the length unit. Prepare a pure centered packet of unit position standard deviation and compensate its known quadratic phase. Use the real square-root instrument with readout $y$ distributed at fixed $x$ as a normal of mean $x^2$ and standard deviation $w=.1$. Accept $|y-1|\le.01$. The unnormalized amplitude is

$$f_y(x)=\exp[-x^2/4-(x^2-y)^2/(4w^2)],\quad N_y=\int f_y^2.$$

The outcome density is $N_y/(2\pi w)$. The lobes peak near $\pm1$ since $x^2=y-w^2/2$. No which-sign information is assumed to escape during measurement. Compare to the state dephased between the positive and negative half-lines, allowing arbitrary relative weights of the two normalized cuts.

## Finite-window bound

Use a compensating thin lens followed by free flight, so the measured density in scaled screen coordinate $k$ is the Fourier intensity (the lens cancels the input Fresnel phase). Score every accepted shot by $\cos(2k)$. Plancherel gives mean $\int f_y(x-1)f_y(x+1)dx/N_y$. On $|x|\le.04$, each squared-position mismatch is at most .0916. Hence the numerator is at least

$$B=.08\exp[-1.04^2/2-.0916^2/(2w^2)]>.030.$$

Cauchy-Schwarz gives $N_y\ge B$, and a better acceptance bound follows from both lobes. For $j=1,\ldots,5$ set $r_j=.02j$. The shells $r_{j-1}<||x|-1|\le r_j$ with $r_0=0$ have total length .08 each. Hence $N_y\ge H=.08\sum_j \exp[-(1+r_j)^2/2-(2r_j+r_j^2+.01)^2/(2w^2)]$. The acceptance probability is at least $.02H/(2\pi w)$. Moreover $|x^2-y|\ge\sqrt{y}\,||x|-\sqrt{y}|$, so $N_y\le2\sqrt{2\pi}w/\sqrt{.99}$. These give uniform bounds before pooling homodyne outcomes.

On either cut a contributing pair must include a point with $|x|\ge2$. There $|x^2-y|\ge2.99$. Its squared-amplitude tail integral on the cut is at most $\sqrt{2\pi}\exp[-2.99^2/(2w^2)]$. Cauchy-Schwarz and cut norm squared $N_y/2$ bound the absolute incoherent score by the square root of twice this tail bound divided by $B$ inside the root. This is below $10^{-90}$.

An independent symmetric screen blur with cosine transfer at least .8 therefore leaves a gap above .045. A trace-distance error of .005 in each of the two normalized models costs at most .02 of the gap. A finite detector field can assign zero outside and charge the outside probability to the error budget. This comparison targets mixtures of the measured lobes. Unknown nonquadratic phases, uncontrolled sign leakage or other sources of periodic modulation require independent bounds.

## Sources

[Physics Commons PC-8817](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8817) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/440.json)

Background abstract — Testing the limits of quantum mechanical superpositions (https://arxiv.org/abs/1410.0270)
