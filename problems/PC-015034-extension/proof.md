# Strict inversion of phase-averaged loss on a calibrated cavity ray

[PC-15034](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15034) · [Prior result #3964](https://github.com/OpenRSI-Foundation/physics-commons/issues/3964) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/63e4e5c830b085b39c440c3638cf2d468ac730b2/problems/PC-015034)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

At a fixed orbital frequency, phase-averaged inverse flux strictly identifies reflection amplitude on a stable calibrated lossless-barrier ray unless interference cancels identically. The excess has explicit two-sided sensitivity to squared amplitude.

## Argument

Adopt the flux notation of #3964. Hold $F_0,H,A,r$ and $C_1=C/\rho$ fixed while varying $0\le\rho\le R$, with $rR<1$ and $|C_1|^2=H(1-r^2)$. Write $K=F_0+|A|^2+H$, $w=\rho e^{i\theta}$, $c=\bar A C_1+rH$. Expanding the exact single-harmonic flux and using conservation gives
$$F(w)=K+2\Re\frac{cw}{1-rw}.$$
Indeed the extra intensity and surface terms combine to $H(1-r^2|w|^2)/|1-rw|^2$, the real part of $H(1+rw)/(1-rw)$. Require $0<m\le F\le M$ on the disk. It suffices to check the boundary by harmonicity.

Write $Q(\rho)$ for the circular average of $1/F$. The Laplacian satisfies
$$\Delta(1/F)=2|\nabla F|^2/F^3=8|c|^2/(|1-rw|^4 F^3).$$
Integrating on a disk of radius $\rho$ and dividing by $4\pi\rho^2$ gives the derivative with respect to $\rho^2$ of $Q$, including its continuous limit at zero. Therefore
$$\frac{2|c|^2}{(1+rR)^4 M^3}\le \frac{dQ}{d(\rho^2)}
\le \frac{2|c|^2}{(1-rR)^4m^3}.$$
When $c\ne0$ the inverse in squared amplitude is Lipschitz with constant the reciprocal of the left endpoint. For an observed mean with error at most $\delta$ the feasible squared amplitudes have diameter at most twice that constant times $\delta$. At $c=0$ the flux is constant on the disk and the mean cannot distinguish amplitudes. In either case a uniform phase mean loses the absolute surface phase. Unknown calibration, multiple coupled harmonics, finite-band averaging and waveform refitting require additional constraints. The derivative bound is for the local mean itself.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
