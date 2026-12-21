# All-trial spin-singlet parity law with asymmetric atom loss and a sharp scaling limit

Collective readout efficiency for a pair of fixed-size spinor condensates in the symmetric spin singlet.

The full parity correlation including every missed atom reduces to a two-by-two characteristic polynomial. At losses $\lambda_A/N,\lambda_B/N$ and angles $u/N$ it converges to an explicit asymmetric hyperbolic-sinc law. With 100 atoms per cloud, efficiency .9995 and four specified axes it gives CHSH above 2.24, conditional on the model and awaiting experiment.

## Fixed local assignment

Take two condensates of $N$ two-level atoms each in the spin-$N/2$ singlet. Use a local coherent rotation and parity of the detected down count, multiplying Bob's output additionally by $(-1)^N$. Every missed atom contributes +1 to the raw product. Include trials with no detections. The planning model assumes independent state-independent atom detection probabilities $\eta_A,\eta_B$. Locality of CHSH does not require these probabilities to be trusted.

The effective parity operator is the restriction to the symmetric space of the tensor power of $(1-\eta)I+\eta\,\mathbf a\cdot\sigma$. Write $\ell_i=1-\eta_i$. The singlet is the normalized maximally entangled vector paired with spin reversal on Bob, as seen from its alternating Dicke coefficients. The identity $\langle\Phi|A\otimes B|\Phi\rangle={\rm tr}(AB^T)/(N+1)$ and spin reversal of the Pauli matrices give

$$E_N(\theta)=\frac{{\rm tr}\,{\rm Sym}^N M}{N+1},\quad M=(\ell_A I+\eta_A\mathbf a\cdot\sigma)(-\ell_B I+\eta_B\mathbf b\cdot\sigma).$$

Here $\theta$ is the angle between the directions. Symmetric powers multiply and triangularization gives the trace $\sum_{j=0}^N r_+^j r_-^{N-j}$ for the roots of

$$r^2-2(\eta_A\eta_B\cos\theta-\ell_A\ell_B)r+(2\eta_A-1)(2\eta_B-1)=0.$$

This remains valid at a repeated root. The sign on Bob is fixed at preparation, with no sorting on detected totals.

## Scaling law

For $\ell_i=\lambda_i/N,\theta=u/N$, direct expansion gives

$$r_\pm=1+[-\lambda_A-\lambda_B\pm w]/N+o(1/N),\quad w^2=(\lambda_A-\lambda_B)^2-u^2.$$

Thus the normalized sum converges by a Riemann integral to $e^{-\lambda_A-\lambda_B}\sinh(w)/w$ with value by continuity at zero. The loss imbalance survives even at fixed sum. For equal losses choose coplanar directions $0,2u/N$ versus $u/N,-u/N$. The limiting violation holds exactly when

$$e^{-2\lambda}|3\,{\rm sinc}(u)-{\rm sinc}(3u)|>2,$$

using unnormalized sinc. At $u=1.05$ the critical mean number of missed atoms per site is about .108. The code checks the finite value by a Dicke-space calculation at small $N$ and a root sum at large $N$. For $N=100$ an independent probability $f$ of flipping each final parity further multiplies the predicted score by $(1-2f)^2$. At $f=.02$ the score still exceeds two. State production, independent settings and acquisition of separated-cloud statistics remain experimental requirements.

## Sources

[Physics Commons PC-13947](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13947) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/697.json)

Background abstract — Bell correlations in a split two-mode-squeezed Bose-Einstein condensate (https://arxiv.org/abs/2101.06190)
