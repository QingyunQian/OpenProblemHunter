# Finite-block microwave error bound above twice the coherent exponent with nine control symbols

Collective microwave readout using quantized return data, imperfect idler storage and a single photon-count threshold.

For quantized correlation-to-displacement combining I bound the finite-block symmetric error by $\exp(-ME)$ via one scalar mean-square distortion. Nine complex weight choices give $E>2.08$ times the matched coherent exponent at the stated parameter point. The receiver model requires collective storage and mixing, and the measured exponent remains open.

## Physical model

Use the established correlation-to-displacement architecture of arXiv:2303.18206. The change studied here is nearest-neighbor quantization before combining and a uniform bound avoiding any large-deviation approximation. Use photon-number units, a heterodyne result of variance one on vacuum and circular complex Gaussians. Let $s=N_S$, $B=N_B$, $k=\kappa$. The return occupancy is $B$ or $B+ks$. The phase-sensitive signal-idler covariance under presence has squared modulus $ks(1+s)$. Model storage by transmissivity $\eta$ and output-referred independent thermal noise $\nu$. Define

$$n_0=\eta s+\nu,\qquad g=\eta k s(1+s)/(B+1+ks),\qquad n_1=n_0-g.$$

Under presence divide the conjugated heterodyne outcomes (known phase corrected) by $\sqrt{B+1+ks}$ to obtain independent standard complex normals $Z_i$. Conditional idlers are thermal of occupancy $n_1$ displaced by $\sqrt g Z_i$. This follows by Gaussian conditioning, adding one to the return variance for heterodyne in normally ordered units and subtracting covariance squared over that variance. Under absence the controls have a different distribution but the idlers remain independent thermals of occupancy $n_0$ regardless of controls.

## Quantization lemma

Take the nearest complex alphabet point $w_i$ to $Z_i$, including zero in the alphabet. Use one row $w^\dagger/\|w\|$ of a passive idler mixer, choosing any unit row when all entries vanish. The row normalization is computed from the symbols. The conditional displacement energy satisfies

$$A\ge g\sum_i Y_i,\quad Y_i=2\Re(\bar w_i Z_i)-|w_i|^2=|Z_i|^2-|Z_i-w_i|^2.$$

Indeed maximizing $2\Re(\alpha^*w^\dagger Z)-|\alpha|^2\|w\|^2$ over $\alpha$ gives $A/g$ for nonzero $w$. Hence $0\le Y_i\le|Z_i|^2$, $EY_i=\mu$ equals one minus quantizer distortion and $EY_i^2\le2$. Any lower bound on $\mu$ works.

For count $N$ in that output under presence and $0<z<1$, set $D=1+n_1(1-z), h=(1-z)/D$. Integrating the Poisson generating function against a circular Gaussian of variance $n_1$ around the displacement gives $E[z^N\mid Z]=D^{-1}e^{-h A}$. Independence and $e^{-x}\le1-x+x^2/2$ on the positive half-line give $Ez^N\le e^{-MR}$ with $R=hg\mu-(hg)^2$.

## Integer decision and comparison

For $R>0$ put $L=\log(1+1/n_0)$ and decide presence at $N\ge K=\lceil MR/(L-\log z)\rceil$. The geometric false-alarm tail is $e^{-LK}$. The miss probability is at most $z^{-(K-1)}e^{-MR}$. Both are bounded by $\exp[-M R L/(L-\log z)]$ without a prefactor. Thus the claimed $E=RL/(L-\log z)$ controls all block lengths.

For a Cartesian ternary alphabet with levels $0,\pm a$ per quadrature, Gaussian tail integration gives $\mu=4a e^{-a^2/4}/\sqrt\pi-2a^2{\rm erfc}(a/2)$. At $a=.85$ use .809 rounded down. Take $s=.001,B=100,k=.01,\eta=.96,\nu=.0001,z=.1$. The equal-noise coherent benchmark is $C=ks/(\sqrt{B+1}+\sqrt B)^2$. For clarity, thermal eigenvalues are $(1-r)r^j$ with $r=B/(B+1)$. Normalizing the two fractional powers gives thermal ratios $r^\alpha,r^{1-\alpha}$. Their displaced overlap divided by the zero-displacement overlap is the Gaussian factor with exponent $ks(1-r^\alpha)(1-r^{1-\alpha})/(1-r)$, maximized at half by AM-GM. This yields $C$. The check gives $E/C>2.08$ and error below .0057 at $M=10^8$.

With ideal storage, fine alphabets giving $\mu\to1$, $B\to\infty$, $s\to0$ and $z\to0$ slowly enough that $|\log z|=o(L)$, the bound approaches four times $C$. Finite alphabet size alone does not make the required low-loss collective mixer practical. Return noise, memory noise, mode mismatch and control latency require calibration. A measured scaling claim must estimate both error frequencies over multiple block lengths with confidence intervals.

## Sources

[Physics Commons PC-12691](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12691) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/634.json)

Background abstract — Quantum Illumination and Quantum Radar: A Brief Overview (https://arxiv.org/abs/2310.06049)

Receiver architecture — https://arxiv.org/abs/2303.18206
