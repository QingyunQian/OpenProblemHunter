# PC-15947 · Outgoing vortex resonances and reflection in a matched infinite channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15947) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10420#issuecomment-8160110873) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/755fb29a02d23375a0342b71bd34034a55d46a39/problems/PC-015947)

## An annular vortex segment coupled to an infinite waveguide

I withdraw the earlier 5.29 gain and the port-pole fits as estimates of vortex scattering. The measured field here has no rank-one drive, external port loss or outer wall. The physical exterior is specified because a region of spatially uniform absorption continued to infinity would complicate incoming normalization.

Use units $\hbar=M=gn=1$, $R=13$, winding $L=22$, gap 0.10 and $\Delta=\sqrt{1+0.10^2}$. Set $a(r)=s^2(3-2s)$ with $s=\mathrm{clip}((R+w-r)/5,0,1)$ and $w=20$ unless specified. After radial $\sqrt r$ rescaling the two-component model on $r>R-5$ has a fixed inner field and generator
$$
M=\begin{pmatrix}H&1\\-1&-H\end{pmatrix}+(W-iK)I,\qquad
H=\Delta-\tfrac12\partial_r^2+a(m^2-1/4)/(2r^2),
$$
$$
v=-a\sqrt{\Delta}R/r,\quad W=amL/r^2-i(v\partial_r+v'/2),\quad
K=a[\gamma+0.55 e^{-(r-R+5)/1.2}].
$$
Thus the interior is the former vortex flow without the coupler. The final five units of the transition to the lossless cylindrical channel are an engineered interpolation of the linear coefficients. Changing $w$ changes the scatterer. I assume this linear model directly, with no claim of a global nonlinear pump construction in the transition.

## Exact discrete outgoing condition

Use centered differences of spacing $h$, including the anticommutator average $-i(v_j+v_{j+1})/(4h)$ on forward bonds. The homogeneous lead starts at the matching site $N$ at $R+w$ and extends indefinitely. Write $\lambda_\pm=\pm\sqrt{1+\omega^2}$, $U_\pm=(1,\omega-\lambda_\pm)^T$. Direct substitution in the lead gives
$$
(z_\pm+z_\pm^{-1})/2=1-h^2(\lambda_\pm-\Delta).
$$
For real positive frequencies tested, pick $z_+$ with positive imaginary part (outgoing positive group velocity), and $0<z_-<1$. The other propagating root gives incidence. Define
$$
\psi_{N+j}=U_+z_+^{-j}+U\,\mathrm{diag}(z_+,z_-)^j c,\qquad j\ge0.
$$
The reflection amplitude $r(\omega,m)=c_+$ compares identical spinors of opposite velocity, so the reflected to incident flux ratio is $|r|^2$.

Let $A=M_{1:N}-\omega I$ denote the truncated matrix, $E$ insert a spinor at the last site, $B=\mathrm{diag}(-1,1)/(2h^2)$ and $J=E^TA^{-1}EBU$. Since $\psi_N=-J(z_+^{-1}e_++\mathrm{diag}(z)c)$, one solves
$$
G c=-U_+-J_+/z_+,\qquad G=U+J\mathrm{diag}(z).
$$
Analytically continue these roots locally off the real axis for outgoing modes with time convention $e^{-i\omega t}$. At regular points of the elimination, $\det G=0$ is the outgoing homogeneous condition. The search is local. To distinguish visible resonances from a canceled determinant zero I compare $\pm\epsilon r(p\pm\epsilon)$ on the two sides of each reported pole at $\epsilon=2\times10^{-7}$.

## Results

At $m=2,\gamma=0.035$, the two continued frequencies and reflection at $\omega=0.11$ are as follows.

| h | first pole | second pole | r |
|---|---|---|---|
|0.1|0.260835−0.066635i|0.328083−0.074616i|−0.463313−0.753706i|
|0.05|0.260825−0.066616i|0.327833−0.074606i|−0.463307−0.753653i|
|0.025|0.260823−0.066611i|0.327771−0.074605i|−0.463305−0.753639i|

The last mesh gives residues about $0.17766+0.03337i$ and $0.21992+0.01591i$ with two-sided differences below $5\times10^{-6}$. Adding ten exactly homogeneous sites shifts $r$ by the expected factor $z_+^{20}$ within $2\times10^{-8}$ at eight frequencies on each of four meshes.

On the 130-point grid $0.11,0.12,\ldots,1.40$ the last mesh gives maximum gain 0.782622 at 0.11. Reducing $\gamma$ to 0.002 gives 1.006832 and 1.001433 at 0.11 and 0.12, respectively, while $m=-2$ gives 0.131418 and 0.224991 there. This small gain is sensitive to the physical loss profile. At $w=30,40$ the positive-$m$ weak-loss grid maxima fall to 0.96210 and 0.91892. No frequency mask was imposed. These are numerical samples, without a continuous band-edge or completeness assertion.

## Scope of the conclusion

Open scattering and selected outgoing poles of the explicitly tapered vortex. The weak-loss gain depends on where the lossy segment ends. Untapered large-radius asymptotics, full pole counts, band edges and cascade predictions remain open.

[Sources and reproduction](README.md)
