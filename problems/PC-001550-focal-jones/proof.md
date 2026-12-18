# Partial result: Three-dimensional focal Jones synthesis on finite resolved plane-wave ports

**Scope (Partial result).** Consider a finite set of four resolved forward plane-wave ports in the same medium, wave vectors proportional to $(\pm s,0,c),(0,\pm s,c)$ where $0<s<1$ and $c=\sqrt{1-s^2}$ (extensible to any finite resolved equal-normalization set with invertible $G$). Use a transverse periodic cell accommodating these wave numbers or equal-power angular ports. All four have equal flux factors. Take the observation point $r = 0$ at phase zero, dividing electric fields by the common normalization of a port. For each direction $n_j$ let $B_j$ be an orthonormal real two-frame perpendicular to it. The eight amplitudes $a$ have power $\|a\|^2$, and
$$
 E(r)=\sum_j B_j a_j e^{ik n_j\cdot r},\qquad
 E(0)=Fa,\quad F=[B_1\ B_2\ B_3\ B_4].
$$
Magnetic fields follow by crossing each electric mode with its unit direction and dividing by impedance. This solves the homogeneous Maxwell equations on both sides for **every** input and output.

**Open parts & assumptions:** The criterion below characterizes only the $3 \times 3$ **focal compression $J$** ($E'(0) = J E(0)$) at the single observation point $r=0$—not the device's full multi-port input-output matrix on the modes—and synthesis uses **ideal universal linear-optical networks** (mode sorters, lossless two-mode couplers/phases, and dump ports). No continuous-aperture class, concrete physical polarizing element, or numerical/experimental field demonstration is provided here; these parts of `PC-1550` remain open.

## Sharp reachability

The focal Gram matrix and minimal power preparation are
$$
 G=FF^\dagger=\sum_j(I-n_j n_j^T)
 =\operatorname{diag}(2(1+c^2),2(1+c^2),4s^2),
 \qquad a_E=F^\dagger G^{-1}E .
$$
In particular the minimum power is $E^\dagger G^{-1}E$ by orthogonality to $\ker F$. Write $W=F^\dagger G^{-1/2}$. This is an isometry and $a_E=WG^{-1/2}E$.

A passive Jones device giving $Fa'=JFa$ for **all** incident spectra exists exactly when
$$
 J^\dagger G^{-1}J\le G^{-1}.
$$
Necessity follows by testing $a_E$ and using the output minimum. Sufficiency follows by applying $D=G^{-1/2}JG^{1/2}$ on the bright coordinates and identity on the dark ones:
$$
 a'=(WDW^\dagger+I-WW^\dagger)a .
$$
It is a contraction and has the required focal field. This gives the outgoing modes everywhere, not only at the focal point. If a lossless device acts on the same eight ports and obeys the focal identity for every spectrum, $FT=JF$ with $T$ unitary implies $JGJ^\dagger=G$. Conversely this equality gives unitary $D$. The classification extends to any resolved equal-normalization set with invertible $G$ by the same proof.

* A lossless phase retarder is obtained by assigning arbitrary phases along a basis orthonormal in the $G^{-1}$ metric. These exhaust the possibilities by the spectral theorem on $D$. Euclidean unitary Jones matrices must commute with $G$ to be lossless on this interface.
* A passive idempotent polarizer must be a metric-orthogonal projection. Indeed a contractive idempotent cannot shorten any range vector by adding any kernel vector before projection, so the subspaces are orthogonal in normalized coordinates. For an arbitrary desired nonzero vector $v$, use $J=v(v^\dagger G^{-1}v)^{-1}v^\dagger G^{-1}$. This includes longitudinal selection. The dark block can instead be absorbed.
* For synthesis, sort directions and transverse polarizations into paths. Unitary basis changes are finite products of two-mode lossless couplers and phases by successive Givens eliminations. Singular-value attenuation is implemented by coupling each path to an empty dump port with amplitude transmission equal to the singular value, then recombining. Return to the four directions with inverse sorters. These are ideal linear optical networks. No thin homogeneous plate assumption is made.

## Independent test inputs and a limit

Let $g=2(1+c^2)$ and $h=4s^2$. Choose the half-wave retarder interchanging the normalized $x,z$ axes and fixing $y$ (phase $\pi$ on the normalized difference). For unit power incident amplitudes $We_x,We_y,We_z$ the respective focal fields change as
$$
 \sqrt g e_x\to\sqrt h e_z,\qquad
 \sqrt g e_y\to\sqrt g e_y,\qquad
 \sqrt h e_z\to\sqrt g e_x.
$$
For instance the longitudinal output has individual fields $(I-n_jn_j^T)e_z/\sqrt h$. Their transverse parts cancel and their axial parts add. With the rank-one $z$ polarizer after the retarder, the first input passes and the second is extinguished. At $s=3/5$ the maximum axial intensity at unit power is $36/25$, attained by the first output by Cauchy–Schwarz. No plane wave has acquired a component parallel to its own wave vector.

For collimation $s\downarrow0$, $G\to\operatorname{diag}(4,4,0)$. For a usual transverse Jones matrix $D_2$ use $D_2\oplus1$ in the normalized frame. Its focal transverse action is exactly $D_2$ for every aperture. Axial fields tend uniformly to zero on bounded-power inputs. On the limiting two-dimensional bright space this is the ordinary Jones theory. Devices mixing into the collapsing third channel may send power into a focal null mode, as the swap illustrates. The construction does not claim three independent polarizations of a single ray.
