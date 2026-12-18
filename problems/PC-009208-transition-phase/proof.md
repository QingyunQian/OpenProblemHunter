# The imaginary interval entropy as a postselected boundary phase derivative

## A boundary experiment

Fix an interval regulator with finite local index space and a nonzero transition overlap. Use the log sheet selected by the replica path integral. Suppose first that the nonzero spectrum avoids a cut admitting this log and that zero is absent or semisimple. Denote the transition by $T$. Define a phase response
$$v_A=\lim_{s\to0}\arg\operatorname{Tr}(T^{1+s})/s,$$
with continuous phase starting at zero. There is a measurement of this quantity with **integer** copies, including for nondiagonalizable nonzero blocks. There is no need for a physical fractional swap.

Represent the boundary preparation by two coefficient tensors $u$ and $l$ of the regulated ket and linear bra on the full cut. In particular an indefinite pairing, if present, is absorbed in $l$. Prepare normalized amplitude encodings of $u$ and $\bar l$ in an auxiliary ordinary register. For a Euclidean path integral these are the two open-index contractions before gluing. This assumes access to the two contractions, possibly at exponential cost. It does not assume the CFT transition itself is a state of a positive Hilbert space.

For $j=1,\ldots,d=\dim A$ coherently select between preparing $|\bar l\rangle^{\otimes j}$ and preparing $|u\rangle^{\otimes j}$ followed by a cyclic permutation on the $A$ indices. Read both equatorial ancilla quadratures. Their complex fringe is $w_j$ (fix orientation to give bra times ket). Index contraction gives $w_j/w_1^j=p_j=\operatorname{Tr}T^j$. The phase reference for the two preparations must be common across copies. The quotient cancels their relative phase and both norms.

Set $e_0=1$ and $k e_k=\sum_{j=1}^k(-1)^{j-1}e_{k-j}p_j$. The roots with multiplicity of $\sum_{k=0}^d(-1)^k e_k z^{d-k}$ are the eigenvalues $\lambda$. The measured phase for small real $s$ is reconstructed as the phase of $\sum_{\lambda\ne0}\lambda\exp(s\log\lambda)$. This follows by triangularization, so Jordan nilpotents do not contribute. Since $p_1=1$,
$$v_A=\operatorname{Im}\sum\lambda\log\lambda=-\operatorname{Im}S_A.$$
A change of log lift by $2\pi i m_\lambda$ changes $v_A$ by $2\pi\sum m_\lambda\operatorname{Re}\lambda$. No integer-replica measurement alone determines this extra sheet information. Specify a cut or track the branch from the state preparation along a path without ambiguous collisions. An arbitrary interpolation of integer replicas need not have the right derivative.

## A direct phase readout after calibration

One may also make a single fringe with this slope. After calibrating the distinct nonzero roots, interpolate the values $\exp(s\log\lambda)$ at them with a polynomial $Q_s$ of degree less than their number. Use the coefficients $c_j(s)$ of $zQ_s(z)$, so that even the zero eigenspace contributes nothing. Prepare a shared label j with probabilities proportional to $|c_j(s)/w_1^j|$. In branch j perform the j-copy interferometer padded with identical dummy registers and apply the phase of $c_j(s)/w_1^j$ to its ket arm. Tracing the label gives fringe
$ {\sum_j c_j(s)p_j\over\sum_j|c_j(s)/w_1^j|}. $
The denominator is positive real. Only traces are needed, so value interpolation suffices for repeated roots. The phase is the required phase. The calibration needs $w_1$ and the spectral information, and labels must use the same overlap convention. Coincident eigenvalues given different lifts would require extra data outside this prescription.

## A precision certificate

For a contour around the nonzero spectrum in the chosen sheet, let $P$ and $\tilde P$ be true and reconstructed monic polynomials. If the coefficient error bounds give $|P-\tilde P|\le \delta<|\tilde P|$ on the contour, set $\rho=\sup\delta/|\tilde P|<1$. Provided all included roots are on that sheet and any excluded zeros are known, the error in the response is bounded by
$$ {|\Gamma|\over 2\pi}\sup_\Gamma|1+\log z|\,[-\log(1-\rho)].$$
Indeed apply the argument principle with weight $z\log z$ and integrate the derivative of $\log(P/\tilde P)$ by parts. The log series exists uniformly on the contour. One can use disjoint contours and add bounds. The coefficient errors follow by interval arithmetic on the fringes and the recurrence when the overlap disk excludes zero. The experiment can become badly conditioned at small overlap or near a branch cut.

## Timelike length

For the interval and sign specified in the question the given saddle implies
$$4G_N v_A=2R\log[(2/\epsilon)\sin(\theta_A/2)].$$
This is the signed proper length multiplying $-i$ on the Lorentzian part. The real cap contribution has zero phase slope. At fixed regulator measure the slope difference for two angles and then remove the common cutoff. The result times $4G_N$ is $2R\log[\sin(\theta_A/2)/\sin(\theta_B/2)]$ at leading semiclassical order. Thus a boundary comparison recovers a timelike length difference without estimating a UV-divergent absolute length. This uses the assumed geometric dictionary, and does not identify the auxiliary interferometer time with bulk time. It differs from discriminating the orientation of a unitary transition at one integer replica number.

The check uses a complex nonnormal two-dimensional transition, moment reconstruction, and a finite-difference phase measurement.
