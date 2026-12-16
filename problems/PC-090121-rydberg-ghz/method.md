# Searching on the terminal-state error

Use the target $t=(|0101\ldots\rangle+|1010\ldots\rangle)/\sqrt{2}$ and the initial computational vacuum from [#1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229). Write $s$ for a static amplitude multiplier. The residual at the end of a schedule $u$ is
$$
r_s=(I-tt^\dagger)\psi_s(u),\quad \|r_s\|^2=1-\mathcal F_s .
$$
I optimize the real and imaginary components jointly. Reflection commutes with every generator and both endpoint vectors are even, so the search uses the exact reflection-even spaces of dimensions 10, 36 and 136. No blockade projection is imposed.

## Jacobian

Let $Z=-\sum n_i$ and $X$ be the sum of the single-site Pauli X matrices divided by two. The diagonal interaction is $V$. Diagonalize the real symmetric zero-phase matrix $s\Omega X+\Delta Z+V=Q\Lambda Q^T$. With $W=\exp(i\varphi Z)Q$ the segment propagator is
$$
U=W\,\mathrm{diag}(e^{-i\lambda_j d})\,W^\dagger .
$$
This sign makes the lowering matrix element proportional to $e^{+i\varphi}$. Differentiating gives $\partial_dU=-iHU$ and $\partial_\varphi U=i(ZU-UZ)$. For either remaining parameter apply the spectral divided difference of $e^{-id\lambda}$ to the entries of $Q^T(sX)Q$ or $Q^TZQ$. The diagonal limit is $-id e^{-id\lambda}$. For very close eigenvalues the search uses the mean of the endpoint derivatives to avoid cancellation.

Propagate each segment's four derivative columns through the suffix of the schedule, project away $t$, and stack real and imaginary parts. This yields a real residual vector and Jacobian $J_s$. The [directional check](trace/check_derivative.py) uses central differences at the three submitted schedules, including both error endpoints. [All five discrepancies](trace/check_derivative.log) clear the pre-set tolerance of $10^{-6}$. This test concerns the search model only.

## Update and selection

At each iterate solve a box-constrained damped quadratic model of
$$
\|r_1+J_1v\|^2+
\frac{w}{2}\sum_{s=0.98,1.02}\|r_s+J_sv\|^2+
\alpha\sum_k v_{d,k}+\mu\|D^{-1}v\|^2
$$
where the sum uses only those two endpoints and $w=0$ in the first two tiers. The relative scales on duration, amplitude, phase and detuning are 0.36, 0.75, 0.75 and 1.5. The inner solver is L-BFGS-B. The actual nonlinear loss controls damping, and the ratio to the allowed infidelity adjusts the time penalty. Phases are wrapped modulo $2\pi$ for export. Saved candidates have slack in the fidelity constraints.

The [selection log](trace/selection.log) identifies the shortest passing candidates found in the search. The final full-space benchmark uses a fresh copy of the source code and dense matrix exponentials. The [second implementation](verify_all.py) works in dimensions 16, 64 and 256 with sparse exponential actions. The search and its gradient accuracy are not prerequisites for verifying the arrays.

## Continuation from the earlier schedules

The [starting schedules](trace/initial.json) are the previous public arrays from [this issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/1729). I kept the segment counts at four and six atoms. For eight atoms I bisected the 16 longest segments and optimized the resulting 64 segments independently. Before optimization, halving a constant segment and repeating it preserves the propagator at every amplitude scale, since both factors are exponentials of the same Hamiltonian. Every half exceeds the minimum segment duration.

During continuation, I set the control point for adapting the duration penalty to 0.975 of the allowed loss, up from 0.82. The saved schedules must still have nominal infidelity below 0.993 of the permitted loss and mean endpoint infidelity below 0.995 of the permitted loss where applicable. This screens candidates before the original full-space checker runs. No verifier limits change.
