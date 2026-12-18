# Matched, reproducible architecture optimization

This is a resource model with explicit implementations, not a benchmark of fabricated hardware. Optimize the **certified** schedules defined here, not all estimators. Both estimate $\mu=\langle Z_{\rm last}\rangle$ after $U|0^n\rangle$ with absolute error $2^{-b}=\epsilon$ and failure probability below .05. All experiments run serially on a single data engine.

## Workloads and hardware

The pair $(g,t)$ counts non-T and T or inverse-T slots in U. R is a 16-wire ring ansatz with five layers, each applying H, T, ring CNOTs in index order and H on each wire. Thus $(240,80)$. P is a reversible nonlinear Boolean feature readout on 33 wires: Hadamards on the first 32, 68 CNOTs cycling around those 32 in order, and 32 Toffolis accumulating adjacent pair products into the last wire. With an exact seven-T, ten-Clifford Toffoli slot allocation this gives $(420,224)$. These workloads specify gate costs, not classical hardness. No compiler cancellation is credited.

Odd surface-code distances 3 through 61 are available. There are $f\in\{1,2,4,8\}$ pipelined magic factories of 16 patches each, two routing/buffer patches, and $q$ data or work patches. A patch costs $2d^2$ physical qubits. With $P=q+16f+2$, width is $2d^2P$. A run of $(c,u)$ slots including readout costs $L=c+8u/f+8$ logical ticks of $d$ physical cycles. This charges factory startup, a sustained T cost including injection, all idles, and assumes logical connectivity and no separate bottleneck. Compare unconstrained width and a 300000-qubit cap.

Use the following calibrated residual channel per independent run. With probability $p=0.1\lambda^{(d+1)/2}PL$ a run's output is replaced by unbiased random readout, independently of the input, otherwise it is ideal. Disallow $p\ge1$. This is a stipulated run-level linear volume model, including factory faults; $\lambda=.1,.01$ are two hardware scenarios. In particular no inference from physical gate fidelity alone is assumed.

## Direct and coherent estimators

Direct D uses $(g+2,t)$ and $q=n$. Divide each observed sign by $1-p$. Mean is exactly $\mu$, variance $(1-p)^{-2}-\mu^2$. Hoeffding gives a sufficient shot count
$$s_D=\lceil 7.38/[\epsilon(1-p)]^2\rceil.$$
The inversion is the mitigation cost. Miscalibration would bias it.

For A use the walk $(2|\psi\rangle\langle\psi|-I) Z_{\rm last}$ with $\psi=U|0^n\rangle$. On the span of $\psi,Z\psi$ the eigenphases are $\pm\theta$, $\cos\theta=\mu$ (including the scalar endpoints). Apply controlled powers via repetition. The control on the conjugating $U,U^\dagger$ cancels on the off branch, so only the intervening zero-state reflection needs its extra control. One step costs
$$(2g+2n+3+10h,\ 2t+7h),\qquad h=2(n-1).$$
Use $n-1$ clean work bits to AND the zero-tested data by a Toffoli ladder, apply CZ to the control, uncompute, and include the control sign and controlled observable. With the reusable control this gives $q=2n$.

Keep the same target throughout one phase-estimation run. At each $j=0,\ldots,b$ estimate real and imaginary parts of the phase at power $2^j$ by $r=\lceil\log(80(b+1))/.1152\rceil$ Hadamard tests each (six padded control slots per test). Kraus operators are diagonal in the walk eigenbasis. Consequently the joint record is a mixture over **one fixed** eigenphase per run of conditionally independent tests. Ideal sign variance is at most one. Hoeffding and a union bound give probability at most .05 that any coordinate misses by more than .48. Otherwise angular error is bounded by $\arcsin(\sqrt2\cdot .48)<.75$. Lift each successive angle to the nearest branch to twice the previous lift; $3(.75)<\pi$ ensures consistency. The final cosine after dividing the lifted angle by $2^b$ misses by at most $.75\epsilon$. A classical rounding budget below $.1\epsilon$ is ample. No unbiasedness of the nonlinear estimate is assumed. The remaining probability, including catastrophic error, is at most .10 when $p\le.05$. Median of three independent runs fails with probability at most .028. Clipping to $[-1,1]$ also bounds absolute bias by $\epsilon+2(.028)$ and variance by $\epsilon^2+4(.028)$ via mean squared error. Confidence here comes directly from the tail argument.

One A run costs the initial $(g+2,t)$ plus $2r(2^{b+1}-1)$ walk steps and $12r(b+1)$ control slots. All measurement and preparation charges are included in padded slots. The classical controller is taken off the critical path.

## Optimization and outcome

For each method independently enumerate all permitted $(d,f)$ meeting its noise and width tests, minimizing either cycles $sdL$ or qubit-cycles $2d^2PsdL$. These are exact minima over the stated discrete schedules up to arithmetic precision. The code uses 55-digit decimals. Run with the --all flag for the full table. Columns are workload, noise ratio, precision bits, cap, metric, winner, then D and A tuples (score, width, cycles, distance, factories, runs).

For R at .1, time favors D at five bits. At ten bits A takes about $1.80\,10^{10}$ cycles versus $2.54\,10^{10}$ for D, but optimized volume favors D by about 6.87 times. At fifteen bits A also wins volume. For P at .1 and 25 bits the time optimum for A shifts from eight factories to four under the cap, taking about $2.79\,10^{15}$ cycles. Thus the metric and available width matter even with identical reliability criteria. The asymptotic shot advantage is offset at modest precision by coherent depth, reflection workspace and higher distance. Other noise channels, schedules and parallel data engines can move these crossings.
