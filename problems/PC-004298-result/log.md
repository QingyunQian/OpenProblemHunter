## Research record

Time-resolved sweeps and basis dependence are established in 1007.1326, 2203.16348 and Vitanov's quant-ph/9811066. I define a finite-grid width and propagate simultaneous errors through both endpoint references and every oscillatory crossing.

The table is a predicted interrupted-sweep experiment with numerical refinement tests. No experimental data are claimed. Window, threshold and timing resolution are part of the observable. Small changes in those choices can change which oscillation determines the reported width.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

### Revision 1
Replaced single-stop finite-$`T`$ endpoint references with exact infinite-sweep asymptotic references ($`y_{D,+\infty}=1-e^{-\pi r/2}`$, $`y_{E,+\infty}=e^{-\pi r/2}`$) and increased the primary sweep half-window to $`T=64`$ (verified convergent across $`T\in\{32,48,64,96,128\}`$), eliminating the $`O(\sqrt{r}/T)`$ diabatic tail-oscillation bias (e.g., $`r=1`$ diabatic width is strictly `6.121` for all $`T\ge 32`$). Added width brackets, Hoeffding shot counts, and exact identifiability limits in both bases ($`r_{\max}^{(E)}`$ and $`r_{\min}^{(D)}, r_{\max}^{(D)}(T)`$) for experimentally realistic readout errors $`e=10^{-3}`$ and $`10^{-2}`$ alongside $`e=5\cdot10^{-5}`$, plus a full threshold-sensitivity table for $`\alpha\in\{5\%,10\%,15\%\}`$.
