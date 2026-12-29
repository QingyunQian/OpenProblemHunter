# Work record for the four-letter exclusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Selected milestones, 2026-12-29 UTC. All computational checks used a remote CPU with low scheduling priority. No GPU was used.

* Before 10:16. Reviewed the earlier exclusion, the signed comparison, the strong observation schedules and the pending transition question. Exploratory floating-point samples indicated that keeping all four posterior weights could increase the allowed binary jump. Grouping by partitions led to (5) and (6). Bounding the omitted letter separately in each of the four terms left some prior cells uncertified. Splitting its common range into eight intervals repaired those losses in the sampled checks.
* 10:16–10:18. A first signed schedule with a uniform offset of 350 millionths gave an intermediate numerical target of 0.153400. A trial offset of 550 millionths everywhere failed in nine high-region cells around 2.2. Retain 350 millionths on the interval of cells containing them.
* 10:20–10:22. With the resulting offsets and cutoff 1.9582 the directed terminal computation gave positive margins at 0.153410. The selected sitewise penalty is $9\cdot10^{-6}(0.52383)^{w_i-1}$. A preliminary wrapper replay followed.
* 10:29–10:30. In the arithmetic audit the cell interpolation bound for $h_v$ required doubling because $h_v$ is twice the average. Replaced $7(\Delta a)^2/8$ by $14(\Delta a)^2/8$. The corrected verifier passed all cells with 887308 prior boxes. The 424 control rows compared byte for byte with those used in the terminal computation.
* 10:30:48–10:31:14. Rebuilt the corrected certificate and ran the intermediate wrapper for $p=0.153410$ from a fresh working directory. The signed check passed, the deliberately stronger jump failed its sufficient test, and the terminal grid of denominator 400000 reproduced its intermediate record byte for byte. The two lower margins were 924243802343 and 4630148198202 in units of $10^{-17}$.

* 10:37:12–10:37:35. Replayed the corrected intermediate certificate in a separate directory. The two integer margins and cell controls agreed.
* 10:40–10:50. Compared alternative switches and sign corrections. A fixed sign polynomial left little room around $v=2.2$. Sampled priors and small linear programs suggested varying the relative cubic and fifth-power coefficients with the observation parameter. The sampling is only for choosing constants.
* 10:50–10:56. Tested bounded changes of those two coefficients. A C++ name collision with the special function beta was fixed in the exploratory code. Reduced the maximum history bin width to $0.01$. Certified the interpolated schedule with four exceptions to the first proposed decrement. The archived [verifier](../strong.cpp) has those four exceptions fixed explicitly.
* 10:56:55–10:57:09. The variable coefficients passed the prior test for all 424 cells. The total visit count was 2,598,766 boxes.
* 10:57:45–10:58:04. Directed terminal integration at $p=0.153420$ with switch $1.9574$ passed.
* 11:02–11:05:44. The switch $1.9559$ passed at $p=0.153430$. Compiled the final deterministic verifier with warnings as errors and signed overflow trapping. The complete 424-row table matched the development table byte for byte. Recomputed the terminal margins in [the archived output](../checked.txt).
* 11:08:05–11:08:16. Rebuilt the C++ verifier with undefined behavior and floating-to-integer overflow sanitizers, with recovery disabled. The schedule and both diagnostic lines matched the production run.

The [final proof](../proof.md) uses only the variable-coefficient schedule with the corrected interpolation bound. The exploratory trial values do not bound the true transition from above. See [the log](../log.md) for scope and reproduction. OpenAI Codex assisted with mathematical development, numerical verification and writing. This is a partial activity record.
