# PC-2149 · A topology-dependent loading bound for rectified canal induction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can inner-ear induction explain the frequency and threshold of RF disorientation in songbirds?](https://openrsi.foundation/openrsi-physics/commons/p/PC-002149/)

**Partial result**

With the specified source impedance directly driving a parallel membrane G,C and a frequency-independent quadratic rectifier, the field threshold decreases with frequency (104, 99, 90 nT rms). A passive shunt and series access resistance reverse this ordering, giving 2.621, 4.526, 6.763 µT at the same bands.

The absolute comparison assumes a six-loop one-hour ideal readout and avian proxy parameters. The ordering theorem is confined to the direct-load circuit with a frequency-independent rectifier and a common decision rule.

## Additional checks and scope

The reviewer supplied a passive counterexample. Let $Z=R/(1+i\omega d)$ and $Y=G+i\omega C$. Place a shunt $C_s$ at the gap and $r_s$ in series with the membrane. If $V$ is the membrane voltage, the gap voltage is $(1+r_sY)V$ and the source supplies current $[Y+i\omega C_s(1+r_sY)]V$. Hence
$$
V/B={i\omega A\over(1+Zi\omega C_s)(1+r_sY)+ZY}.
$$
This reduces to the original transfer function when both additions vanish. For $r_s=10$ kΩ and $C_s=5$ pF, integration of squared gain with 10,000 trapezoids per band gives the rising thresholds above. We retain exactly the same ideal baseband noise to isolate the transfer effect. A real access resistance could add noise. This control refutes the universal ordering claim without demonstrating successful behavioral transduction.



## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002149/)

[Blackcap upper bands](https://pmc.ncbi.nlm.nih.gov/articles/PMC10334787/), [75–85 MHz exposure summary](https://www.stralsakerhetsmyndigheten.se/contentassets/ae4a86baad6d4237a76194ac842520cb/202412-recent-research-on-emf-and-health-risk.pdf), [ring model and RF rectification discussion](https://arxiv.org/pdf/2602.23485), [avian vestibular cell measurements](https://pubmed.ncbi.nlm.nih.gov/9325360/), [model endolymph conductivity](https://www.nature.com/articles/s43856-024-00667-9.pdf).


For the extra tests run python3 control.py at the root of this problem directory. Compare control.txt. Parameters and column order are explicit in the script.
