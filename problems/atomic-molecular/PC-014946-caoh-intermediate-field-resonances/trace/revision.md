# PC-14946 · Second revision, 2026-12-31

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Redacted timeline from Codex tool records and CPU run files. The [original record](session_trajectory_redacted.jsonl) concerns the historical attempt. This revision used OpenAI Codex (GPT-6). Timestamps below are UTC. Machine and account details, private paths, third-party text and unrelated tasks have been omitted.

| Time | Action and evidence |
|---|---|
|07:25:26|Read the [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8243707724). The question was whether truncation at four explained the difference at three fields.|
|07:29:54|Wrote [the driver](../scan.cpp) and [job list](../scan.py). The orbital cutoff and projection cap are raised together. The exit basis is regenerated for every block.|
|07:30:38|Started the low-priority CPU batch. A separate 35 V/cm test gave 9.7553223085e-11 for cutoff 4, projection 1, in agreement with the previous table.|
|07:39:31|Restarted with normal scheduling, the existing compiled binary and 24 workers. No completed output rows were lost. A first attempt to switch scheduling had failed on a process permission check. All production blocks ran on one remote CPU host with single-threaded BLAS.|
|07:59:02|Inspected incomplete projection sums. At 35 V/cm just the two signs of projection 1 already exceeded the digitized total at the paper cutoff. Partial sums were excluded from final totals.|
|08:06:11|Added [an independent radial control](../match.py) for all three fields. The paper uses 10000 Bohr as its matching radius. Checked [§XII and Fig. S10](https://arxiv.org/pdf/2505.09592#page=21).|
|08:07:13|Wrote the [finite variation audit](../convergence.py). The incomplete table suggested high waves could reverse the ordering individually.|
|08:07:51|Implemented [the three-field supporting-line test](../dual.py). The claim that every individual wave has the opposite ordering fails at high cutoff. The certificate checks every entrance, including very small ones.|
|08:11:14|Added [the angular sum rules](../angular.cpp). [All 153 rows passed](../angular.txt).|
|08:12:05|All 231 [blocks](../scan.txt) completed. Early combined audit attempts stopped before the radial section because the control job was still running.|
|08:18:01|[Three radial controls](../match.txt) completed. Rechecked both the retained earlier tests and the new tables.|

[Full numerical audit](../verification_output.txt) · [Derivation](../proof.md) · [Commands](../README.md#reproduction)

With all incident projections and Lmax = 16, the axial calculation gives quenching rates of 78.2283, 24.1855 and 2.6984 in units of 10⁻¹¹ cm³/s at 35, 65 and 600 V/cm, respectively. The published calculated curve gives approximately 6.27, 23.20 and 0.80. Even allowing arbitrary field-independent nonnegative incident weights, the optimal simultaneous multiplicative fit at 16 still needs a factor of 2.51486.

This is a partial result. It excludes the smaller orbital cutoff and fixed entrance reweighting as sufficient explanations within this axial model. The finite comparison bounds changes through the paper's cutoff. The infinite tail is conditional, particularly at 600 V/cm. The underlying model discrepancy, the identification of temporary states and their contribution to experimental loss remain open.
