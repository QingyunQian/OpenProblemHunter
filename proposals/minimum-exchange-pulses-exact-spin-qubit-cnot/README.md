# Minimum Exchange-Pulse Count for an Exact Spin-Qubit CNOT (`eocnot`)

This directory contains a Physics Commons `[New problem]` proposal and exact algebraic calibration/verification suite for determining the minimum number of nearest-neighbor Heisenberg exchange pulses (and minimum parallel layer depth) required to implement an exact, leakage-free CNOT gate between two exchange-only three-spin qubits arranged on a linear six-spin chain.

## Problem Summary

Two encoded qubits $A$ and $B$ reside in the three-spin decoherence-free subsystem (DFS) of DiVincenzo et al. (*Nature* **408**, 339, 2000) along a six-spin linear chain $A_3\text{--}A_2\text{--}A_1\text{--}B_1\text{--}B_2\text{--}B_3$ with five nearest-neighbor exchange couplings. Each ideal exchange pulse on edge $(m, n)$ acts (up to global phase) as $U_{m,n}(z) = \frac{1+z}{2} I + \frac{1-z}{2}\mathrm{SWAP}_{m,n}$ with $z = e^{i\pi p}$ on the unit circle.

- **Open question:** What is the minimum number of nearest-neighbor exchange pulses $N_{\min}$ (and, at minimum pulse count, the minimum number of disjoint-edge parallel layers $L_{\min}$) implementing an exact, leakage-free encoded gate $U|_{\mathcal{C}} = \mathrm{CNOT}_{A\to B} \otimes V_{\mathrm{gauge}}$ across all four gauge-spin states? In particular, does any exact sequence use strictly fewer than $22$ pulses (or $22$ pulses in fewer than $13$ layers)?
- **Best known result:** Fong and Wandzura (*Quantum Inf. Comput.* **11**, 1003, 2011; `arXiv:1102.2909`, Fig. 1) found an analytic $22$-pulse, $13$-layer exact CNOT sequence over $\mathbb{Q}(\sqrt{2}+\sqrt{3})$ touching only five of the six spins ($A_3$ untouched). Zeuch and Bonesteel (*Phys. Rev. A* **93**, 010303, 2016; `arXiv:1508.07524`) derived its $18$-pulse, $11$-layer locally-equivalent core. Reinforcement-learning search by Ivanova-Rohling, Rohling, and Burkard (`arXiv:2402.10559`) likewise reached $22$ pulses in $13$ layers (lowering total gate time from $24$ to $20\,\pi/J$), while Intel's optimization across $450$ six-dot layouts (`arXiv:2412.14918`) gave $23$ pulses on the linear chain. On the live QArena benchmark (`https://qarena.ai/b/eocnot/`, instance `eo-cnot-line6`, checked December 19, 2026), $22$ pulses / $13$ layers remains unbeaten.

## Files

- `verify.py`: Pure Python 3 standard-library exact number-field ($\mathbb{Q}[x]/(f(x))$) and $K(i)$ calibration suite (zero floating-point decisions) plus `--check-json` candidate verifier.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic exact algebraic verification suite:
```bash
python3 -B verify.py
```

Verify a candidate pulse sequence JSON file:
```bash
python3 -B verify.py --check-json candidate.json
```
