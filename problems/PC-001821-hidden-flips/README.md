# PC-1821 · What independent disturbance controls can exclude

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

A causal obstruction under unrestricted apparatus memory, followed by a necessary and sufficient flip-budget test under an explicit readout assumption. A common interval across measurement strengths gives the sharp hidden cancellation for a three-time qubit example and the best strength for detecting it. The result states precisely what must be independently controlled and makes no experimental claim.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The checker constructs the least-disturbing alternative tables at 202 preparation-strength combinations and checks 1,296 discrete transport problems by enumeration. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
