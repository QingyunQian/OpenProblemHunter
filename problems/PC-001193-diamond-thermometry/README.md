# PC-1193 · Fixed-gap obstruction to diamond thermometry

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

For real finite-response switches in the standard 3+1-dimensional massless vacuum model at leading order, the excitation ratio strictly exceeds diamond detailed balance. The proof gives a uniform relative excitation gap, a temperature slope bound and the sharp leading correction under long uniform acceleration. A cosine switch asymptotically attains the optimum even against varying profiles.

The result concerns perturbative detector response. No assertion is made at strong coupling.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement tests 100 off-diagonal pullbacks of the kernel and performs two numerical quadratures for three rescaled gaps and four durations. These diagnostics are independent of the analytical proof. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
