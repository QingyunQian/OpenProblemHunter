# PC-2836 · Matched thermal visibility and a reconstruction of Figure 12

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2836) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The [analysis](proof.md) separates the published curves, matched-input predictions and an angular recoil check. The two 4 K traces calibrate a two-parameter description that predicts the other main-panel curves to within 0.0001 in visibility at their vector vertices. The numerical benchmark uses an explicitly assumed optical loss. It gives per-process exponents and measurement contrasts for split-return paths.

### Reproduction

On a CPU with Python 3.12, NumPy 2.4.3 and SciPy 1.17.1, run with assertions enabled

~~~sh
python3 -B verify.py
~~~

The optional [plot audit](figure.py) uses the [Feldman et al. preprint](https://arxiv.org/pdf/2508.14687v1) downloaded separately and Poppler pdftocairo 24.02.0. Use the exact PDF digest in the script. Its vector path extraction depends on the renderer. We include no copy of the paper or figure.

~~~sh
python3 -B figure.py feldman.pdf
~~~

[Plot audit output](figure_output.txt) · [Start record](trace/start.txt)

Original text and data CC BY 4.0. Original code Apache-2.0.
