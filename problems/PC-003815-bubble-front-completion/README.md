# Bubble percolation and completion criteria in expanding spacetime and simultaneous multi-phase transitions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3815](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3815) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result (within the stated prescribed-background model)

For radius density $5(1-r)^4$ ($\alpha = 5$), the first-wrapping simulation gives $\eta_c = 4.747 \pm 0.022$ ($P_f(t_p) \approx 0.7011$ vs. $0.71$), with exact rigorous bounds $1.8812 < \eta_c < 121.50$. To quantify how the percolation threshold depends on the expansion exponent $q$ ($a(t) = a_0 t^q$) and nucleation-rate growth exponent $\beta$ ($\Gamma(t) = \Gamma_0 t^\beta$) via $\alpha = (1+3q+\beta)/(1-q)$, an independent 10,752-trial sweep across $\alpha\in\{1,2,3,5,8,12,20\}$ (`alpha_sweep.cpp` / `alpha_analysis.py` / `alpha_summary.txt`) shows $I_c(\alpha)$ increasing from $0.3451\pm 0.0019$ ($\alpha=1$) to $0.3642\pm 0.0042$ ($\alpha=20$) and $P_f(t_p;\alpha)$ decreasing monotonically from $0.7081\pm 0.0013$ down to $0.6948\pm 0.0029$ ($>5\sigma$ below $0.71$), together with generalized rigorous bounds for every $\alpha$. For general non-power-law $a(t)$ and $\Gamma(T)$, percolation onset remains implicit through the nested chain-integral limits.

This submission is relabeled as a **partial result** for the stated prescribed-background, equal-front-speed, no-reheating-feedback model. Statistical bootstrap errors exclude unknown finite-size extrapolation bias.

## Sources and relation to previous results

No earlier submission found. I use Poisson void probabilities with an explicit scaling law and competing first arrivals to solve a specified three-product model.

[Transition review](https://arxiv.org/abs/2305.02357), [nucleation timescales](https://arxiv.org/abs/2608.30115), [Boolean percolation](https://arxiv.org/abs/math/0611369).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

The response to review is summarized above. The command record is a selected extract. It does not capture the entire development session. Run `python3 -B -O check.py` with Python 3.10 or later and compare the results to [the saved output](check_output.txt). These are author checks. There is no official checking program for this problem.

For the empirical part see [raw wrap trials](wrap.txt) and [bounds and fits](threshold.txt). From this directory use

```sh
g++ -std=c++17 -O3 -Wall -Wextra wrap.cpp -o wrap
./wrap > wrap.replay
cmp wrap.txt wrap.replay
python3 -B threshold.py
```

The simulator uses a separate deterministic seed per side length. The exact wrap times may differ at the last digits across math libraries. The fit script uses the archived trials and resamples sizes separately. It also checks the rational operator bound.

## Additional geometric and finite-size checks

The two-step geodesic bound and triangular-site comparison give 1.88 < ηc < 122. See [bounds](bounds.txt) and the [triangular-site threshold](https://www.unige.ch/~smirnov/papers/smw-j.pdf). The [1,280 new trials](larger.txt) use fresh streams. At side 40 only 13 of 256 trials wrapped by the static intensity. See the [simultaneous finite-box bounds](bands.txt) and the [independent winding check](crosscheck.txt). This comparison does not require a fit. It leaves the infinite-volume extrapolation error open.

```sh
g++ -std=c++17 -O3 -Wall -Wextra larger.cpp -o larger
for side in 20 28 40
do
    ./larger "$side"
done > larger.replay
cmp larger.txt larger.replay
python3 -B bands.py
python3 -B bounds.py
sed '/^int main/,$d' larger.cpp > fast.hpp
g++ -std=c++17 -O3 -Wall -Wextra crosscheck.cpp -o crosscheck
./crosscheck
```

## Power-law family sweep ($\alpha = 1, 2, 3, 5, 8, 12, 20$)

```sh
g++ -std=c++17 -O3 -Wall -Wextra alpha_sweep.cpp -o alpha_sweep
./alpha_sweep --crosscheck
python3 -B alpha_analysis.py alpha_sweep.txt
```

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
