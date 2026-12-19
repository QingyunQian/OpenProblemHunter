# Bubble percolation and completion criteria in expanding spacetime and simultaneous multi-phase transitions

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-3815](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3815) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Solution within the stated model

For radius density 5(1−r)⁴ the first-wrapping simulation gives a critical intensity estimate 4.747 with bootstrap standard error 0.022, corresponding to a false fraction near 0.7011 versus 0.71. I also give rigorous bounds. For general a(t) and temperature-dependent rates I derive the evolving radius law, connectivity criterion and terminal-phase kinetics with a common front speed, first-arrival labels and local A-to-C conversion.

I added 1,920 independent first-wrap trials at five sizes, raw outcomes, median intervals, fit sensitivity, and two analytic bounds. Statistical uncertainty excludes unknown extrapolation bias. The analytic bounds alone do not decide the ordering relative to 0.71. A changing power-law rate provides a second solvable example. The model prescribes the thermal background and collision rules. It excludes reheating feedback and unequal front speeds.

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

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
