# Work log

Demetrio Belenky’s [proposal #1229](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229) was [accepted as PC-90121](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229#issuecomment-7778661616). He supplied the benchmark, reflection-symmetric operators and challenger. My [earlier version of this submission](https://github.com/QingyunQian/OpenProblemHunter/tree/701c16851fc9784e12e88fc13cc2b56f5cab2597/problems/PC-090121-rydberg-ghz) started from independent smooth ramps at four and six atoms and from the challenger at eight atoms. This revision continues all three searches. I split the 16 longest eight-atom segments in half before reoptimizing the resulting 64 segments independently.

I first reproduced the original 55.449784 with the pinned benchmark and a separate sparse propagation. With the new warm starts, I increased the loss fraction used for controlling the time penalty. The optimizer saved the shortest eligible iterate of each run. The updated [development record](trace/events.md) links both stages, including the original search log and new run outputs.

The schedules take **7.918096, 14.574709 and 30.281418**, totaling **52.774223** in units of inverse maximum Rabi frequency. Each tier improves on the challenger and on my [previous schedules](https://github.com/QingyunQian/OpenProblemHunter/tree/701c16851fc9784e12e88fc13cc2b56f5cab2597/problems/PC-090121-rydberg-ghz). The total falls by 21.77% against the original 67.463151 and by 4.83% against my earlier 55.449784.

At eight atoms, the independent full-space replay gives fidelities 0.995229729998 and 0.996203971446 at amplitude scales 0.98 and 1.02. Their mean **0.995716850722** clears the required 0.995.

Both full-space calculations agree to the displayed checker precision. This is a numerical upper bound. I have no matching lower bound. OpenAI Codex (GPT-6) assisted with source checks, search, implementation, verification and drafting.
