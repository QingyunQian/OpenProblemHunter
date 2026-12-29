# Selected verification records for PC-90483

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [dated log](../log.md) covers development, a low-bias rounding correction and the final certificate. The [integer output](../verified.txt) is for the final controls. Reproduce it with the [single-CPU wrapper](../reproduce.sh).

The main ingredients are an odd-power posterior inequality for an affine binary space, two independently chosen observation speeds and a triangular subdivision of the four-letter prior. Earlier runs used a uniform control decrement. The final proof allows a signed adjustment at every grid node and verifies interpolation independently of how the controls were proposed. The [negative control](../prior.cpp) changes the speed at one node and uses a lower enclosure on one specified prior.

OpenAI Codex and an Astra research agent assisted with the mathematical work, code and exposition. This is a partial record. The argument and certificate can be checked without the exploratory optimizer.
