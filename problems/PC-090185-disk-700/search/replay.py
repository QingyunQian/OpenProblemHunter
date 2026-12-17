"""Short replay of the two successful shell transfers from best341.txt."""
import numpy as np
from hop import relax

p = np.loadtxt("best341.txt")
for i in (518, 316):
    y = p[:, 0] + 1j*p[:, 1]
    order = np.argsort(-abs(y))
    y[order[i]] = abs(y[order[i-1]]) * np.exp(1j*(np.angle(y[order[i-13]]) + .05))
    p, _, _, _ = relax(np.c_[y.real, y.imag], 217, 280)
    p, e, _, _ = relax(p, 217, 850)
    print("transfer", i, e)
for _ in range(4):
    p, e, _, _ = relax(p, 217, 3000)
print("polish", e)
np.savetxt("replay.txt", p, fmt="%.17g")
