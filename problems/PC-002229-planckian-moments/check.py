from fractions import Fraction as F
from math import comb, factorial, floor, log10

def require(b):
    if not b:
        raise ArithmeticError()

# Check the hull majorant by a recurrence counting words by last step.
for R, s, J in [(1, 1, 1), (3, 2, 4), (2, 4, 3)]:
    row = [1]
    for n in range(26):
        for j, w in enumerate(row):
            require(w <= comb(n, j) * (4 * J * R) ** j * (2 * J * (s + 2 * R * j)) ** (n - j))
        nxt = [0] * (n + 2)
        for j, w in enumerate(row):
            nxt[j] += w * 2 * J * (s + 2 * R * j)
            nxt[j + 1] += w * 4 * J * R
        row = nxt

# Infinite-temperature reference. Count Pauli commutator coefficients.
for freq2 in [1, 2]:
    x = 1
    for n in range(0, 10, 2):
        c = F(x, factorial(n))
        if n == 2:
            require((c == -1) == (freq2 == 2))
        if n == 4:
            require(c != 1)
        x *= -freq2

# Elementary C < 1 contrast (any-dimension bound alone):
# At T=1, J=1/64, B=2, r=2, R=s=1: C = 2*J*max(r,s) = 1/16 < 1,
# so |F(1)-1| <= B*C/(1-C) = 2/15 => sup_{[0,1]} |F-L| >= |1/2 - 1| - 2/15 = 11/30 > 0.366.
C_small = F(2 * 2, 64)
elem_floor = F(1, 2) - F(2) * C_small / (1 - C_small)
require(C_small == F(1, 16) and elem_floor == F(11, 30))

# Certified 1D Lagrange-interpolation error floor in the C = 1 threshold regime:
# T=1, B=2, r=2, R=s=1, J=1/4 => C = 2*J*max(r,s) = 1 (any-dimension radius 1/C = 1 does NOT exclude +/-i).
# Choose contour radius b = 3 (4*J*R*b = 3, 2*J*s*b = 3/2) and uniform nodes x_j = j/N on [0, 1] with even N = 210.
# Bound exp(x) <= sum_{k=0}^{M-1} x^k/k! + x^M/(M!(1 - x/(M+1))) for positive rational x.
def exp_upper(x, M=120):
    s_part = sum(x ** k / F(factorial(k)) for k in range(M))
    rem = (x ** M) / F(factorial(M)) / (1 - x / (M + 1))
    return s_part + rem

e3_up = exp_upper(F(3), 40)
exponent_up = F(3, 2) + 3 * e3_up  # exact rational upper bound (~ 61.7566)
# Bound exp(exponent_up) = exp(n_int) * exp(frac) <= (exp_upper(1, 40))^n_int * exp_upper(frac, 40)
n_int = floor(exponent_up)
frac = exponent_up - n_int
E_b3 = F(2) * (exp_upper(F(1), 40) ** n_int) * exp_upper(frac, 40)

N = 210
# On |u|=3 with T=1, (sqrt(1+T^2)/(b-T))^(N+1) = (1/sqrt(2))^211 < (1/2)^105:
rem_bound = F(3, 2) * (10 * E_b3 + 1) * (F(1, 2) ** 105)
require(rem_bound < F(1, 2))
# Exact rational upper bound on sum_{j=0}^N |ell_j(i)| <= sum_{j=0}^N (2^{N/2} * N^N) / (j!(N-j)!) = (2*sqrt(2))^N / N! * N^N
#Wait: binom(N, j) summed is 2^N! So sum_{j=0}^N 2^{N/2} N^N / (j!(N-j)!) = 2^{N/2} * (2N)^N / N!
sum_ell_up = F((2 ** (N // 2)) * ((2 * N) ** N), factorial(N))
floor_C1 = F(1, 4) / sum_ell_up
log10_floor_C1 = log10(floor_C1.numerator) - log10(floor_C1.denominator)
require(floor_C1 > 0 and log10_floor_C1 > -195)

print(f"word bounds through 25, C<1 elem floor={elem_floor}, C=1 certified floor log10~={log10_floor_C1:.2f}")
