"""Check exponents in the fractional moment replacement for differentiating the frame weight."""
from fractions import Fraction as F
print("Use R=trace, A_b=sum E(delta^2 R)^(2/3), B_b=sum E(delta^2 R_projected).")
print("Prior score cost Hoelder (4/3,4). Active batch compensation cost Hoelder (2,2).")
print("No differentiated frame weight: E[(W*sum R_K)^(2/3)] <= (E W^2)^(1/3) (E sum R_K)^(2/3).")
assert F(2,3)*F(3,4)==F(1,2)
assert F(2,3)*F(1,2)*F(3,4)==F(1,4)
print("B <= poly*(delta+Aprev^3/4); S <= poly*(delta+Aprev^3/4+B^1/2).")
print("A <= Aprev + poly*S^2/3. Track max(delta^(4/3), A). Worst update exponent 1/4.")
print("Use trace arctan instead of a determinant branch.")
