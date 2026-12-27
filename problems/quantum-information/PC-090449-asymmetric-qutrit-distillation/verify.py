"""Unnormalized rational matrix checks for the asymmetric two-qutrit family."""
from fractions import Fraction as F


def check(t):
    rho = [[F(0) for _ in range(9)] for _ in range(9)]
    for coef, vec in ((F(3,4), {0:1,4:-1}), (F(3,4)/t,{1:t,3:1}),
                      (F(3,4)/t,{6:t,2:1}), (F(3,4)/t,{5:t,7:1}),
                      (F(1,6),{0:1,4:1,8:-2})):
        for i,x in vec.items():
            for j,y in vec.items():
                rho[i][j] += coef*x*y
    W = [[rho[3*(i//3)+j%3][3*(j//3)+i%3] for j in range(9)] for i in range(9)]
    f = W[0][0]+2*W[0][4]+W[4][4]
    g = W[8][8]
    h = W[0][8]+W[4][8]
    assert (f,g,h) == (F(10,3), F(2,3), F(3,2))
    assert f == rho[0][0]+rho[4][4]+rho[1][1]/t+rho[3][3]*t
    assert h*h/(f*g) == F(81,80)
    for i,j in ((1,3),(2,6),(5,7)):
        assert rho[i][i]*rho[j][j] == rho[i][j]**2 > 0
        z = F(1,7) if i == 1 else F(1,6)
        assert min(W[i][i],W[j][j]) > z
        assert (W[i][i]-z)*(W[j][j]-z) > W[i][j]**2
    assert rho[5][5] != rho[7][7]


for k in range(1,101):
    check(1+F(k,500))
a, beta = F(1,7), F(1,6)
r, c = F(3,2), F(3,4)
assert F(2,3)-r*r/(4*(a+c)) > 0
assert beta-r*r/(4*beta*(1+c/a)**2) > 0
assert F(81,80)**55 < 2 < F(81,80)**56
assert (F(5,3)+F(1,100))*(F(2,3)+F(1,100)) > F(9,8)
assert F(3,100)+F(1,40) < F(3,40)
print("PASS 100 asymmetric rank-five examples, one-copy constants and 56-copy test")
