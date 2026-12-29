"""Exact tests of local twistor variation and a nontrivial isotropic graph."""
from sympy import Matrix, I, eye, symbols, zeros, simplify

X = Matrix([[0,1],[1,0]])
Y = Matrix([[0,-I],[I,0]])
Z = Matrix.diag(1,-1)
E = eye(2)
a,b,c = symbols("a b c", real=True)
W1 = I*c*Y + (I*a*E-b*Z)/2
W2 = -I*c*X + (I*b*E+a*Z)/2
assert simplify(W1-I*Z*W2) == zeros(2)
T = I*X*W1
assert simplify(T + T.H + a*X+b*Y) == zeros(2)
print("surface operator change zero, pairing change -a X-b Y")

# Orthogonal complement projection via the minimizing graph in a special family.
# A = [[-2t I,I],[I,0]], Braw maps the lower block to the upper.
t = symbols("t",real=True)
L = E.col_join(t*E)
A = (-2*t*E).row_join(E).col_join(E.row_join(zeros(2)))
assert L.T*A*L == zeros(2)
P = L*(L.H*L).inv()*L.H
B0 = zeros(4)
B0[:2,2:] = Matrix([[1+I,I],[0,2]])
B1 = P*B0*(eye(4)-P).conjugate()
H = (A*B1 + (A*B1).H)/2
B = simplify(A.inv()*H)
assert simplify(A*B - (A*B).H) == zeros(4)
assert simplify(B*B.conjugate()) == zeros(4)
assert simplify(B*L.conjugate()) == zeros(4,2)
print("quotient minor determinant", simplify(H[2:,2:].det()))
assert simplify(H[2:,2:].det()) != 0
