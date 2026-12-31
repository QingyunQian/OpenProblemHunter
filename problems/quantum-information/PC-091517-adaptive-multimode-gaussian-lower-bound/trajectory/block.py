"""Second research artifact. Work out the divergence and test the mixed rows."""
import sympy as s
print("F=I_m tensor H. M=[[P,PZ],[ZP,ZPZ+delta^2 P^-1]].")
print("S=(F-Z)D(F-Z)+delta^2 D^-1, D=P/(I+P). Score weight R=Tr S^-1.")
print("d arg det(F-Z-i delta D^-1)[dH=K] = delta Tr(S^-1 (I_m tensor K)).")
print("Try K=project away every input in present block but batch j. Independent of x_j.")
print("compensate x_j by -L' C^-1 J (I_m tensor K) x_j. The other batches in the block remain unchanged.")
print("use W=1+tr(G)*tr(G^-1) on current k inputs, k<=n/4. Need also dW/dx_j.")
print("control E W^2 + E |grad W|^2 by distance chi-squares without conditioning on the batch schedule.")
print("Projected delta^2 sum B<=poly*(delta+sqrt(Aprev)); total A<=poly*(delta+sqrt(Aprev)+sqrt(B)+Aprev).")
Q=s.Matrix([[2,1,0,0],[1,4,0,0],[0,0,6,2],[0,0,2,3]])
L=s.eye(2).col_join(s.Matrix([[2,3],[3,7]]))
J=s.zeros(2).col_join(s.eye(2))
C=L*L.T+Q
x=s.Matrix(s.symbols('a b'));y=s.Matrix(s.symbols('c d e f'))
K=s.Matrix([[1,2],[2,4]])
u=-L.T*C.inv()*J*K*x
joint=(-x.dot(u)+(y-L*x).dot(Q.inv()*(J*K*x+L*u))+u.jacobian(x).trace())
rhs=y.dot(C.inv()*J*K*x)-(L.T*C.inv()*J*K).trace()
assert s.expand(joint-rhs)==0
print("Compensated score identity exact in example.")
