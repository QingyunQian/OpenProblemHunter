from sympy import Matrix as M,eye,diag,zeros,Rational as Q
K=diag(2,3,5)
t=M([1,1,1])
T=M([[1,0],[-1,1],[0,-1]])
q=M([1,2,3])
assert t.T*T==zeros(1,2)
w=K.inv()*q
floor=(t.dot(w))**2/t.dot(K.inv()*t)
for B in (zeros(2,2),diag(1,0),diag(1,1),diag(10,10)):
    A=T.col_join(B)
    G=diag(K,eye(2))
    source=w.col_join(zeros(2,1))
    c=(A.T*G*A).inv()*A.T*G*source
    r=source-A*c
    assert A.T*G*r==zeros(2,1)
    strength=r.dot(G*r)
    compressed=eye(3)-T*(A.T*G*A).inv()*T.T*K
    assert compressed.rank()==3-2+B.rank()
    assert floor<=strength<=q.dot(w)
    if B.is_zero_matrix:assert floor==strength
    print(B.rank(),compressed.rank(),strength,floor)
for F in (M([[1,0],[0,0]]),M([[2,1],[1,1]]),M([[1,1],[1,1]])):
    C=M([[2,-1],[-1,2]])
    S=F.T*F
    k=S.rank()
    cost=(C*S).trace()/2
    assert cost>=Q(k,2) and cost/4>=Q(k,8)
    print(k,cost,cost/4)
