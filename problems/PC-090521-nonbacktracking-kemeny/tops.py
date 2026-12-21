from kernel import *
def aff(E,Q,S,m):
    x=list(lower(E))
    M=[[Q[i][j] for j in S]+[-1] for i in S]+[[1]*len(S)+[0]]
    for i in S:x[i]=0
    w=solve(M,[[-dot(Q[i],x)] for i in S]+[[m-sum(x)]])
    for i,(a,) in zip(S,w):x[i]=a
    return x,w[-1][0]
def info(E):
    Q=form(E)
    y,h,u=peak(Q)
    S=[i for i,t in enumerate(y) if t>0]
    b,w=aff(E,Q,S,0)
    g=[w-t for t in mul(Q,b)]
    return Q,y,h,u,S,b,g
