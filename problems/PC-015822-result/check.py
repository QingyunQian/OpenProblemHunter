# SPDX-License-Identifier: Apache-2.0
"""Independent two-ray Kraus evaluation, plus a real radial decomposition."""
from math import sqrt

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def check(kraus,c,s):
    # Each real matrix in row-major order.
    col1=[z for k in kraus for z in k[0::2]]
    col2=[z for k in kraus for z in k[1::2]]
    assert max(abs(dot(col1,col1)-1),abs(dot(col2,col2)-1),abs(dot(col1,col2)))<2e-14
    fe=sum((a+d)**2 for a,b,h,d in kraus)/4
    losses=[]
    for x,y in [(c,s),(c,-s)]:
        losses.append(sum((x*(h*x+d*y)-y*(a*x+b*y))**2 for a,b,h,d in kraus))
    assert abs(losses[0]-losses[1])<1e-14
    return fe,max(losses)

for r in (.2,.5,1/sqrt(2),.9):
    c,s=sqrt((1+r)/2),sqrt((1-r)/2)
    A=2/((s/c)**2+(c/s)**2)
    T1,T2=A*(s/c)**2,A*(c/s)**2
    C=(1+r*r)/(r*sqrt(1-r*r))
    for u in (1e-2,1e-4,1e-6):
        a,b=sqrt(1-u*T1),sqrt(1-u*T2)
        v,w=sqrt(u*T1),sqrt(u*T2)
        fe,loss=check([(a,0,0,b),(0,w,v,0)],c,s)
        assert abs(loss-(c*s*(a-b))**2)<1e-14
        assert abs(fe-(a+b)**2/4)<1e-14
        assert abs((1-fe)/sqrt(loss)/C-1)<2*u
        print("r %.8f u %.0e ratio %.8f limit %.8f"%(r,u,(1-fe)/sqrt(loss),C))

# Full traceless-space example: L1=t Z and L2=h |0><1|.
# T=diag(t^2,t^2+h^2), I-T=(1-t^2)Z, least z1=(1-t^2)/(2t).
for t in (.25,.5,1):
    h=sqrt(2-2*t*t)
    z=(1-t*t)/(2*t)
    tau=1/(1+z*z)
    c,s=.8,.6
    for radius in (.4*tau,tau):
        p=sqrt(radius)
        q=sqrt(max(0,1-radius*(1+z*z)))
        fe,loss=check([(p*(t+z),0,0,p*(z-t)),(0,p*h,0,0),(q,0,0,q)],c,s)
        assert abs(fe-(1-radius))<1e-14
        assert abs(loss-radius*((2*t*c*s)**2+(h*s*s)**2))<1e-14
print("radial reconstruction OK")
