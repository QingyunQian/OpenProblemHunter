# SPDX-License-Identifier: Apache-2.0
"""Resolve small late volume losses by local integration in the winding angle."""
import sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from check import solve,k,gamma,lam,V0

def continuation(w,rho,t0,N,h):
    f=(1-w)/3
    Q0=8*np.pi*gamma**2*lam**2*rho*V0**2
    K,P,C,S,V,Q,D=solve(w,rho,t0,.07,7.e-13,False)[-1]
    A,B=-K[:2]
    assert C[0]<0 and C[1]<0
    state=[A,B,P[2],*np.log(-K[:2]/P[:2]),t0]
    b0=math.atan2(K[2]/P[2],C[2])
    assert b0<-.5
    def quantities(b,y):
        A,B,P,l,r,t=y
        a,g=math.exp(2*l),math.exp(2*r)
        c,d=math.sqrt(1-a),math.sqrt(1-g)
        z=P*math.sin(b)
        u=(1/A+1/B)*z
        q=A*B*(1-u)
        v=V0*(q/Q0)**(1/(3*f))
        rate=(f*q+(A+B)*z)/P
        e=(B-z)*a/(1+c)+(A-z)*g/(1+d)
        R=2*(A+B)*math.sin(b/2)**2-2*z-e
        return c,d,z,q,v,rate,R
    def rhs(b,y):
        c,d,z,q,v,rate,_=quantities(b,y)
        A,B,P=y[:3]
        da,db=f*q*c,f*q*d
        return np.array([da,db,-P*(A+B)*math.cos(b),da/A-(B-z)*c,db/B-(A-z)*d,v/k])/rate
    rows=[]
    for n in range(N+1):
        sol=solve_ivp(rhs,(b0,math.pi),state,rtol=1.e-12,atol=3.e-14,method='DOP853',
                      max_step=h,dense_output=True)
        assert sol.success
        b0=-math.pi
        state=sol.y[:,-1]
        if n>12 and n&(n-1):continue
        def data_at(s):
            return quantities(s,sol.sol(s))
        def expansion(b):return data_at(b)[-1]
        def integrand(b):
            *_,rate,R=data_at(b)
            return R/(3*rate)
        a,b,p=sol.sol(0.)[:3]
        scale=(a+b)/(2*p)
        m=brentq(expansion,-.5,0.,xtol=1.e-40)
        z=brentq(expansion,0.,.5,xtol=1.e-30)
        delta=quad(integrand,m,z,epsabs=0.,epsrel=1.e-9)[0]
        loss=-math.expm1(delta)
        assert m<0<z and loss>0
        normalized=loss*scale**4*(9*f/4)
        q=(a-b)/(2*p)
        c,d,*_=data_at(0.)
        l,r=sol.sol(0.)[3:5]
        e=scale**3*(b*math.exp(2*l)/(1+c)+a*math.exp(2*r)/(1+d))/p
        second=q*q+1.5*e-18/5-12/f
        predicted=1+second/scale**2
        witness=scale**2*(normalized-1)
        err_L=m*scale+e/(2*scale**2)
        err_R=z*scale-2-(e/2-14/3-8/f)/scale**2
        time=sol.sol(m)[-1]
        dt=quad(lambda b:data_at(b)[4]/(k*data_at(b)[5]),m,z,epsabs=0.,epsrel=1.e-9)[0]
        rows.append((n,time,dt,scale,m*scale,z*scale,loss,normalized,predicted,witness,second,err_L,err_R))
    return np.array(rows)

if __name__=='__main__':
    for label,w,rho,t0 in [('radiation',1/3,1.e-6,800),('dust variant',0.,.85e-6,500)]:
        print(label,'n  t_peak  dt  M  phase_left  phase_right  fractional_loss  scaled_M  predicted_M  observed_coeff  predicted_coeff  error_L  error_R',flush=True)
        r=continuation(w,rho,t0,1024,.4)
        s=continuation(w,rho,t0,1024,.24)
        for row in s:print(' '.join('%.12g'%x for x in row))
        assert np.allclose(r[:,1:9],s[:,1:9],rtol=3.e-7,atol=0.)
        assert np.allclose(r[:,9:11],s[:,9:11],rtol=2.e-5,atol=0.)
        assert abs(s[-1,7]-s[-1,8])<1.e-9
        assert max(abs(s[-1,11:]))<1.e-9
        print('consistency check passed')
