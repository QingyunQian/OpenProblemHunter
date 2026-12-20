# SPDX-License-Identifier: Apache-2.0
"""Unsimplified random-phase ensemble with two color channels."""
from verify import *

def ensemble():
    tau=500
    dt=ns/tau
    delay=tau//2
    phases=np.array([[a,b] for a in [1.,1j,-1.,-1j] for b in [1.,1j,-1.,-1j]])
    channels=out*phases
    power=abs(channels)**2
    R=power.sum(1)
    t,ref,_=evolve(1.,-.85,tau,duration=3.)
    A=np.ones(len(phases),complex)
    ring=np.zeros((delay,16,2),complex)
    P=np.zeros((16,2))
    variance=0.
    discrepancy=0.
    for j in range(len(t)-1):
        inc=-.85*ring[j%delay]
        mid=(A-dt/2*(channels.conj()*inc).sum(1))/(1+dt*R/4)
        fields=inc+channels*mid[:,None]
        A=2*mid-A
        P+=dt*(abs(fields)**2-abs(inc)**2)
        ring[j%delay]=fields
        assert np.linalg.norm(fields.mean(0))<1.e-9
        assert abs(np.vdot(fields[:,0],fields[:,1]))<1.e-6
        variance=max(variance,np.mean(abs(fields[:,0])**2))
        discrepancy=max(discrepancy,np.max(abs(abs(A)**2-ref[j+1,0])),
                        np.max(abs(P-ref[j+1,1:3])))
    print("16 members at 1500 steps, maximum deviation %.5g"%discrepancy)
    print("peak mean UV flux in quanta/s %.9g"%variance)
    assert discrepancy<2.e-11 and variance>1.e9
    print("OK")
if __name__=="__main__":
    ensemble()
