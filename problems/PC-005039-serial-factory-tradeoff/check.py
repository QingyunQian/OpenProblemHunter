import sys
from decimal import Decimal as D, getcontext, ROUND_CEILING
getcontext().prec=55
def up(x):return int(x.to_integral_value(rounding=ROUND_CEILING))
def costs(name,n,g,t,b,rate):
    k=b # eps=2^-b, 0.75/2^k <= eps
    eps=D(2)**(-b)
    r=up((D(80*(k+1))).ln()/D('.1152'))
    # n controls on the all-zero flip, including control, with one final target
    # (n+1)-fold controlled phase via 2(n-1) Toffolis and CZ
    h=2*(n-1)
    # (non-T,T) logical slots per trajectory
    z=2*r*(2**(k+1)-1)
    ae=(g+z*(2*g+2*n+3+10*h)+2*r*(k+1)*6+2,t+z*(2*t+7*h))
    direct=(g+2,t)
    for budget in (None,300000):
        for mode in ('time','volume'):
            winners=[]
            for kind,(c,u),q in [('D',direct,n),('D_PEC',direct,n),('A',ae,2*n)]:
                choices=[]
                for d in range(3,62,2):
                    for f in (1,2,4,8):
                        patches=q+16*f+2
                        width=patches*2*d*d
                        if budget and width>budget:continue
                        slots=c+u*(8//f)+8
                        e=D('.1')*D(rate)**((d+1)//2)
                        p=e*patches*slots
                        if kind=='A':
                            if p>D('.05'):continue
                            shots=3
                        elif kind=='D':
                            if p>=1:continue
                            shots=up(D('7.38')/(eps*(1-p))**2)
                        else:
                            # Standard circuit-level Pauli PEC overhead gamma^2 = exp(4p)
                            # (using the same validity window p < 1 for direct comparison)
                            if p>=1:continue
                            shots=up(D('7.38')*(D(4)*p).exp()/(eps*eps))
                        time=d*slots*shots
                        score=time if mode=='time' else width*time
                        choices.append((score,width,time,d,f,shots))
                winners.append(min(choices) if choices else None)
            a,apec,best=winners
            win='-' if not a or not best else ('D' if a[0]<best[0] else 'A')
            win_pec='-' if not apec or not best else ('D_PEC' if apec[0]<best[0] else 'A')
            if "--all" in sys.argv or (name,rate,k,budget,mode) in {("R",".1",5,None,"time"),("R",".1",10,None,"time"),("R",".1",10,None,"volume"),("R",".1",15,None,"volume"),("P",".1",25,300000,"time")} or win != win_pec:
                print(name,rate,k,budget or 'free',mode,win,win_pec,a,apec,best)
for name,n,g,t in [('R',16,240,80),('P',33,420,224)]:
    for rate in ('.1','.01'):
        for b in (5,10,15,20,25):
            costs(name,n,g,t,b,rate)
