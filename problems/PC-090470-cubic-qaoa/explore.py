from collections import defaultdict
import sys
M=defaultdict(list)
F=defaultdict(list)
ct=defaultdict(int)
for line in open('table.txt'):
    i,f,*z=line.split()
    a,b,c,d,e,u,v,w,x,y,h=map(int,z[:11])
    f=float(f)
    val=1000*(.7923984287635134-f)+44*b-40*v-2*h+2*(d-x)
    key=(a,min(1,u),min(1,c),min(1,e))
    ct[key]+=1
    def add(M,k,t):
        if len(M[k])<3 or t>M[k][-1]:
            M[k].append(t);M[k].sort(reverse=True);del M[k][3:]
    add(M,key,(val,line.rstrip()))
    add(F,(a,min(1,u),min(1,v)),(val-33*c-e,line.rstrip()))
for k in sorted(M):
    print(k,ct[k],round(M[k][0][0],4),M[k][0][1])
print('with 5-7')
for k in sorted(F):
    print(k,round(F[k][0][0],4),F[k][0][1])
