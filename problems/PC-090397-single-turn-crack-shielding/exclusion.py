"""Certified exclusion on a closed deficit interval. No assertion below its left endpoint."""
import json
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TREE_PATH = os.path.join(SCRIPT_DIR, "data", "partA_tree.json")

NODES_L = [Fraction(1), Fraction(42, 32), Fraction(52, 32), Fraction(59, 32), Fraction(2)]
NODES_R = [Fraction(2), Fraction(74, 32), Fraction(3)]
DX_L = [NODES_L[i + 1] - NODES_L[i] for i in range(4)]
DX_R = [NODES_R[i + 1] - NODES_R[i] for i in range(2)]


def tighten_exact(box):
    a1, b1 = box[0]
    a2, b2 = box[1]
    a3, b3 = box[2]
    ad, bd = box[3]
    aR, bR = box[4]
    L1, L2, L3, L4 = [2 * dx for dx in DX_L]
    R1, R2 = [2 * dx for dx in DX_R]
    for _ in range(5):
        a1 = max(a1, Fraction(0))
        b1 = min(b1, L1)
        a2 = max(a2, a1)
        b2 = min(b2, b1 + L2)
        a1 = max(a1, a2 - L2)
        b1 = min(b1, b2)
        a3 = max(a3, a2)
        b3 = min(b3, b2 + L3)
        a2 = max(a2, a3 - L3)
        b2 = min(b2, b3)
        ad = max(ad, a3)
        bd = min(bd, b3 + L4)
        a3 = max(a3, ad - L4)
        b3 = min(b3, bd)
        aR = max(aR, Fraction(0), ad - R1)
        bR = min(bR, bd, R2)
        ad = max(ad, aR)
        bd = min(bd, bR + R1)
    if a1 > b1 or a2 > b2 or a3 > b3 or ad > bd or aR > bR:
        return None
    return [(a1, b1), (a2, b2), (a3, b3), (ad, bd), (aR, bR)]



def walls(box,n):
    # Exact breakpoints of both piecewise affine envelope functions
    knots=NODES_L+NODES_R[1:]
    ranges=[(Fraction(0),)*2]+box+[(Fraction(0),)*2]
    points=set(Fraction(1)+Fraction(2*i,n) for i in range(n+1))
    for i,(x,y) in enumerate(zip(knots,knots[1:])):
        (l,u),(r,v)=ranges[i:i+2]
        if y<=2:
            pair=y-(r-l)/2,x+(v-u)/2
        else:
            pair=x+(l-r)/2,y-(u-v)/2
        points.update(z for z in pair if x<z<y)
    for i in range(10):
        for c in [1,2,3]:
            for sign in [1,-1]:
                z=c+sign*Fraction(1,32*2**i)
                if 1<z<3:points.add(z)
    X=sorted(points)
    L,U=[],[]
    for z in X:
        i=next(i for i in range(6) if knots[i]<=z<=knots[i+1])
        x,y=knots[i:i+2]
        (l,u),(r,v)=ranges[i:i+2]
        lo,hi=(max(l,r-2*(y-z)),min(v,u+2*(z-x))) if y<=2 else (max(r,l-2*(z-x)),min(u,v+2*(y-z)))
        assert 0<=lo<=hi
        P=1-abs(z-2)
        L.append(P-lo)
        U.append(P-hi)
    assert L[0]==U[0]==L[-1]==U[-1]==0
    return X,L,U

def boxes(node,B):
    if B is None: return
    if node["leaf"]:
        yield B
        return
    i=node["dim"]
    m=Fraction(*node["mid"])
    a,b=B[i]
    assert a<m<b
    for side,J in [('left',(a,m)),('right',(m,b))]:
        D=tighten_exact(B[:i]+[J]+B[i+1:])
        if D: yield from boxes(node[side],D)

def leaves():
    with open(TREE_PATH) as f: tree=json.load(f)
    for n,a,b in [(64,Fraction(3,64),Fraction(1)),(128,Fraction(1,64),Fraction(3,64))]:
        B=[(Fraction(0),b)]*5
        B[3]=(a,b)
        for j,box in enumerate(boxes(tree['slice%d_%d'%(1 if n==64 else 2,n)],tighten_exact(B))):
            yield n,j,box

def grid(n):
    m=n//2
    return [Fraction(i*i,2*m*m) for i in range(m)]+[1-Fraction(i*i,2*m*m) for i in range(m,-1,-1)]

class Trial:
    def __init__(self, nx, ny):
        self.nx = nx
        self.ny = ny
        self.xs = np.linspace(1.0, 3.0, nx + 1)
        self.ss = 2*np.pi*np.array(grid(ny),float)
        self.dx = 2.0 / nx
        self.ds = np.diff(self.ss)[None,:]
        self.mx = nx
        self.my = ny - 1
        self.Ntot = self.mx * self.my
        self.K_max = 3 * ny
        jj = np.arange(1, ny)[:, None]
        ks = np.arange(1, self.K_max + 1, dtype=float)
        self.a_k = ks / 2.0
        self.d_k = self.a_k / np.tanh(self.a_k)
        self.l_k = np.where((ks.astype(int) % 2) == 1, 2.0 / (np.pi * np.sinh(self.a_k)), 0.0)
        sn = np.sin(self.a_k[:,None]*self.ss[None,:])
        sn[:,[0,-1]]=0
        self.M_f = -np.diff(np.diff(sn,axis=1)/self.ds,axis=1)/(np.pi*self.a_k[:,None]**2)
        self.K_dtn = np.pi * (self.M_f.T @ (self.d_k[:, None] * self.M_f))
        self.rhs_0 = np.pi * (self.M_f.T @ self.l_k)

        gp = [-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)]
        self.gpts = [(0.5 * (1 + a), 0.5 * (1 + b)) for a in gp for b in gp]
        self.w_q = 0.25 * self.dx * self.ds
        ix_g, iy_g = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        node_ix = [ix_g, ix_g + 1, ix_g, ix_g + 1]
        node_iy = [iy_g, iy_g, iy_g + 1, iy_g + 1]
        node_id = []
        for a in range(4):
            valid = (node_ix[a] < nx) & (node_iy[a] >= 1) & (node_iy[a] <= ny - 1)
            node_id.append(np.where(valid, node_ix[a] * self.my + (node_iy[a] - 1), -1))
        self.masks = [[(node_id[a] >= 0) & (node_id[b] >= 0) for b in range(4)] for a in range(4)]
        R_base = [node_id[a][self.masks[a][b]] for a in range(4) for b in range(4)]
        C_base = [node_id[b][self.masks[a][b]] for a in range(4) for b in range(4)]
        r0_i, c0_i = np.meshgrid(np.arange(self.my), np.arange(self.my), indexing="ij")
        self.R_all = np.concatenate(R_base + [r0_i.ravel()])
        self.C_all = np.concatenate(C_base + [c0_i.ravel()])
        self.rhs = np.zeros(self.Ntot)
        self.rhs[: self.my] = self.rhs_0
        self.s0 = self.ss[:-1][None, :]

    def solve_candidate(self, X, L, U):
        nx, ny, dx, ds = self.nx, self.ny, self.dx, self.ds
        dx=np.diff(np.array(X,float))[:,None]
        pL_arr,pU_arr=np.array(L,float),np.array(U,float)
        K_loc = np.zeros((nx, ny, 4, 4))
        pL0 = pL_arr[:-1, None]
        pL1 = pL_arr[1:, None]
        pU0 = pU_arr[:-1, None]
        pU1 = pU_arr[1:, None]
        dpL = (pL1 - pL0) / dx
        dpU = (pU1 - pU0) / dx
        for xi, eta in self.gpts:
            pL = (1 - xi) * pL0 + xi * pL1
            pU = (1 - xi) * pU0 + xi * pU1
            s = self.s0 + eta * ds
            H = 2.0 * np.pi + pU - pL
            J = H / (2.0 * np.pi)
            yx = dpL + (dpU - dpL) * (s / (2.0 * np.pi))
            a11 = J
            a12 = -yx
            a22 = (yx * yx + 1.0) / J
            dNx = np.array([-(1 - eta), (1 - eta), -eta, eta]) / dx[:,:,None]
            dNs = np.array([-(1 - xi), -xi, (1 - xi), xi]) / ds[:,:,None]
            for a in range(4):
                for b in range(4):
                    K_loc[:, :, a, b] += (dx*ds/4) * (
                        a11 * dNx[:,:,a] * dNx[:,:,b] + a12 * (dNx[:,:,a] * dNs[:,:,b] + dNs[:,:,a] * dNx[:,:,b]) + a22 * dNs[:,:,a] * dNs[:,:,b]
                    )
        V_all = np.concatenate([K_loc[:, :, a, b][self.masks[a][b]] for a in range(4) for b in range(4)] + [self.K_dtn.ravel()])
        K_sp = csr_matrix((V_all, (self.R_all, self.C_all)), shape=(self.Ntot, self.Ntot))
        return spsolve(K_sp, self.rhs)


def trial(X,L,U,n):
    solver=Trial(len(X)-1,n)
    u=solver.solve_candidate(X,L,U)
    A=np.zeros((solver.nx+1,n+1))
    A[:-1,1:-1]=u.reshape(solver.nx,n-1)
    return A

from functools import lru_cache
iv=mp.iv
iv.dps=40
I=iv.mpf
S=1<<36
T=1<<88
def rat(x):
    return I(x.numerator)/x.denominator

def constant():
    def c(k):
        r=iv.exp(-k)
        return (1+r)/(1-r)
    return sum(8/(iv.pi*k)*(c(k)-c(3*k)) for k in range(1,81,2))+I('1e-30')

@lru_cache(None)
def sine(i,M):
    x=iv.sin(iv.pi*i/M)*T
    a=int(x.a)
    assert x>=a-2 and x<=a+2
    return a

@lru_cache(None)
def weights(k):
    r=iv.exp(-k)
    return (k*(1+r)/(2*(1-r)), 4*iv.exp(-I(k)/2)/(iv.pi*(1-r)) if k%2 else I(0))

def boundary(u,Y,M):
    n=len(u)-1
    q=[(u[j+1]-u[j]) for j in range(n)]
    denom=[y-x for x,y in zip(Y,Y[1:])]
    parse=sum(I(v*v)/h for v,h in zip(q,denom))*M/(2*iv.pi**2*S**2)
    part=total=I(0)
    K=3*n
    for k in range(1,K+1):
        a=0
        last=0
        for j in range(n):
            idx=(k*Y[j+1])%(2*M)
            sn=sine(idx,M) if idx<=M else -sine(2*M-idx,M)
            a+=q[j]*(sn-last)//denom[j]
            last=sn
        error=4*sum(map(abs,q))+n
        f=I([a-error,a+error])*(2*M)/(T*S*iv.pi**2*k*k)
        d,l=weights(k)
        total+=d*f**2-2*l*f
        part+=k*k*f**2/4
    assert K>=192 and parse>=part
    return iv.pi*(total+I('2.000002')/K*(parse-part))+I('1e-30')

def energy(X,L,U,A,n):
    V=[[round(float(v)*S) for v in row] for row in A]
    assert all(len(row)==n+1 and row[0]==row[-1]==0 and max(map(abs,row))<=2*S for row in V)
    assert len(V)==len(X) and not any(V[-1])
    M=n*n//2
    Y=[int(v*M) for v in grid(n)]
    assert [Fraction(y,M) for y in Y]==grid(n)
    H=[2*iv.pi+rat(u-l) for l,u in zip(L,U)]
    assert all(z>5 for z in H)
    E=constant()+boundary(V[0],Y,M)
    for i,(r,s) in enumerate(zip(V,V[1:])):
        dx=X[i+1]-X[i]
        l=(L[i+1]-L[i])/dx
        u=(U[i+1]-U[i])/dx
        assert l in (-1,1) and u in (-1,1)
        l,u=int(l),int(u)
        e1=e2=e3=e4=0
        for j,(y,z) in enumerate(zip(Y,Y[1:])):
            step=z-y
            a=s[j]-r[j]
            b=r[j+1]-r[j]
            t=s[j+1]-r[j+1]-a
            c=M*l+(u-l)*y
            f=(u-l)*step
            e1+=step*(3*a*a+3*a*t+t*t)
            e2+=(6*c*a+3*c*t+3*f*a+2*f*t)*(2*b+t)
            w=3*M*M+3*c*c+3*c*f+f*f
            e3+=(w*(6*b*b+4*b*t+t*t)+step-1)//step
            e4+=(w*(6*b*b+8*b*t+3*t*t)+step-1)//step
        p,q=H[i:i+2]
        dx=rat(dx)
        E+=((p+q)*e1/dx-e2+dx*(e3/p+e4/q)/6)/(6*M*S*S)
    return E

def refined():
    with open(os.path.join(SCRIPT_DIR,'data','paths.txt')) as f:
        paths=[line.split() for line in f]
    def go(b,p):
        if b is None: return
        assert paths and paths[0][:2]==[str(n),str(j)]
        path=paths[0][2].replace('-','')
        assert path.startswith(p)
        if path==p:
            k=int(paths.pop(0)[3])
            assert k in (64,128,192,256,320)
            yield b,k,p
        else:
            i=int(path[len(p)])//2
            a,c=b[i]
            assert a<c
            m=(a+c)/2
            for side,cut in enumerate([(a,m),(m,c)]):
                yield from go(tighten_exact(b[:i]+[cut]+b[i+1:]),p+str(2*i+side))
    for n,j,B in leaves():
        for b,k,p in go(B,''):
            yield n,j,p,b,k
    assert not paths

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    count=0
    for n,j,p,box,k in refined():
        X,L,U=walls(box,k)
        A=trial(X,L,U,k)
        e=energy(X,L,U,A,k)
        print(n,j,p or '-',k,e,flush=True)
        assert e<I('0.09080000')
        count+=1
    print('certified leaves',count)
