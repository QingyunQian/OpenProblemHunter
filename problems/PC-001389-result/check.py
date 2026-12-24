def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sin,cos,sqrt,factorial,log
p,k,g=.23,.85,1.17
u=0.
def reduced(X):
    x,y,z,s,B,q,R=X
    return [2*u*z,-2*u*z-k*(y-p),u*(y-x)-k*z/2,-u*B,u*s-k*B/2,-u*R-k*q+k*(1-2*p)*s,u*q-k*R/2]
def full(A):
    D=[0j]*16
    for i in range(4):
        for j in range(4):
            a,b=i%2,j%2
            h=0j
            if i in (1,2):h-=1j*u*A[4*(3-i)+j]
            if j in (1,2):h+=1j*u*A[4*i+3-j]
            h+=k*((p if a else 1-p)*A[(i^1)*4+(j^1)] if a==b else 0)
            h-=k*((1-p)*(a+b)+p*(2-a-b))*A[i*4+j]/2
            D[i*4+j]=h
    return D
def step(F,V,h):
    # Taylor series for constant affine ODE by differences
    f0=F([0]*len(V))
    Y=V[:]
    W=F(V)
    for j in range(1,39):
        W=[a*h/j for a in W]
        Y=[a+b for a,b in zip(Y,W)]
        W=[a-b for a,b in zip(F(W),f0)]
    return Y
X=[.5,0.,0.,1.,0.,1.,0.]
states=[[float(j==index) for j in range(16)] for index in [0,10,8]]
elapsed=0.
for u,h in [(0,.1),(.83,.46),(-.7,.2),(-1.1,.32),(.13,.41)]:
    elapsed+=h
    X=step(reduced,X,h)
    states=[step(full,A,h) for A in states]
    a,b,c=states
    M=[(v+w)/2 for v,w in zip(a,b)]
    x,y,z,s,B,q,R=X
    check(abs(x-M[10]-M[15])<1e-13 and abs(y-M[5]-M[15])<1e-13)
    check(abs(M[6]-1j*z)<1e-13 and abs(M[15]-x*y+z*z)<1e-13)
    check(abs((x-p)*(y-p)-z*z+p*(.5-p)*exp(-k*elapsed))<1e-13)
    check(abs(B*B-(b[5]+b[15]-a[5]-a[15]))<1e-13)
    check(abs(c[4]+c[14]+1j*R)<1e-13)
    check(abs(s-c[8]-c[13])<1e-13 and abs(q-c[8]+c[13])<1e-13)
    print("t %.3f F %.9f trace offset %.9f"%(elapsed,(1+B*B-2*R*sin(g*elapsed))/4,x+y-2*p))

# Verify augmented generator max-norm bounds (L0 + u * L1) and corrected 2U/n Duhamel rounding bound.
def aug_mats(p_val, k_val):
    L0 = [[0.0]*8 for _ in range(8)]
    L1 = [[0.0]*8 for _ in range(8)]
    # v = (x, y, z, s, B, q, R, 1)
    L1[0][2] = 2.0
    L1[1][2] = -2.0; L0[1][1] = -k_val; L0[1][7] = k_val*p_val
    L1[2][1] = 1.0; L1[2][0] = -1.0; L0[2][2] = -k_val/2
    L1[3][4] = -1.0
    L1[4][3] = 1.0; L0[4][4] = -k_val/2
    L1[5][6] = -1.0; L0[5][5] = -k_val; L0[5][3] = k_val*(1-2*p_val)
    L1[6][5] = 1.0; L0[6][6] = -k_val/2
    return L0, L1

def inf_norm(A):
    return max(sum(abs(x) for x in row) for row in A)

def exp_aug(L0, L1, w, h):
    L = [[L0[i][j] + w*L1[i][j] for j in range(8)] for i in range(8)]
    P = [[float(i == j) for j in range(8)] for i in range(8)]
    T = [[float(i == j) for j in range(8)] for i in range(8)]
    for m in range(1, 35):
        T = [[sum(T[i][r]*L[r][j] for r in range(8))*h/m for j in range(8)] for i in range(8)]
        P = [[P[i][j] + T[i][j] for j in range(8)] for i in range(8)]
    return P

L0, L1 = aug_mats(p, k)
nL0, nL1 = inf_norm(L0), inf_norm(L1)
check(abs(nL1 - 2.0) < 1e-15)
check(abs(nL0 - k*max(2*(1-p), 1+p)) < 1e-15 and nL0 < 2*k)
U = 1.1
K = 4*(1 + U + k)
tau = 1.0
n_steps = 20
ht = tau / n_steps
P_u = exp_aug(L0, L1, U/n_steps, ht)
P_w = exp_aug(L0, L1, 0.0, ht)
cell_diff = inf_norm([[P_u[i][j] - P_w[i][j] for j in range(8)] for i in range(8)])
duhamel_bound = (2*U/n_steps) * ht * exp(K*ht)
check(cell_diff <= duhamel_bound)
# Confirm scalar eigenvalues lambda_pm match Bernoulli product spectrum of M (via d = lam+ * lam-)
a_off = x + y - 2*p
D_det = p*(0.5 - p)*exp(-k*elapsed)
disc = sqrt(a_off*a_off + 4*D_det)
lp = p + 0.5*(a_off + disc)
lm = p + 0.5*(a_off - disc)
check(abs((lp + lm) - (x + y)) < 1e-12 and abs(lp*lm - (x*y - z*z)) < 1e-12)
eta_n = tau * exp(K*tau) * (K*K*ht + 2*U/n_steps)
check(cell_diff <= eta_n)
print("norm checks ||L1||_inf=%.1f ||L0||_inf=%.6f cell_diff=%.3e <= duhamel=%.3e eta_n=%.3e" % (nL1, nL0, cell_diff, duhamel_bound, eta_n))
