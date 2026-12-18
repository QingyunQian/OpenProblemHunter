from math import comb,exp
from fractions import Fraction as F
N=400
for k in (F(2),F(1,2)):
    for T in (F(9,20),F(11,20)):
        K=1+k
        J=1/K
        c=K-1/T
        if (c>0)!=(k==2) or 2*(1+K)<=c:
            raise ArithmeticError
        # Direct evaluation for orientation, no Monte Carlo.
        xs=[(2*i-N)/N for i in range(N+1)]
        w=[comb(N,i)*exp(float(J/T)*N*(x*x-1)/2) for i,x in enumerate(xs)]
        y=sum(a*x*x for a,x in zip(w,xs))/sum(w)
        if (k==2 and y>.03) or (k!=2 and y<.3):
            raise ArithmeticError
        print("loading",k,"temperature",T,"cubic constant",c,"mean square %.6f"%y)

# Exact stray node-to-ground capacitance Cg screening check on N=20 vs N=200 cells (C=1, k=1/2, Cg/C=1e-4)
from math import acosh
C=1.0
Cg=1e-4
xi_g=1.0/acosh(1.0+Cg/(2.0*C))
# Open-chain screened ladder of N+1 node potentials with series end capacitance C_end = C/(N*k), k=0.5:
# Equivalent discrete-screened coupling along loop: compute exact tridiagonal solve for uniform staggered polarization
def retention_ratio(N, C_val, Cg_val, k_val):
    # Nodes 0..N around closed loop through end spring C_end = C_val / (N * k_val):
    # Build (N+1)x(N+1) dense exact matrix for N <= 250 using Gauss elimination (pure stdlib)
    Cend=C_val/(N*k_val)
    n=N+1
    # Cell j connects node j and j+1 for j=0..N-1 with C_val and bias +/-q; node N connects to 0 via Cend
    # Ground capacitance Cg_val on internal floating nodes j=1..N-1; ground node 0 has reference V_0 = 0, so solve on nodes 1..N (size N)
    A=[[0.0]*N for _ in range(N)]
    rhs=[0.0]*N # dipole sources for uniform staggered s_j * eps_j = +1 => node j has +1, node j+1 has -1 (net 0 at internal nodes! wait: uniform polarization creates dipole charge at ends!)
    # Check both: (a) uniform staggered charge order (p_j = +1 => boundary charge at node 0 and N),
    # Wait: what is the effective capacitive energy of N equal dipoles of strength +1?
    for j in range(N):
        # Cell j between node j and j+1 (node 0 fixed to ground V_0=0)
        if j>0:
            A[j-1][j-1]+=C_val
            rhs[j-1]+=1.0
        A[j][j]+=C_val
        rhs[j]-=1.0
        if j>0:
            A[j-1][j]-=C_val
            A[j][j-1]-=C_val
    # End capacitor Cend between node N and node 0 (fixed V_0=0)
    A[N-1][N-1]+=Cend
    # Stray ground capacitance Cg_val on floating nodes 1..N-1
    for j in range(1,N):
        A[j-1][j-1]+=Cg_val
    # Gaussian elimination
    for col in range(N):
        piv=max(range(col,N),key=lambda r:abs(A[r][col]))
        A[col],A[piv]=A[piv],A[col]
        rhs[col],rhs[piv]=rhs[piv],rhs[col]
        div=A[col][col]
        for r in range(col+1,N):
            f=A[r][col]/div
            for c in range(col,N):
                A[r][c]-=f*A[col][c]
            rhs[r]-=f*rhs[col]
    V=[0.0]*N
    for r in range(N-1,-1,-1):
        V[r]=(rhs[r]-sum(A[r][c]*V[c] for c in range(r+1,N)))/A[r][r]
    # Total capacitive energy E_stiff(V) with Cg=0 vs Cg>0: uniform mode gain proportional to rhs^T V / N!
    # At Cg=0, K = k + 1/C => ideal coupling energy per cell = (rhs^T V)/(2N)? Check ratio to Cg=0!
    return sum(rhs[i]*V[i] for i in range(N))/N

r20=retention_ratio(20,C,Cg,0.5)/retention_ratio(20,C,0.0,0.5)
r200=retention_ratio(200,C,Cg,0.5)/retention_ratio(200,C,0.0,0.5)
print("stray Cg/C=1e-4 xi_g=%.2f retention N=20: %.6f N=200: %.6f"%(xi_g,r20,r200))
