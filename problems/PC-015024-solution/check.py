# SPDX-License-Identifier: Apache-2.0
"""Check the finite preparation identities, non-CP boundary and CP repair."""
import numpy as np
from itertools import combinations

d = 4
I = np.eye(d,dtype=complex)

def projector(v):
    return np.outer(v,v.conj())

def marginal(j):
    return j.reshape(d,d,d,d).trace(axis1=0,axis2=2)

h = np.stack([projector(v) for v in I])
om = projector(I.ravel()/np.sqrt(d))
rhs = sum(np.kron(p,p) for p in h)/d
setp = list(h)
weight = 1
for i,j in combinations(range(d),2):
    for phase, factor in [(1,1),(1j,-1)]:
        a,b = [projector((I[i]+s*phase*I[j])/np.sqrt(2)) for s in (1,-1)]
        setp.extend([a,b])
        assert np.allclose(a+b,h[i]+h[j])
        rhs += factor*np.kron(a-b,a-b)/(2*d)
        weight += 4/(2*d)
assert np.allclose(rhs,om)
assert weight==7 and len(setp)==28
assert np.linalg.matrix_rank(np.reshape(setp,(28,16)))==16
print("28 projectors, full span, Choi coefficient norm",int(weight))

def partial_t(m):
    return m.reshape(d,d,d,d).transpose(2,1,0,3).reshape(d*d,d*d)

swapd = partial_t(om)
ev = np.linalg.eigvalsh(swapd)
assert np.allclose(ev,[-.25]*6+[.25]*10)
print("partial transpose minimum and multiplicity",ev[0],int(sum(ev<0)))

for alpha in np.linspace(0,1,41):
    # Positive TP map: mixture of transposition and complete depolarization.
    J = alpha*swapd+(1-alpha)*np.eye(d*d)/(d*d)
    eig,V = np.linalg.eigh(J)
    neg = (V*np.maximum(0,-eig)) @ V.conj().T
    pos = J+neg
    r = np.trace(neg).real
    T = marginal(neg)
    filler = np.kron(h[0],r*I-T)/(1+d*r)
    Jnew = pos/(1+d*r)+filler
    assert np.allclose(marginal(Jnew),I/d)
    assert min(np.linalg.eigvalsh(Jnew))>-1e-12
    first, second = d*r*pos/(1+d*r), neg+filler
    assert np.allclose(J-Jnew,first-second)
    assert np.allclose(marginal(first),marginal(second))
    assert max(np.linalg.eigvalsh(d*marginal(first)))<=d*r+1e-12
print("41 normalized Choi repairs checked")

# A branch-controlled field with nontrivial decoherence.
z = np.array([[1,1],[1,1j],[1,-1],[1,-1j]])/np.sqrt(2)
C = z @ z.conj().T
assert np.allclose(np.diag(C),1) and min(np.linalg.eigvalsh(C))>-1e-12
for p in setp:
    labels = np.array([0,1,1j,1-1j])
    # Compare direct matrix-unit action to diagonal Kraus operators.
    rho = projector(labels/np.linalg.norm(labels))
    u = np.kron(rho,p)
    out = sum(np.kron(np.diag(a),I) @ u @ np.kron(np.diag(a.conj()),I) for a in z.T)
    assert np.allclose(out,np.kron(C*rho,p))
    assert np.allclose(marginal(out),p)
print("branch Gram model preserves every tested reference state")

import subprocess,sys
from pathlib import Path
subprocess.run([sys.executable,"-IB",str(Path(__file__).with_name("sharp.py"))],check=True,
               stdout=subprocess.PIPE)
print("sharp disturbance and preparation-set checks passed")

subprocess.run([sys.executable,"-IB",str(Path(__file__).with_name("gravity.py"))],check=True,
               stdout=subprocess.PIPE)
print("material reference tests passed")
