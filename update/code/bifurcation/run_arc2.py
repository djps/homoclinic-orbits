import numpy as np
from loop import *
from flows import refine

TW=2*np.pi
eps=1e-2
N=48
b=list(np.load('basis_arc2.npy'))
B0=[v.copy() for v in b]

for k in range(1,N+1):
    x = loop_point(2*np.pi*k/N, eps)
    nb=[]
    for v in b:
        w, res = refine(x, v)
        if res>1e-8: raise SystemExit('failed at k=%d res=%.1e'%(k,res))
        nb.append(w)
    b=nb
  
M=np.array([B0[0][:2], B0[1][:2]]).T

print('arc 2 helix: final basis in terms of initial (b1,b2,twist):')

for v in b:
    a1, a2 = np.linalg.solve(M,v[:2]) 
    kk = (v[2]-round(a1)*B0[0][2] - round(a2)*B0[1][2]) / TW
    print('  ', np.round([a1, a2, kk],6))
# which combination is invariant: the vanishing cycle, check its linearisation at the helix
