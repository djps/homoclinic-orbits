import numpy as np
exec(open('dirac.py').read().split("for trial")[0])
nu=0.8; mt=np.array([0.3,-0.7,0.5]); nt=np.array([0.4,0.9,-0.2])
y=np.concatenate([mt-K*nu*e3, nt-nu*mt, -nu*nt]); P=Pi(y); D=dphi(nu); C=D@P@D.T
print('C =\n',np.round(C,4))
w,V=np.linalg.eig(C); k=V[:,np.argmin(abs(w))].real; Gp=(K*nu**2*e3+nu*mt+nt)/nu**2
print('kernel of C ~', np.round(k/np.linalg.norm(k),4), '  Gp/|Gp| =', np.round(Gp/np.linalg.norm(Gp),4))
Xpsi=P@(D.T@k)
xg=np.concatenate([Xpsi[0:3],-Xpsi[6:9]/nu])
# fit X_psi as heavy-top Hamiltonian field of a combination of natural functions of (mt,nt)
HT=heavy_top(mt,nt)
grads={'|mt|^2/2':np.r_[mt,0,0,0],'mt3':np.r_[e3,0,0,0],'nt3':np.r_[0,0,0,e3],'|nt|^2/2':np.r_[0,0,0,nt],'mt.nt':np.r_[nt,mt],
       'mt.e3*|..|':np.r_[0,0,0,0,0,0]}
names=['|mt|^2/2','mt3','nt3']
A=np.column_stack([HT@grads[n] for n in names]); c,res,_,_=np.linalg.lstsq(A,xg,rcond=None)
print('X_psi = heavy-top flow of', ' + '.join('%.4f %s'%(ci,n) for ci,n in zip(c,names)),'  residual %.1e'%np.linalg.norm(A@c-xg))
print('|k| scaling: k.Gp/|Gp|^2 =', k@Gp/(Gp@Gp))
