      SUBROUTINE SHOOT3(R,vector1,vector2,G,DG)
C     ---------- ------
C
C     Integrate from the straight rod at the current (xdelta, xT) with the
C     variational equations of USRFUN_N and return the three reversibility
C     conditions G and their derivatives DG(:,1) = d/d delta, DG(:,2) = d/dT.
C       R = 1:  G = (F1, M1, e31),  e31 = 2 (q1 q3 - q2 q4)  (B1 = M lambda e31)
C       R = 2:  G = (F2, M2, e32),  e32 = 2 (q1 q4 + q2 q3)  (B2 = M lambda e32)
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /PAR/xnu,xrho,xm,xgamma,xsigma,xepsilon,xlambda,xT,xdelta
      COMMON /CONST/epsilon,tolx,tolf,pi,nmax,NNR,NR0
      PARAMETER (n=30, nrdens=30, lrpar=1, lipar=1)
      PARAMETER (lwork=11*n+8*nrdens+20, liwork=nrdens+20)
      DIMENSION G(3),DG(3,2),vector1(10),vector2(10)
      DIMENSION y(n),work(lwork),iwork(liwork),rpar(lrpar),ipar(lipar)
      EXTERNAL USRFUN_N, SOLOUT_N
C
	do i = 1,10
		y(i)    = epsilon*( dcos(xdelta)*vector1(i) + dsin(xdelta)*vector2(i) )
		y(i+10) = epsilon*( dcos(xdelta)*vector2(i) - dsin(xdelta)*vector1(i) )
		y(i+20) = 0.d0
	end do
	y(3)  = 1.d0 + y(3)
	y(6)  = 1.d0 + y(6)
	y(10) = 1.d0 + y(10)
	do i = 1,lwork
		work(i) = 0.d0
	end do
	do i = 1,liwork
		iwork(i) = 0
	end do
	x    = 0.d0
	xend = 1.d0
	call dop853(n,usrfun_n,x,y,xend,tolx,tolf,0,solout_n,0,work,lwork,iwork,liwork,rpar,ipar,idid)
C
	if (R.eq.1) then
		k1 = 1
		k2 = 4
	else
		k1 = 2
		k2 = 5
	end if
	G(1) = y(k1)
	G(2) = y(k2)
	DG(1,1) = y(k1+10)
	DG(2,1) = y(k2+10)
	DG(1,2) = y(k1+20)
	DG(2,2) = y(k2+20)
	q1 = y(7)
	q2 = y(8)
	q3 = y(9)
	q4 = y(10)
	do j = 1,2
		w1 = y(7+10*j)
		w2 = y(8+10*j)
		w3 = y(9+10*j)
		w4 = y(10+10*j)
		if (R.eq.1) then
			DG(3,j) = 2.d0*( w1*q3 + q1*w3 - w2*q4 - q2*w4 )
		else
			DG(3,j) = 2.d0*( w1*q4 + q1*w4 + w2*q3 + q2*w3 )
		end if
	end do
	if (R.eq.1) then
		G(3) = 2.d0*( q1*q3 - q2*q4 )
	else
		G(3) = 2.d0*( q1*q4 + q2*q3 )
	end if
C
      RETURN
      END
C
C
C
      SUBROUTINE NEWTON3(R,ifree,vector1,vector2,idid)
C     ---------- -------
C
C     Newton for the three reversibility conditions in (delta, T, p),
C     p = xlambda (ifree = 1) or xepsilon (ifree = 2).  The p-column of the
C     Jacobian is a central difference (two extra integrations per step).
C     Note: vector1, vector2 (the unstable direction from MONODROMY) are kept
C     from the starting parameters; their change with p only moves the start
C     point within O(epsilon) of the unstable manifold.
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /PAR/xnu,xrho,xm,xgamma,xsigma,xepsilon,xlambda,xT,xdelta
      COMMON /CONST/epsilon,tolx,tolf,pi,nmax,NNR,NR0
      DIMENSION vector1(10),vector2(10),G(3),DG(3,2),Gp(3),Gm(3),A(3,3),b(3)
      INTEGER ipiv(3), ifree
C
	idid = 2
	write(6,'(a)') " n   delta              T                  p                  |G|"
	do it = 0,nmax
		call shoot3(R,vector1,vector2,G,DG)
		gn = dabs(G(1)) + dabs(G(2)) + dabs(G(3))
		write(6,'(i2,3f19.13,1e12.3)') it, xdelta, xT, pget(ifree), gn
		if (gn.lt.tolf) then
			idid = 1
			exit
		end if
		p0 = pget(ifree)
		h  = 1.d-6*max(1.d0, dabs(p0))
		call pset(ifree, p0 + h)
		call shoot3(R,vector1,vector2,Gp,DG)
		call pset(ifree, p0 - h)
		call shoot3(R,vector1,vector2,Gm,DG)
		call pset(ifree, p0)
		call shoot3(R,vector1,vector2,G,DG)
		do i = 1,3
			A(i,1) = DG(i,1)
			A(i,2) = DG(i,2)
			A(i,3) = (Gp(i) - Gm(i))/(2.d0*h)
			b(i)   = -G(i)
		end do
		call dgesv(3,1,A,3,ipiv,b,3,info)
		if (info.ne.0) then
			write(6,*) "singular Jacobian, info =", info
			return
		end if
		xdelta = xdelta + b(1)
		xT     = xT + b(2)
		call pset(ifree, p0 + b(3))
		if (dabs(b(1)) + dabs(b(2)) + dabs(b(3)).lt.tolx) then
			call shoot3(R,vector1,vector2,G,DG)
			gn = dabs(G(1)) + dabs(G(2)) + dabs(G(3))
			write(6,'(i2,3f19.13,1e12.3)') it+1, xdelta, xT, pget(ifree), gn
			idid = 1
			exit
		end if
	end do
	print*, " "
	if (idid.eq.1) then
		print*, "converged: all three reversibility conditions hold"
	else
		print*, "not converged"
	end if
	write(6,'("  delta   = ", 1e22.14)') xdelta
	write(6,'("  T       = ", 1e22.14)') xT
	write(6,'("  lambda  = ", 1e22.14)') xlambda
	write(6,'("  epsilon = ", 1e22.14)') xepsilon
	write(6,'("  G       = ", 3e12.3)') G
	print*, " "
C
      RETURN
      END
C
C
C
      SUBROUTINE DEFECT3(R,vector1,vector2)
C     ---------- -------
C     After two-condition shooting: report the omitted third condition.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /PAR/xnu,xrho,xm,xgamma,xsigma,xepsilon,xlambda,xT,xdelta
      DIMENSION vector1(10),vector2(10),G(3),DG(3,2)
	call shoot3(R,vector1,vector2,G,DG)
	write(6,'("  third condition e3(T) = ", 1e19.12,
     +  "   (zero only for a true homoclinic orbit)")') G(3)
	print*, " "
      RETURN
      END
C
C
C
      DOUBLE PRECISION FUNCTION PGET(ifree)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /PAR/xnu,xrho,xm,xgamma,xsigma,xepsilon,xlambda,xT,xdelta
	if (ifree.eq.1) then
		pget = xlambda
	else
		pget = xepsilon
	end if
      RETURN
      END
C
      SUBROUTINE PSET(ifree, p)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /PAR/xnu,xrho,xm,xgamma,xsigma,xepsilon,xlambda,xT,xdelta
	if (ifree.eq.1) then
		xlambda = p
	else
		xepsilon = p
	end if
      RETURN
      END
