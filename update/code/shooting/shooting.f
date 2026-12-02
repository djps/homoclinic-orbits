      PROGRAM SHOOTING
C     ------- --------
C
C     Reversible shooting from the straight rod (thesis model, quaternion frame).
C     Parameters are read from a namelist file: the first command-line argument,
C     or shooting.nml in the current directory (see shooting.nml for the fields).
C
C     ncond = 2  legacy two-condition shooting in (delta, T) at a fixed reversor:
C                F1(T) = M1(T) = 0 (R = 1) or F2(T) = M2(T) = 0 (R = 2).
C                For epsilon > 0 the third condition e3(T) is NOT zero: these
C                orbits are only near-homoclinic (the defect is printed).
C     ncond = 3  all three reversibility conditions, F1 = M1 = e31 = 0 (R = 1) or
C                F2 = M2 = e32 = 0 (R = 2), with (delta, T, p) as unknowns, where p
C                is the parameter named by ifree (1: lambda, 2: epsilon).
C                The extra unknown must be a parameter: for the straight rod the
C                reversor angle is the same symmetry direction as delta.
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z)
      COMMON /PAR/xnu,xrho,xm,xgamma,xsigma,xepsilon,xlambda,xT,xdelta
      COMMON /CONST/epsilon,tolx,tolf,pi,nmax,NNR,NR0
      DIMENSION vector1(10), vector2(10)
      CHARACTER*256 fname
      INTEGER ncond, ifree
      NAMELIST /params/ xnu, xrho, xm, xgamma, xsigma, xepsilon,
     +                    xlambda, xdelta, xT, epsilon, tolx, tolf, nmax,
     +                    R, ncond, ifree
C
C     defaults (the values hard-coded in the original program)
	xnu      = 1.d0/3.d0
	xrho     = 0.d0
	xm       = 17.d0/10.d0
	xgamma   = 0.d0
	xsigma   = 0.d0
	xepsilon = 0.d0
	xlambda  = 0.d0
	xT       = 0.d0
	xdelta   = 0.d0
	epsilon  = 1.d-5
	tolx     = 1.d-12
	tolf     = 1.d-12
	nmax     = 15
	R        = 1
	ncond    = 2
	ifree    = 1
	pi       = 4.d0*datan(1.d0)
C
	fname = 'shooting.nml'
	if (command_argument_count().ge.1) call get_command_argument(1, fname)
	open(unit=1, file=fname, status='old', iostat=ios)
	if (ios.ne.0) then
		write(6,*) "cannot open parameter file ", trim(fname)
		stop 1
	end if
	read(1, nml=params)
	close(1)
C
	write(6, *) " "
	write(6, '(" parameter file = ", a)') trim(fname)
	write(6, '(" nu       = ", 1f12.8)') xnu
	write(6, '(" xrho     = ", 1f12.8)') xrho
	write(6, '(" xm       = ", 1f12.8)') xm
	write(6, '(" xgamma   = ", 1f12.8)') xgamma
	write(6, '(" xsigma   = ", 1f12.8)') xsigma
	write(6, '(" xepsilon = ", 1f12.8)') xepsilon
	write(6, '(" xlambda  = ", 1f12.8)') xlambda
	write(6, '(" R = ", i1, "   conditions = ", i1)') nint(R), ncond
	write(6, *) " "
C
	ierr = 0
	call monodromy(vector1, vector2, idid)
C
	if (idid.eq.1) then
		write(6, '(" initial delta, T = ", 2f16.10)') xdelta, xT
		print*, " "
		if (ncond.eq.3) then
			call newton3(R, ifree, vector1, vector2, ierr)
		else
			call newton(R, vector1, vector2, ierr)
			call defect3(R, vector1, vector2)
		end if
	end if
C
	if (ierr.eq.1) call postprocess(vector1, vector2)
C
      END
