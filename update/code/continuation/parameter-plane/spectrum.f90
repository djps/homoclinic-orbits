!----------------------------------------------------------------------
! spectrum.f90 : curves in the (lambda, m) plane on which the spectrum of the monodromy matrix changes type.
! Replaces pp.f (kept for reference), whose defining function |mu_max|^2 - 1 was not regular.
!
! The 6-dimensional linear system of pp.f (USRFUN there, rewritten below) has period L = 4 pi / (1 + nu).
! Its monodromy matrix M is symplectic-like: det M = 1 and the characteristic polynomial is palindromic,
!   p(mu) = mu^6 - a1 mu^5 + a2 mu^4 - a3 mu^3 + a2 mu^2 - a1 mu + 1,
! so with s = mu + 1/mu,   mu^-3 p(mu) = q(s) = s^3 - a1 s^2 + (a2 - 3) s + (2 a1 - a3).
! Each root s gives a pair of multipliers: s real in (-2,2) -> elliptic pair on |mu| = 1, s real outside
! [-2,2] -> hyperbolic real pair, s complex -> complex quartet.  The type changes only where
!   PAR(8) = 1 :  g = q(2)     (a pair passes through mu = +1)
!   PAR(8) = 2 :  g = q(-2)    (a pair passes through mu = -1)
!   PAR(8) = 3 :  g = disc(q)  (two s values collide: Krein collision inside (-2,2), real collision outside)
! All three are polynomials in the entries of M, hence smooth in (m, lambda).
!   PAR(8) = 0 :  g = U(1) - PAR(1)  (scan: m follows PAR(1), the g's are monitored)
!
! Unknown U(1) = m.  PAR(1) = m (scan only), PAR(2) = lambda, PAR(3) = eps0, PAR(4) = alpha, PAR(5) = beta,
! PAR(6) = nu, PAR(7) = rho.  Output (PVLS): PAR(9) = q(2), PAR(10) = q(-2), PAR(11) = disc(q),
! PAR(12) = number of elliptic pairs (s real in (-2,2)), PAR(13) = max |mu|.
!
! M is integrated with fixed-step RK4 (NSTEP steps), so g is a smooth function of the parameters, which
! AUTO's difference Jacobian needs (the adaptive DOP853 of pp.f makes it only piecewise smooth).
!----------------------------------------------------------------------
MODULE spectrum_mod
  IMPLICIT NONE
  INTEGER, PARAMETER :: dp = KIND(1.0D0), NSTEP = 4000
CONTAINS
  SUBROUTINE rhs(x, Y, F, P)   ! d/dx of the 6 x 6 fundamental matrix Y; P = PAR(1:7)
    DOUBLE PRECISION, INTENT(IN) :: x, Y(6,6), P(7)
    DOUBLE PRECISION, INTENT(OUT) :: F(6,6)
    DOUBLE PRECISION :: xm, lam, eps, nu, rho, q3, q4, A(6,6), L
    xm = P(1); lam = P(2); nu = P(6); rho = P(7)
    eps = P(3) + P(4)*ATAN(P(5)*lam)**2
    q3 = COS(x*(1+nu)/2); q4 = -SIN(x*(1+nu)/2); L = 2*lam*(1+eps)
    A = 0
    A(1,2) = 1+nu;  A(1,4) = -1;   A(1,5) = L*q4;   A(1,6) = L*q3
    A(2,1) = -(1+nu); A(2,3) = 1+rho; A(2,5) = -L*q3; A(2,6) = L*q4
    A(3,2) = (1+eps)/xm**2;  A(3,4) = nu
    A(4,1) = -(1+eps)/xm**2; A(4,3) = rho-nu
    A(5,3) = (1+rho)*q4/2;  A(5,4) = -q3/2;  A(5,6) = (1+nu)/2
    A(6,3) = (1+rho)*q3/2;  A(6,4) = q4/2;   A(6,5) = -(1+nu)/2
    F = MATMUL(A, Y)
  END SUBROUTINE rhs

  SUBROUTINE monodromy(P, M)
    DOUBLE PRECISION, INTENT(IN) :: P(7)
    DOUBLE PRECISION, INTENT(OUT) :: M(6,6)
    DOUBLE PRECISION :: x, h, k1(6,6), k2(6,6), k3(6,6), k4(6,6)
    INTEGER :: i
    M = 0
    DO i = 1, 6
      M(i,i) = 1
    END DO
    h = 16*ATAN(1.0D0)/(1+P(6))/NSTEP
    x = 0
    DO i = 1, NSTEP
      CALL rhs(x, M, k1, P)
      CALL rhs(x+h/2, M+h/2*k1, k2, P)
      CALL rhs(x+h/2, M+h/2*k2, k3, P)
      CALL rhs(x+h, M+h*k3, k4, P)
      M = M + h/6*(k1 + 2*k2 + 2*k3 + k4)
      x = x + h
    END DO
  END SUBROUTINE monodromy

  SUBROUTINE reduced(P, b)   ! q(s) = s^3 + b(1) s^2 + b(2) s + b(3)
    DOUBLE PRECISION, INTENT(IN) :: P(7)
    DOUBLE PRECISION, INTENT(OUT) :: b(3)
    DOUBLE PRECISION :: M(6,6), M2(6,6), t1, t2, t3, a1, a2, a3
    CALL monodromy(P, M)
    M2 = MATMUL(M, M)
    t1 = tr(M); t2 = tr(M2); t3 = tr(MATMUL(M2, M))
    a1 = t1                              ! Newton's identities: elementary symmetric functions e1..e3
    a2 = (t1*a1 - t2)/2
    a3 = (t1*a2 - t2*a1 + t3)/3
    b = (/ -a1, a2 - 3, 2*a1 - a3 /)
  END SUBROUTINE reduced

  DOUBLE PRECISION FUNCTION tr(A)
    DOUBLE PRECISION, INTENT(IN) :: A(6,6)
    INTEGER :: i
    tr = 0
    DO i = 1, 6
      tr = tr + A(i,i)
    END DO
  END FUNCTION tr

  SUBROUTINE functions(b, g)   ! g = (q(2), q(-2), disc q)
    DOUBLE PRECISION, INTENT(IN) :: b(3)
    DOUBLE PRECISION, INTENT(OUT) :: g(3)
    DOUBLE PRECISION :: B1, C, D
    B1 = b(1); C = b(2); D = b(3)
    g(1) = 8 + 4*B1 + 2*C + D
    g(2) = -8 + 4*B1 - 2*C + D
    g(3) = B1**2*C**2 - 4*C**3 - 4*B1**3*D - 27*D**2 + 18*B1*C*D
  END SUBROUTINE functions

  SUBROUTINE classify(b, nell, mumax)   ! roots of q -> elliptic pairs and the largest |mu|
    DOUBLE PRECISION, INTENT(IN) :: b(3)
    DOUBLE PRECISION, INTENT(OUT) :: nell, mumax
    COMPLEX(dp) :: s(3), mu
    DOUBLE PRECISION :: comp(3,3), wr(3), wi(3), work(12), dum(1,1)
    INTEGER :: i, info
    comp = 0                          ! companion matrix of q
    comp(1,:) = -b
    comp(2,1) = 1; comp(3,2) = 1
    CALL DGEEV('N', 'N', 3, comp, 3, wr, wi, dum, 1, dum, 1, work, 12, info)
    nell = 0; mumax = 1
    DO i = 1, 3
      s(i) = CMPLX(wr(i), wi(i), dp)
      IF (ABS(wi(i)) < 1D-12 .AND. ABS(wr(i)) < 2) nell = nell + 1
      mu = (s(i) + SQRT(s(i)**2 - 4))/2      ! mu and 1/mu are the roots of mu^2 - s mu + 1
      mumax = MAX(mumax, ABS(mu), 1/ABS(mu))
    END DO
  END SUBROUTINE classify
END MODULE spectrum_mod

SUBROUTINE FUNC(NDIM, U, ICP, PAR, IJAC, F, DFDU, DFDP)
  USE spectrum_mod
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,NDIM), DFDP(NDIM,*)
  DOUBLE PRECISION :: P(7), b(3), g(3)
  INTEGER :: k
  k = NINT(PAR(8))
  IF (k == 0) THEN
    F(1) = U(1) - PAR(1)
    RETURN
  END IF
  P = PAR(1:7); P(1) = U(1)
  CALL reduced(P, b)
  CALL functions(b, g)
  F(1) = g(k)
END SUBROUTINE FUNC

SUBROUTINE STPNT(NDIM, U, PAR, T)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(IN) :: T
  ! scan start: m = 1.5 at lambda = 0.05, thesis rod nu = 1/3, no extensibility terms
  PAR(1:8) = (/ 1.5D0, 0.05D0, 0D0, 0D0, 0D0, 1D0/3, 0D0, 0D0 /)
  U(1) = PAR(1)
END SUBROUTINE STPNT

SUBROUTINE PVLS(NDIM, U, PAR)
  USE spectrum_mod
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: PAR(*)
  DOUBLE PRECISION :: P(7), b(3), g(3)
  P = PAR(1:7); P(1) = U(1)
  CALL reduced(P, b)
  CALL functions(b, g)
  PAR(9:11) = g
  CALL classify(b, PAR(12), PAR(13))
END SUBROUTINE PVLS

SUBROUTINE BCND
END SUBROUTINE BCND
SUBROUTINE ICND
END SUBROUTINE ICND
SUBROUTINE FOPT
END SUBROUTINE FOPT
