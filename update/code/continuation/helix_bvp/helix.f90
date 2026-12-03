!  Reversible helix homoclinic orbits as an AUTO boundary value problem (IPS = 4): independent check of
!  todo task 3 (the 1-, 3-, 5-, 7-pulse families continued in the helix amplitude w1).
!
!  HomCont cannot be used: the orbit leaves the helix y_h and returns to a rotated copy Q_b y_h, so its end
!  equilibrium lies on a circle of equilibria and is not isolated.  Reversibility removes the end point:
!  the half orbit from y_h to Fix(R_a) is computed, and its mirror image under R_a closes it on Q_{2a} y_h.
!  This is the formulation of reversible_shooting.Shooter, written as a BVP:
!
!     u' = T f(u),  t in [0, 1]                         (Rod: 1/J = PAR(10) eps, 1/K_a = eps, K = 1, K3 = 3/4)
!     u(0) = y_h + d0 Re(e^{i delta} v)                 (9 conditions)
!     m(1).u_a = n(1).u_a = B(1).u_a = 0, u_a = (cos a, sin a, 0)   (3 conditions: u(1) in Fix(R_a))
!
!  y_h (with rate c) is the relative equilibrium continued from small_helix(m3, n3, B3, w1) at fixed Casimirs
!  and m3; v is its leading unstable eigenvector of X_H - c X_m3, scaled to norm 1 with component 4 real
!  positive (Python phase_ref = 3), so delta is the Python delta.  Both are recomputed in BCND, so w1 and eps
!  can vary.
!
!  PAR(1) = eps, PAR(2) = w1, PAR(3) = delta, PAR(4) = T, PAR(5) = a, PAR(6) = d0, PAR(7:9) = (m3, n3, B3),
!  PAR(10) = 1/J factor (2: Rod(eps)).  Output (PVLS): PAR(11) = helix amplitude (distance from the rod's
!  twist orbit), PAR(12) = c, PAR(13) = Re of the unstable eigenvalue.
!  NBC = 12, NINT = 0: 12 - 9 + 1 = 4 free parameters, e.g. ICP = [2, 3, 4, 5].
MODULE helix_mod
  IMPLICIT NONE
  DOUBLE PRECISION, PARAMETER :: K = 1D0, K3 = 0.75D0
CONTAINS
  FUNCTION cr(x, y)
    DOUBLE PRECISION, INTENT(IN) :: x(3), y(3)
    DOUBLE PRECISION :: cr(3)
    cr = (/ x(2)*y(3) - x(3)*y(2), x(3)*y(1) - x(1)*y(3), x(1)*y(2) - x(2)*y(1) /)
  END FUNCTION cr

  FUNCTION rhs(y, iJ, iKa)
    DOUBLE PRECISION, INTENT(IN) :: y(9), iJ, iKa
    DOUBLE PRECISION :: rhs(9), u(3), g(3)
    u = (/ y(1)/K, y(2)/K, y(3)/K3 /)
    g = (/ iJ*y(4), iJ*y(5), 1D0 + iKa*y(6) /)
    rhs(1:3) = cr(y(1:3), u) + cr(y(4:6), g)
    rhs(4:6) = cr(y(4:6), u) + cr(y(7:9), g)
    rhs(7:9) = cr(y(7:9), u)
  END FUNCTION rhs

  FUNCTION xm3(y)               ! Hamiltonian vector field of m3 (infinitesimal twist)
    DOUBLE PRECISION, INTENT(IN) :: y(9)
    DOUBLE PRECISION :: xm3(9)
    xm3 = (/ y(2), -y(1), 0D0, y(5), -y(4), 0D0, y(8), -y(7), 0D0 /)
  END FUNCTION xm3

  FUNCTION casimirs(y)
    DOUBLE PRECISION, INTENT(IN) :: y(9)
    DOUBLE PRECISION :: casimirs(3)
    casimirs = (/ 0.5D0*DOT_PRODUCT(y(4:6), y(4:6)) + DOT_PRODUCT(y(1:3), y(7:9)), &
                  DOT_PRODUCT(y(7:9), y(4:6)), DOT_PRODUCT(y(7:9), y(7:9)) /)
  END FUNCTION casimirs

  SUBROUTINE small_helix(m3, n3, B3, w1, y)    ! reversible_shooting.small_helix / helix_state
    DOUBLE PRECISION, INTENT(IN) :: m3, n3, B3, w1
    DOUBLE PRECISION, INTENT(OUT) :: y(9)
    DOUBLE PRECISION :: C(3,3), wr(3), wi(3), work(12), dum(1,1), nu0, p, r, w(3), e3(3)
    INTEGER :: info, i, ir, iz
    C = 0; C(1,:) = (/ -m3/K, -n3/K, -B3/K /); C(2,1) = 1; C(3,2) = 1
    CALL DGEEV('N', 'N', 3, C, 3, wr, wi, dum, 1, dum, 1, work, 12, info)
    ir = 1; iz = 1
    DO i = 2, 3
      IF (ABS(wi(i)) < ABS(wi(ir))) ir = i
      IF (wi(i) > wi(iz)) iz = i
    END DO
    nu0 = wr(ir); p = wr(iz); r = wr(iz)**2 + wi(iz)**2
    w = (/ w1, 0D0, -K*nu0 /); e3 = (/ 0D0, 0D0, 1D0 /)
    y(1:3) = w - 2*K*p*e3
    y(4:6) = K*r*e3 - 2*p*w
    y(7:9) = r*w
  END SUBROUTINE small_helix

  SUBROUTINE releq_res(z, y0c, m30, iJ, iKa, r)   ! residual of the relative equilibrium (14 equations)
    DOUBLE PRECISION, INTENT(IN) :: z(10), y0c(3), m30, iJ, iKa
    DOUBLE PRECISION, INTENT(OUT) :: r(14)
    r(1:9) = rhs(z(1:9), iJ, iKa) - z(10)*xm3(z(1:9))
    r(10:12) = casimirs(z(1:9)) - y0c
    r(13) = z(3) - m30
    r(14) = z(2)
  END SUBROUTINE releq_res

  SUBROUTINE relative_equilibrium(y0, iJ, iKa, yh, c)  ! Gauss-Newton, as reversible_shooting.relative_equilibrium
    DOUBLE PRECISION, INTENT(IN) :: y0(9), iJ, iKa
    DOUBLE PRECISION, INTENT(OUT) :: yh(9), c
    DOUBLE PRECISION :: z(10), r(14), rp(14), rm(14), J(14,10), b(14), work(200), X(9), C0(3), h, zp(10)
    INTEGER :: it, i, info
    X = xm3(y0)
    C0 = casimirs(y0)
    z(1:9) = y0
    z(10) = DOT_PRODUCT(rhs(y0, iJ, iKa), X)/DOT_PRODUCT(X, X)
    h = 1D-5                    ! central differences are exact for this quadratic residual up to rounding
    DO it = 1, 40
      CALL releq_res(z, C0, y0(3), iJ, iKa, r)
      DO i = 1, 10
        zp = z; zp(i) = zp(i) + h; CALL releq_res(zp, C0, y0(3), iJ, iKa, rp)
        zp = z; zp(i) = zp(i) - h; CALL releq_res(zp, C0, y0(3), iJ, iKa, rm)
        J(:,i) = (rp - rm)/(2*h)
      END DO
      b = -r
      CALL DGELS('N', 14, 10, 1, J, 14, b, 14, work, 200, info)
      z = z + b(1:10)
      IF (MAXVAL(ABS(b(1:10))) < 1D-15) EXIT
    END DO
    yh = z(1:9); c = z(10)
  END SUBROUTINE relative_equilibrium

  SUBROUTINE unstable_direction(yh, c, iJ, iKa, vr, vi, lre)
    DOUBLE PRECISION, INTENT(IN) :: yh(9), c, iJ, iKa
    DOUBLE PRECISION, INTENT(OUT) :: vr(9), vi(9), lre
    DOUBLE PRECISION :: A(9,9), wr(9), wi(9), VL(1,1), VRm(9,9), work(100), e(9), h, nrm, pr, pi, t
    INTEGER :: i, k, info
    h = 1D-5
    DO i = 1, 9
      e = 0; e(i) = h
      A(:,i) = (rhs(yh+e, iJ, iKa) - c*xm3(yh+e) - rhs(yh-e, iJ, iKa) + c*xm3(yh-e))/(2*h)
    END DO
    CALL DGEEV('N', 'V', 9, A, 9, wr, wi, VL, 1, VRm, 9, work, 100, info)
    k = 1                      ! largest (real part, then imaginary part), as the Python max(key=(re, im))
    DO i = 2, 9
      IF (wr(i) > wr(k) + 1D-12 .OR. (ABS(wr(i) - wr(k)) <= 1D-12 .AND. wi(i) > wi(k))) k = i
    END DO
    lre = wr(k)
    IF (wi(k) > 0) THEN
      vr = VRm(:,k); vi = VRm(:,k+1)
    ELSE IF (wi(k) < 0) THEN
      vr = VRm(:,k-1); vi = -VRm(:,k)
    ELSE
      vr = VRm(:,k); vi = 0
    END IF
    nrm = SQRT(SUM(vr**2) + SUM(vi**2))
    vr = vr/nrm; vi = vi/nrm
    nrm = SQRT(vr(4)**2 + vi(4)**2)          ! multiply by conj(v4)/|v4|: component 4 real positive
    pr = vr(4)/nrm; pi = -vi(4)/nrm
    DO i = 1, 9
      t = vr(i)*pr - vi(i)*pi
      vi(i) = vr(i)*pi + vi(i)*pr
      vr(i) = t
    END DO
  END SUBROUTINE unstable_direction

  SUBROUTINE helix(PAR, yh, c, vr, vi, lre)
    DOUBLE PRECISION, INTENT(IN) :: PAR(*)
    DOUBLE PRECISION, INTENT(OUT) :: yh(9), c, vr(9), vi(9), lre
    DOUBLE PRECISION :: y0(9)
    CALL small_helix(PAR(7), PAR(8), PAR(9), PAR(2), y0)
    CALL relative_equilibrium(y0, PAR(10)*PAR(1), PAR(1), yh, c)
    CALL unstable_direction(yh, c, PAR(10)*PAR(1), PAR(1), vr, vi, lre)
  END SUBROUTINE helix
END MODULE helix_mod

SUBROUTINE FUNC(NDIM, U, ICP, PAR, IJAC, F, DFDU, DFDP)
  USE helix_mod
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,*), DFDP(NDIM,*)
  F = PAR(4)*rhs(U, PAR(10)*PAR(1), PAR(1))
END SUBROUTINE FUNC

SUBROUTINE BCND(NDIM, PAR, ICP, NBC, U0, U1, FB, IJAC, DBC)
  USE helix_mod
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM, ICP(*), NBC, IJAC
  DOUBLE PRECISION, INTENT(IN) :: PAR(*), U0(NDIM), U1(NDIM)
  DOUBLE PRECISION, INTENT(OUT) :: FB(NBC)
  DOUBLE PRECISION, INTENT(INOUT) :: DBC(NBC,*)
  DOUBLE PRECISION :: yh(9), c, vr(9), vi(9), lre, ca, sa
  CALL helix(PAR, yh, c, vr, vi, lre)
  FB(1:9) = U0 - yh - PAR(6)*(COS(PAR(3))*vr - SIN(PAR(3))*vi)
  ca = COS(PAR(5)); sa = SIN(PAR(5))
  FB(10) = U1(1)*ca + U1(2)*sa
  FB(11) = U1(4)*ca + U1(5)*sa
  FB(12) = U1(7)*ca + U1(8)*sa
END SUBROUTINE BCND

SUBROUTINE STPNT(NDIM, U, PAR, T)
  ! parameters of the seed orbit, written by helix_check.py (the orbit itself is read from seed.dat)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)
  DOUBLE PRECISION, INTENT(IN) :: T
  OPEN(21, FILE='seed.par', STATUS='OLD'); READ(21,*) PAR(1:10); CLOSE(21)
END SUBROUTINE STPNT

SUBROUTINE PVLS(NDIM, U, PAR)
  USE helix_mod
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: NDIM
  DOUBLE PRECISION, INTENT(IN) :: U(NDIM)
  DOUBLE PRECISION, INTENT(INOUT) :: PAR(*)
  DOUBLE PRECISION :: yh(9), c, vr(9), vi(9), lre, y0(9)
  CALL helix(PAR, yh, c, vr, vi, lre)
  y0 = 0; y0(3) = PAR(7); y0(6) = PAR(8); y0(9) = PAR(9)
  ! distance from yh to the twist orbit of the rod (reversible_shooting.orbit_distance); the rod is fixed by
  ! the twist, so it is |yh - y0|
  PAR(11) = SQRT(SUM((yh - y0)**2))
  PAR(12) = c
  PAR(13) = lre
END SUBROUTINE PVLS

SUBROUTINE ICND
END SUBROUTINE ICND
SUBROUTINE FOPT
END SUBROUTINE FOPT
