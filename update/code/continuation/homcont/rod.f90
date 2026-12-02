!  HomCont (IPS = 9) model of the straight rod, Rod(eps): 1/J = 2 eps, 1/K_a = eps, K = 1, K3 = 3/4
!  (the model of update/code/reversible_shooting, task 2), as an independent check of the N-pulse curves.
!
!  State u = y - y0(lambda), y = (m, n, B), y0 = (0,0,1, 0,0,1, 0,0,lambda), so the rod is u = 0 for all
!  parameters (IEQUIB = 0, PAR(12:20) = 0).
!  PAR(1) = eps, PAR(2) = lambda, PAR(11) = truncation time (whole orbit, fixed).
!  PAR(3) = mu: dissipative unfolding  mu |y - y0|^2 grad H.  It keeps y0 an equilibrium and gives
!     dH/ds = mu |y - y0|^2 |grad H|^2, so mu = 0 on every orbit homoclinic to the rod.  It supplies the
!     parameter that the conservative structure makes redundant; the solver must return mu ~ 0.
!  User integral: rotation phase  int (u - uold).X_m3(uold) ds = 0  (rotation about e3 is a symmetry).
!  Projection BCs: NUNSTAB = 2, NSTAB = 7 (the 2 stable + 5 centre eigenvalues: 3 zeros, +-0.92i).
      SUBROUTINE FUNC(NDIM,U,ICP,PAR,IJAC,F,DFDU,DFDP)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
      DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
      DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,*), DFDP(NDIM,*)
      DOUBLE PRECISION, PARAMETER :: K = 1d0, K3 = 0.75d0
      DOUBLE PRECISION Y(9), M(3), N(3), B(3), UU(3), G(3), EPS
      EPS = PAR(1)
      Y = U(1:9)
      Y(3) = Y(3) + 1d0; Y(6) = Y(6) + 1d0; Y(9) = Y(9) + PAR(2)
      M = Y(1:3); N = Y(4:6); B = Y(7:9)
      UU = (/ M(1)/K, M(2)/K, M(3)/K3 /)                       ! grad_m H
      G = (/ 2*EPS*N(1), 2*EPS*N(2), 1d0 + EPS*N(3) /)          ! grad_n H
      F(1:3) = CR(M, UU) + CR(N, G)
      F(4:6) = CR(N, UU) + CR(B, G)
      F(7:9) = CR(B, UU)
      F(1:3) = F(1:3) + PAR(3)*SUM(U(1:9)**2)*UU
      F(4:6) = F(4:6) + PAR(3)*SUM(U(1:9)**2)*G
      CONTAINS
        FUNCTION CR(A, C)
        DOUBLE PRECISION A(3), C(3), CR(3)
        CR = (/ A(2)*C(3)-A(3)*C(2), A(3)*C(1)-A(1)*C(3), A(1)*C(2)-A(2)*C(1) /)
        END FUNCTION CR
      END SUBROUTINE FUNC

      SUBROUTINE STPNT(NDIM,U,PAR,T)
!     parameters of the seed orbit (written by homcont_check.py)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM
      DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM),PAR(*)
      DOUBLE PRECISION, INTENT(IN) :: T
      DOUBLE PRECISION E, L, TT
      OPEN(21, FILE='seed.par', STATUS='OLD'); READ(21,*) E, L, TT; CLOSE(21)
      PAR(1) = E; PAR(2) = L; PAR(3) = 0d0
      PAR(11) = TT
      PAR(12:20) = 0d0
      END SUBROUTINE STPNT

      SUBROUTINE ICND(NDIM,PAR,ICP,NINT,U,UOLD,UDOT,UPOLD,FI,IJAC,DINT)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), NINT, IJAC
      DOUBLE PRECISION, INTENT(IN) :: PAR(*), U(NDIM), UOLD(NDIM), UDOT(NDIM), UPOLD(NDIM)
      DOUBLE PRECISION, INTENT(OUT) :: FI(NINT)
      DOUBLE PRECISION, INTENT(INOUT) :: DINT(NINT,*)
      DOUBLE PRECISION Y(9), X(9)
      Y = UOLD(1:9)
      Y(3) = Y(3) + 1d0; Y(6) = Y(6) + 1d0; Y(9) = Y(9) + PAR(2)
      X = (/ Y(2), -Y(1), 0d0, Y(5), -Y(4), 0d0, Y(8), -Y(7), 0d0 /)      ! X_m3(y)
      FI(1) = DOT_PRODUCT(U(1:9) - UOLD(1:9), X)
      END SUBROUTINE ICND

      SUBROUTINE BCND
      END SUBROUTINE BCND
      SUBROUTINE FOPT
      END SUBROUTINE FOPT
      SUBROUTINE PVLS(NDIM,U,PAR)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM)
      DOUBLE PRECISION, INTENT(INOUT) :: PAR(*)
      END SUBROUTINE PVLS
