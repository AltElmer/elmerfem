!------------------------------------------------------------------------------
!> Solve a system with a known solution with both versions of UMFPACK: with a new
!> factorization, with the stored one, and once more after the factors were freed.
!> The first factorization uses one OpenMP thread and the last one three.
!------------------------------------------------------------------------------
SUBROUTINE UmfpackVariants( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  USE DirectSolve
!$ USE omp_lib, ONLY: omp_get_max_threads, omp_set_num_threads

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  ! A cube of this many nodes per side has frontal matrices of a few hundred rows,
  ! more than the block size of UMFPACK (32), so all of its BLAS calls are used.
  INTEGER, PARAMETER :: m = 14
  ! The matrix is diagonally dominant: errors are near 1e-15 and larger ones are bugs.
  REAL(KIND=dp), PARAMETER :: Tol = 1.0e-12_dp
  TYPE(Matrix_t), POINTER :: A
  REAL(KIND=dp), ALLOCATABLE :: x(:), b(:), xref(:)
  INTEGER :: i, method, step, oldthr
  REAL(KIND=dp) :: err
  CHARACTER(LEN=11), PARAMETER :: Methods(2) = [ 'umfpack    ', 'big umfpack' ]
!------------------------------------------------------------------------------
  A => MakeMatrix()
  ALLOCATE( x(m**3), b(m**3), xref(m**3) )
  xref = [ (1.0_dp + SIN(1.0_dp*i), i=1,m**3) ]
  CALL CRS_MatrixVectorMultiply( A, xref, b )

  CALL ListAddLogical( Solver % Values, 'Linear System Free Factorization', .FALSE. )
  !$ oldthr = omp_get_max_threads()
  DO method=1,2
    CALL ListAddString( Solver % Values, 'Linear System Direct Method', &
        TRIM(Methods(method)) )
    ! 1: factorize, 2: use the stored factors, 3: factorize after they were freed
    DO step=1,3
      CALL ListAddLogical( Solver % Values, 'Linear System Refactorize', step /= 2 )
      IF( step == 3 ) CALL DirectSolver( A, x, b, Solver, Free_Fact = .TRUE. )
      !$ CALL omp_set_num_threads( MERGE(3,1,step==3) )
      x = 0.0_dp
      CALL DirectSolver( A, x, b, Solver )
      err = MAXVAL( ABS( x - xref ) )
      WRITE( Message,'(A,I0,A,ES10.2)' ) TRIM(Methods(method))//', step ',step,', error:',err
      CALL Info( 'UmfpackVariants', Message, Level=4 )
      IF( .NOT. err < Tol ) CALL Fatal( 'UmfpackVariants', 'The solution is wrong!' )
    END DO
    CALL DirectSolver( A, x, b, Solver, Free_Fact = .TRUE. )
  END DO
  !$ CALL omp_set_num_threads( oldthr )

  Solver % Variable % Norm = 1.0_dp
  Solver % Variable % Values = 1.0_dp

CONTAINS

!> Unsymmetric matrix with the pattern of the 7-point stencil in a cube.
  FUNCTION MakeMatrix() RESULT(A)
    TYPE(Matrix_t), POINTER :: A
    INTEGER, PARAMETER :: step(7) = [ -m*m, -m, -1, 0, 1, m, m*m ]
    INTEGER :: i, j, k, row, l, n
    LOGICAL :: exists(7)

    A => AllocateMatrix()
    A % NumberOfRows = m**3
    ALLOCATE( A % Rows(m**3+1), A % Cols(7*m**3), A % Diag(m**3), A % Values(7*m**3) )
    n = 0
    row = 0
    A % Rows(1) = 1
    DO k=1,m
      DO j=1,m
        DO i=1,m
          row = row + 1
          exists = [ k>1, j>1, i>1, .TRUE., i<m, j<m, k<m ]
          DO l=1,7
            IF( .NOT. exists(l) ) CYCLE
            n = n + 1
            A % Cols(n) = row + step(l)
            A % Values(n) = -1.0_dp - 0.5_dp * SIN(1.0_dp*n)
            IF( l == 4 ) THEN
              A % Diag(row) = n
              A % Values(n) = 10.0_dp   ! more than the sum of the others, 6*1.5
            END IF
          END DO
          A % Rows(row+1) = n + 1
        END DO
      END DO
    END DO
  END FUNCTION MakeMatrix

END SUBROUTINE UmfpackVariants
