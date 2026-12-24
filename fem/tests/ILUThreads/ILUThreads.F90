!------------------------------------------------------------------------------
!> Compare the incomplete LU preconditioner in its different storage formats, and with
!> different numbers of threads, against the serial factorization in combined storage
!> ("Linear System ILU Split Factors = False"). The results must be identical.
!------------------------------------------------------------------------------
SUBROUTINE ILUThreads( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
!$ USE omp_lib, ONLY: omp_get_max_threads, omp_set_num_threads

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  INTEGER :: nd, order, thr, oldthr, nfail, ncase, nlevel
  INTEGER(KIND=8) :: seed
!------------------------------------------------------------------------------
  oldthr = 1
  !$ oldthr = omp_get_max_threads()
  nfail = 0
  ncase = 0
  nlevel = 0
  seed = 1

  ! Dofs per node: 2, 3 and 4 have their own dense kernels, 6 uses that of 3, 1 and 5 have none.
  DO nd=1,6
    ! order=1: natural numbering with many small levels, 2: random with few large ones
    DO order=1,2
      CALL TestReal( nd, order, 0, 1, .FALSE. )
      CALL TestReal( nd, order, 0, 1, .TRUE. )
      CALL TestReal( nd, order, 0, 3, .FALSE. )
      IF( nd <= 4 ) CALL TestReal( nd, order, 1, 1, .FALSE. )
      IF( nd <= 2 ) THEN
        CALL TestReal( nd, order, 2, 2, .FALSE. )
        CALL TestComplex( nd, order, 0, .FALSE. )
        CALL TestComplex( nd, order, 0, .TRUE. )
        CALL TestComplex( nd, order, 1, .FALSE. )
      END IF
    END DO
  END DO
  !$ CALL omp_set_num_threads(oldthr)

  CALL Info('ILUThreads','Comparisons: '//I2S(ncase)//', different: '//I2S(nfail)// &
      ', with level scheduled solves: '//I2S(nlevel),Level=4)
  IF( nfail > 0 ) CALL Fatal('ILUThreads','The preconditioner depends on storage or threads!')

#ifdef _OPENMP
  IF( nlevel == 0 ) CALL Fatal('ILUThreads','No case used level scheduled solves!')
#endif
  Solver % Variable % Norm = 1.0_dp
  Solver % Variable % Values = 1.0_dp

CONTAINS

!> Pseudo random number in [0,1), the same on every platform
  FUNCTION Rand() RESULT(r)
    REAL(KIND=dp) :: r
    seed = MODULO( 16807_8*seed, 2147483647_8 )
    r = REAL(seed,dp) / 2147483647.0_dp
  END FUNCTION Rand

!> Matrix with dense nd x nd blocks on a grid with 27 couplings, part of them dropped.
!> With cmplx each entry is a 2 x 2 block [re -im; im re].
  FUNCTION MakeMatrix( nd, order, m, IsComplex ) RESULT(A)
    INTEGER :: nd, order, m
    LOGICAL :: IsComplex
    TYPE(Matrix_t), POINTER :: A
    INTEGER :: i,j,k,l,p,q,r,di,dj,dk,node,nn,nc,ns,n,ng(27)
    INTEGER, ALLOCATABLE :: perm(:), iperm(:)
    LOGICAL, ALLOCATABLE :: drop(:,:)
    REAL(KIND=dp) :: re, im

    nn = m**3
    nc = 1
    IF( IsComplex ) nc = 2
    n = nn*nd*nc
    ALLOCATE( perm(nn), iperm(nn), drop(27,nn) )
    perm = [ (i, i=1,nn) ]
    IF( order == 2 ) THEN
      DO i=nn,2,-1
        j = 1 + INT(Rand()*i)
        k = perm(i); perm(i) = perm(j); perm(j) = k
      END DO
    END IF
    DO i=1,nn
      iperm(perm(i)) = i
    END DO
    DO i=1,nn
      DO j=1,27
        drop(j,i) = j /= 14 .AND. Rand() < 0.15_dp
      END DO
    END DO

    A => AllocateMatrix()
    A % FORMAT = MATRIX_CRS
    A % NumberOfRows = n
    A % ndeg = nd*nc
    A % COMPLEX = IsComplex
    A % Cholesky = .FALSE.
    ALLOCATE( A % Rows(n+1), A % Diag(n), A % Cols(27*nd*nc*n), A % Values(27*nd*nc*n) )
    A % Rows(1) = 1
    l = 0
    DO p=1,nn
      node = iperm(p) - 1
      ns = 0
      DO dk=-1,1
        DO dj=-1,1
          DO di=-1,1
            i = MODULO(node,m)+di; j = MODULO(node/m,m)+dj; k = node/m**2+dk
            IF( MIN(i,j,k) < 0 .OR. MAX(i,j,k) >= m ) CYCLE
            IF( drop(14+di+3*dj+9*dk,node+1) ) CYCLE
            ns = ns + 1
            ng(ns) = perm(1+i+m*j+m*m*k)
          END DO
        END DO
      END DO
      CALL Sort(ns,ng)
      DO q=1,nd
        i = (p-1)*nd*nc + (q-1)*nc + 1
        A % Rows(i+1) = A % Rows(i) + ns*nd*nc
        IF( IsComplex ) A % Rows(i+2) = A % Rows(i+1) + ns*nd*nc
        k = ns*nd*nc
        DO j=1,ns
          DO r=1,nd
            re = Rand() - 0.7_dp
            im = Rand() - 0.5_dp
            IF( ng(j) == p .AND. r == q ) re = 9.0_dp*nd
            l = l + 1
            A % Cols(l) = (ng(j)-1)*nd*nc + (r-1)*nc + 1
            A % Values(l) = re
            IF( ng(j) == p .AND. r == q ) A % Diag(i) = l
            IF( IsComplex ) THEN
              A % Cols(l+1) = A % Cols(l) + 1
              A % Values(l+1) = -im
              A % Cols(l+k:l+k+1) = A % Cols(l:l+1)
              A % Values(l+k) = im
              A % Values(l+k+1) = re
              IF( ng(j) == p .AND. r == q ) A % Diag(i+1) = l+k+1
              l = l + 1
            END IF
          END DO
        END DO
        IF( IsComplex ) l = l + k
      END DO
    END DO
  END FUNCTION MakeMatrix

!> Free the factors but keep the matrix
  SUBROUTINE FreeFactors( A, ilun, nb )
    TYPE(Matrix_t), POINTER :: A
    INTEGER :: ilun, nb
    IF( ilun > 0 .OR. nb > 1 .OR. A % COMPLEX ) DEALLOCATE( A % ILURows, A % ILUCols, A % ILUDiag )
    IF( ASSOCIATED(A % ILUValues) ) DEALLOCATE( A % ILUValues )
    IF( ASSOCIATED(A % ILUValues4) ) DEALLOCATE( A % ILUValues4 )
    IF( ASSOCIATED(A % CILUValues) ) DEALLOCATE( A % CILUValues )
    IF( ASSOCIATED(A % CILUValues4) ) DEALLOCATE( A % CILUValues4 )
    IF( ALLOCATED(A % ILUSplit) ) DEALLOCATE( A % ILUSplit )
    IF( ALLOCATED(A % ILUBlocks) ) DEALLOCATE( A % ILUBlocks )
    NULLIFY( A % ILURows, A % ILUCols, A % ILUDiag )
  END SUBROUTINE FreeFactors

  SUBROUTINE SetParams( Params, split, nb, single )
    TYPE(ValueList_t), POINTER :: Params
    LOGICAL :: split, single
    INTEGER :: nb
    CALL ListAddLogical( Params,'Linear System ILU Split Factors',split )
    CALL ListAddLogical( Params,'Linear System ILU Single Precision',single )
    CALL ListAddInteger( Params,'Linear System ILU Blocks',nb )
  END SUBROUTINE SetParams

  SUBROUTINE Compare( Same, What )
    LOGICAL :: Same
    CHARACTER(LEN=*) :: What
    ncase = ncase + 1
    IF( Same ) RETURN
    nfail = nfail + 1
    CALL Warn('ILUThreads','Different result: '//TRIM(What))
  END SUBROUTINE Compare

!> Case number for the messages
  FUNCTION CaseStr( nd, order, ilun, nb, single, thr ) RESULT(str)
    INTEGER :: nd, order, ilun, nb, thr
    LOGICAL :: single
    CHARACTER(LEN=128) :: str
    WRITE( str,'(5(A,I0),A,L1)' ) 'dofs ',nd,' order ',order,' ILU',ilun,' blocks ',nb, &
        ' threads ',thr,' single ',single
  END FUNCTION CaseStr

  SUBROUTINE TestReal( nd, order, ilun, nb, single )
    INTEGER :: nd, order, ilun, nb
    LOGICAL :: single
    TYPE(Matrix_t), POINTER :: A
    TYPE(ValueList_t), POINTER :: Params
    REAL(KIND=dp), ALLOCATABLE :: r(:), x0(:), x(:)
    INTEGER :: i, n, pass, rep
    LOGICAL :: stat

    ! Fill-in makes the rows long: smaller grids for it
    A => MakeMatrix( nd, order, MERGE( MERGE(16,8,nd==1), MERGE(8,5,nd==1), ilun==0 ), .FALSE. )
    n = A % NumberOfRows
    ALLOCATE( r(n), x0(n), x(n) )
    DO i=1,n
      r(i) = Rand()
    END DO
    NULLIFY( Params )
    !$ CALL omp_set_num_threads(1)
    CALL SetParams( Params, .FALSE., nb, single )
    stat = CRS_IncompleteLU( A, ilun, Params )
    x0 = r
    CALL CRS_LUSolve( n, A, x0 )
    CALL FreeFactors( A, ilun, nb )

    CALL SetParams( Params, .TRUE., nb, single )
    DO thr=1,3,2
      !$ CALL omp_set_num_threads(thr)
      ! The second pass refactorizes with the existing pattern
      DO pass=1,2
        stat = CRS_IncompleteLU( A, ilun, Params )
        ! The first solve after a factorization uses one thread, the next ones may use more
        DO rep=1,3
          x = r
          CALL CRS_LUSolve( n, A, x )
          CALL Compare( ALL( x == x0 ), CaseStr(nd,order,ilun,nb,single,thr) )
        END DO
      END DO
      IF( ALLOCATED( A % ILUSplit % LLevels ) ) nlevel = nlevel + 1
      CALL FreeFactors( A, ilun, nb )
    END DO
    CALL FreeMatrix( A )
  END SUBROUTINE TestReal

  SUBROUTINE TestComplex( nd, order, ilun, single )
    INTEGER :: nd, order, ilun
    LOGICAL :: single
    TYPE(Matrix_t), POINTER :: A
    TYPE(ValueList_t), POINTER :: Params
    COMPLEX(KIND=dp), ALLOCATABLE :: r(:), x0(:), x(:)
    INTEGER :: i, n, pass, rep
    LOGICAL :: stat

    A => MakeMatrix( nd, order, MERGE( MERGE(16,8,nd==1), MERGE(8,5,nd==1), ilun==0 ), .TRUE. )
    n = A % NumberOfRows / 2
    ALLOCATE( r(n), x0(n), x(n) )
    DO i=1,n
      r(i) = CMPLX( Rand(), Rand(), KIND=dp )
    END DO
    NULLIFY( Params )
    !$ CALL omp_set_num_threads(1)
    ! The single precision solve with combined factors orders its real operations in
    ! another way than the one with split factors, so that is no reference for it.
    CALL SetParams( Params, single, 1, single )
    stat = CRS_ComplexIncompleteLU( A, ilun, Params )
    x0 = r
    CALL CRS_ComplexLUSolve( n, A, x0 )
    CALL FreeFactors( A, ilun, 1 )

    CALL SetParams( Params, .TRUE., 1, single )
    DO thr=1,3,2
      !$ CALL omp_set_num_threads(thr)
      DO pass=1,2
        stat = CRS_ComplexIncompleteLU( A, ilun, Params )
        ! The first solve after a factorization uses one thread, the next ones may use more
        DO rep=1,3
          x = r
          CALL CRS_ComplexLUSolve( n, A, x )
          CALL Compare( ALL( x == x0 ), 'complex '//CaseStr(nd,order,ilun,1,single,thr) )
        END DO
      END DO
      IF( ALLOCATED( A % ILUSplit % LLevels ) ) nlevel = nlevel + 1
      CALL FreeFactors( A, ilun, 1 )
    END DO
    CALL FreeMatrix( A )
  END SUBROUTINE TestComplex
!------------------------------------------------------------------------------
END SUBROUTINE ILUThreads
!------------------------------------------------------------------------------
