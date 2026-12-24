!> BLAS routines for the C sources of UMFPACK.
!>
!> C code can not know the symbol names that a Fortran compiler gives to the
!> BLAS (dgemm, dgemm_ or DGEMM), nor the size of its default integer. These
!> routines have fixed C names and let the Fortran compiler make the call, as
!> elsewhere in Elmer. The prototypes are in include/umf_blas.h.
!------------------------------------------------------------------------------
!> C = beta*C + alpha*op(A)*op(B). UMFPACK spends most of its time here, with few
!> columns in A (32) and many in C. The BLAS libraries gain little or nothing from
!> threads for such shapes, so the columns of C are divided here.
!------------------------------------------------------------------------------
SUBROUTINE umf_dgemm( transa, transb, m, n, k, alpha, a, lda, b, ldb, &
    beta, c, ldc ) BIND(C, name='umf_dgemm')
  USE, INTRINSIC :: ISO_C_BINDING
!$ USE omp_lib, ONLY: omp_get_max_threads, omp_in_parallel
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: transa, transb
  INTEGER(C_INT), INTENT(IN) :: m, n, k, lda, ldb, ldc
  REAL(C_DOUBLE), INTENT(IN) :: alpha, beta, a(*), b(*)
  REAL(C_DOUBLE), INTENT(INOUT) :: c(*)
  EXTERNAL :: DGEMM

  ! Multiplications that are worth one more thread: they take about 50 us, and
  ! starting the threads a few.
  REAL(C_DOUBLE), PARAMETER :: MinWork = 4.0e5_C_DOUBLE
  ! The kernels of the BLAS take up to 12 columns at once
  INTEGER, PARAMETER :: Chunk = 12
  INTEGER :: nthr, t, j0, j1
  INTEGER(C_INT64_T) :: ib, ic, nchunk

  nthr = 1
  !$ IF ( .NOT. omp_in_parallel() ) nthr = INT( MIN( &
  !$   REAL(omp_get_max_threads(),C_DOUBLE), REAL(m,C_DOUBLE)*n*k / MinWork ) )

  IF ( nthr < 2 .OR. transb /= 'T' ) THEN
    CALL DGEMM( transa, transb, INT(m), INT(n), INT(k), alpha, a, INT(lda), &
        b, INT(ldb), beta, c, INT(ldc) )
    RETURN
  END IF

  nchunk = (n + Chunk - 1) / Chunk
  !$OMP PARALLEL DO NUM_THREADS(nthr) SCHEDULE(STATIC,1) PRIVATE(j0,j1,ib,ic)
  DO t = 0, nthr-1
    j0 = INT( nchunk*t/nthr ) * Chunk
    j1 = MIN( INT( nchunk*(t+1)/nthr ) * Chunk, INT(n) )
    IF ( j1 <= j0 ) CYCLE
    ib = 1 + j0
    ic = 1 + INT(j0,C_INT64_T)*ldc
    CALL DGEMM( transa, transb, INT(m), j1-j0, INT(k), alpha, a, INT(lda), &
        b(ib), INT(ldb), beta, c(ic), INT(ldc) )
  END DO
  !$OMP END PARALLEL DO
END SUBROUTINE umf_dgemm

SUBROUTINE umf_dtrsm( side, uplo, trans, diag, m, n, alpha, a, lda, b, ldb ) &
    BIND(C, name='umf_dtrsm')
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: side, uplo, trans, diag
  INTEGER(C_INT), INTENT(IN) :: m, n, lda, ldb
  REAL(C_DOUBLE), INTENT(IN) :: alpha, a(*)
  REAL(C_DOUBLE), INTENT(INOUT) :: b(*)
  EXTERNAL :: DTRSM

  CALL DTRSM( side, uplo, trans, diag, INT(m), INT(n), alpha, a, INT(lda), &
      b, INT(ldb) )
END SUBROUTINE umf_dtrsm

SUBROUTINE umf_dtrsv( uplo, trans, diag, n, a, lda, x, incx ) &
    BIND(C, name='umf_dtrsv')
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: uplo, trans, diag
  INTEGER(C_INT), INTENT(IN) :: n, lda, incx
  REAL(C_DOUBLE), INTENT(IN) :: a(*)
  REAL(C_DOUBLE), INTENT(INOUT) :: x(*)
  EXTERNAL :: DTRSV

  CALL DTRSV( uplo, trans, diag, INT(n), a, INT(lda), x, INT(incx) )
END SUBROUTINE umf_dtrsv

SUBROUTINE umf_dgemv( trans, m, n, alpha, a, lda, x, incx, beta, y, incy ) &
    BIND(C, name='umf_dgemv')
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: trans
  INTEGER(C_INT), INTENT(IN) :: m, n, lda, incx, incy
  REAL(C_DOUBLE), INTENT(IN) :: alpha, beta, a(*), x(*)
  REAL(C_DOUBLE), INTENT(INOUT) :: y(*)
  EXTERNAL :: DGEMV

  CALL DGEMV( trans, INT(m), INT(n), alpha, a, INT(lda), x, INT(incx), &
      beta, y, INT(incy) )
END SUBROUTINE umf_dgemv

SUBROUTINE umf_dger( m, n, alpha, x, incx, y, incy, a, lda ) &
    BIND(C, name='umf_dger')
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  INTEGER(C_INT), INTENT(IN) :: m, n, incx, incy, lda
  REAL(C_DOUBLE), INTENT(IN) :: alpha, x(*), y(*)
  REAL(C_DOUBLE), INTENT(INOUT) :: a(*)
  EXTERNAL :: DGER

  CALL DGER( INT(m), INT(n), alpha, x, INT(incx), y, INT(incy), a, INT(lda) )
END SUBROUTINE umf_dger

SUBROUTINE umf_dscal( n, alpha, x, incx ) BIND(C, name='umf_dscal')
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  INTEGER(C_INT), INTENT(IN) :: n, incx
  REAL(C_DOUBLE), INTENT(IN) :: alpha
  REAL(C_DOUBLE), INTENT(INOUT) :: x(*)
  EXTERNAL :: DSCAL

  CALL DSCAL( INT(n), alpha, x, INT(incx) )
END SUBROUTINE umf_dscal
