!> BLAS routines for the C sources of UMFPACK.
!>
!> C code can not know the symbol names that a Fortran compiler gives to the
!> BLAS (dgemm, dgemm_ or DGEMM), nor the size of its default integer. These
!> routines have fixed C names and let the Fortran compiler make the call, as
!> elsewhere in Elmer. The prototypes are in include/umf_blas.h.
!------------------------------------------------------------------------------
SUBROUTINE umf_dgemm( transa, transb, m, n, k, alpha, a, lda, b, ldb, &
    beta, c, ldc ) BIND(C, name='umf_dgemm')
  USE, INTRINSIC :: ISO_C_BINDING
  IMPLICIT NONE
  CHARACTER(KIND=C_CHAR), INTENT(IN) :: transa, transb
  INTEGER(C_INT), INTENT(IN) :: m, n, k, lda, ldb, ldc
  REAL(C_DOUBLE), INTENT(IN) :: alpha, beta, a(*), b(*)
  REAL(C_DOUBLE), INTENT(INOUT) :: c(*)
  EXTERNAL :: DGEMM

  CALL DGEMM( transa, transb, INT(m), INT(n), INT(k), alpha, a, INT(lda), &
      b, INT(ldb), beta, c, INT(ldc) )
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
