/* Prototypes of the BLAS routines in umf_blas.F90, which call the BLAS by the
 * names that the Fortran compiler uses. All sizes are int, also in the long
 * integer version of UMFPACK: they are sizes of one frontal matrix, which can
 * not exceed the number of rows, and Elmer numbers the rows with an int. */

#ifndef UMF_BLAS_H
#define UMF_BLAS_H

void umf_dgemm (const char *transa, const char *transb, const int *m,
    const int *n, const int *k, const double *alpha, const double *a,
    const int *lda, const double *b, const int *ldb, const double *beta,
    double *c, const int *ldc) ;

void umf_dtrsm (const char *side, const char *uplo, const char *trans,
    const char *diag, const int *m, const int *n, const double *alpha,
    const double *a, const int *lda, double *b, const int *ldb) ;

void umf_dtrsv (const char *uplo, const char *trans, const char *diag,
    const int *n, const double *a, const int *lda, double *x,
    const int *incx) ;

void umf_dgemv (const char *trans, const int *m, const int *n,
    const double *alpha, const double *a, const int *lda, const double *x,
    const int *incx, const double *beta, double *y, const int *incy) ;

void umf_dger (const int *m, const int *n, const double *alpha,
    const double *x, const int *incx, const double *y, const int *incy,
    double *a, const int *lda) ;

void umf_dscal (const int *n, const double *alpha, double *x,
    const int *incx) ;

#endif
