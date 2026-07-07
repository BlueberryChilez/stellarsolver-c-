#include <assert.h>
#include <stdarg.h>
#include <stdlib.h>

#include "os-features.h"
#include "gslutils.h"
#include "errors.h"

static void errhandler(const char * reason,
                       const char * file,
                       int line,
                       int gsl_errno) {
    (void)gsl_errno;
    ERROR("math_cacl error: \"%s\" in %s:%i", reason, file, line);
}

void gslutils_use_error_system() {
}

int gslutils_invert_3x3(const double* A, double* B) {
    double a11 = A[0], a12 = A[1], a13 = A[2];
    double a21 = A[3], a22 = A[4], a23 = A[5];
    double a31 = A[6], a32 = A[7], a33 = A[8];

    double det = a11 * (a22 * a33 - a23 * a32)
               - a12 * (a21 * a33 - a23 * a31)
               + a13 * (a21 * a32 - a22 * a31);

    if (fabs(det) < 1e-30) {
        ERROR("gslutils_invert_3x3: singular matrix");
        return -1;
    }

    double inv_det = 1.0 / det;

    B[0] =  (a22 * a33 - a23 * a32) * inv_det;
    B[1] = -(a12 * a33 - a13 * a32) * inv_det;
    B[2] =  (a12 * a23 - a13 * a22) * inv_det;
    B[3] = -(a21 * a33 - a23 * a31) * inv_det;
    B[4] =  (a11 * a33 - a13 * a31) * inv_det;
    B[5] = -(a11 * a23 - a13 * a21) * inv_det;
    B[6] =  (a21 * a32 - a22 * a31) * inv_det;
    B[7] = -(a11 * a32 - a12 * a31) * inv_det;
    B[8] =  (a11 * a22 - a12 * a21) * inv_det;

    return 0;
}

void gslutils_matrix_multiply(gsl_matrix* C,
                              const gsl_matrix* A, const gsl_matrix* B) {
    blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, A, B, 0.0, C);
}

int gslutils_solve_leastsquares_v(gsl_matrix* A, int NB, ...) {
    int i, res;
    gsl_vector**  B = (gsl_vector**)malloc((size_t)NB * sizeof(gsl_vector*));
    gsl_vector*** X = (gsl_vector***)malloc((size_t)NB * sizeof(gsl_vector**));
    gsl_vector*** R = (gsl_vector***)malloc((size_t)NB * sizeof(gsl_vector**));

    gsl_vector** Xtmp = (gsl_vector**)malloc((size_t)NB * sizeof(gsl_vector*));
    gsl_vector** Rtmp = (gsl_vector**)malloc((size_t)NB * sizeof(gsl_vector*));

    va_list va;
    va_start(va, NB);
    for (i=0; i<NB; i++) {
        B[i] = va_arg(va, gsl_vector*);
        X[i] = va_arg(va, gsl_vector**);
        R[i] = va_arg(va, gsl_vector**);
    }
    va_end(va);

    res = gslutils_solve_leastsquares(A, B, Xtmp, Rtmp, NB);
    for (i=0; i<NB; i++) {
        if (X[i])
            *(X[i]) = Xtmp[i];
        else
            gsl_vector_free(Xtmp[i]);
        if (R[i])
            *(R[i]) = Rtmp[i];
        else
            gsl_vector_free(Rtmp[i]);
    }
    free(Xtmp);
    free(Rtmp);
    free(X);
    free(R);
    free(B);
    return res;
}

int gslutils_solve_leastsquares(gsl_matrix* A, gsl_vector** B,
                                gsl_vector** X, gsl_vector** resids,
                                int NB) {
    int i;
    gsl_vector *tau, *resid = NULL;
    int M, N;

    M = A->size1;
    N = A->size2;

    for (i=0; i<NB; i++) {
        assert(B[i]);
        assert(B[i]->size == M);
    }

    tau = gsl_vector_alloc(MIN(M, N));
    assert(tau);

    if (linalg_QR_decomp(A, tau)) {
        ERROR("linalg_QR_decomp() failed");
        gsl_vector_free(tau);
        return -1;
    }

    for (i=0; i<NB; i++) {
        if (!resid) {
            resid = gsl_vector_alloc(M);
            assert(resid);
        }
        X[i] = gsl_vector_alloc(N);
        assert(X[i]);
        if (linalg_QR_lssolve(A, tau, B[i], X[i], resid)) {
            ERROR("linalg_QR_lssolve() failed");
            gsl_vector_free(tau);
            return -1;
        }
        if (resids) {
            resids[i] = resid;
            resid = NULL;
        }
    }

    gsl_vector_free(tau);
    if (resid)
        gsl_vector_free(resid);

    return 0;
}
