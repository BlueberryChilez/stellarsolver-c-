#include "math_cacl.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <stdio.h>

#ifndef MIN
#define MIN(a,b) ((a) < (b) ? (a) : (b))
#endif

#ifndef MAX
#define MAX(a,b) ((a) > (b) ? (a) : (b))
#endif

static void die_if_null(const void *ptr, const char *msg)
{
    if (!ptr) {
        fprintf(stderr, "math_cacl: %s\n", msg);
        abort();
    }
}

matrix_t *matrix_alloc(int size1, int size2)
{
    matrix_t *m = (matrix_t *)calloc(1, sizeof(matrix_t));
    die_if_null(m, "matrix_alloc: out of memory");
    m->size1 = size1;
    m->size2 = size2;
    m->tda = size2;
    m->owns_data = 1;
    m->data = (double *)calloc((size_t)size1 * size2, sizeof(double));
    die_if_null(m->data, "matrix_alloc: out of memory for data");
    return m;
}

void matrix_free(matrix_t *m)
{
    if (!m) return;
    if (m->owns_data && m->data) {
        free(m->data);
        m->data = NULL;
    }
    free(m);
}

vector_t *vector_alloc(int size)
{
    vector_t *v = (vector_t *)calloc(1, sizeof(vector_t));
    die_if_null(v, "vector_alloc: out of memory");
    v->size = size;
    v->stride = 1;
    v->owns_data = 1;
    v->data = (double *)calloc((size_t)size, sizeof(double));
    die_if_null(v->data, "vector_alloc: out of memory for data");
    return v;
}

void vector_free(vector_t *v)
{
    if (!v) return;
    if (v->owns_data && v->data) {
        free(v->data);
        v->data = NULL;
    }
    free(v);
}

permutation_t *permutation_alloc(int size)
{
    permutation_t *p = (permutation_t *)calloc(1, sizeof(permutation_t));
    die_if_null(p, "permutation_alloc: out of memory");
    p->size = size;
    p->owns_data = 1;
    p->data = (int *)calloc((size_t)size, sizeof(int));
    die_if_null(p->data, "permutation_alloc: out of memory for data");
    return p;
}

void permutation_free(permutation_t *p)
{
    if (!p) return;
    if (p->owns_data && p->data) {
        free(p->data);
        p->data = NULL;
    }
    free(p);
}

void matrix_set(matrix_t *m, int i, int j, double x)
{
    m->data[i * m->tda + j] = x;
}

double matrix_get(const matrix_t *m, int i, int j)
{
    return m->data[i * m->tda + j];
}

void vector_set(vector_t *v, int i, double x)
{
    v->data[i * v->stride] = x;
}

double vector_get(const vector_t *v, int i)
{
    return v->data[i * v->stride];
}

void matrix_memcpy(matrix_t *dest, const matrix_t *src)
{
    int i;
    assert(dest->size1 == src->size1);
    assert(dest->size2 == src->size2);
    for (i = 0; i < src->size1; i++) {
        memcpy(dest->data + i * dest->tda,
               src->data + i * src->tda,
               (size_t)src->size2 * sizeof(double));
    }
}

static void init_view_matrix(matrix_t *m, double *data, int size1, int size2, int owns)
{
    memset(m, 0, sizeof(matrix_t));
    m->data = data;
    m->size1 = size1;
    m->size2 = size2;
    m->tda = size2;
    m->owns_data = owns;
}

matrix_view_t matrix_view_array(double *base, int size1, int size2)
{
    matrix_view_t view;
    init_view_matrix(&view.matrix, base, size1, size2, 0);
    return view;
}

matrix_const_view_t matrix_const_view_array(const double *base, int size1, int size2)
{
    matrix_const_view_t view;
    init_view_matrix(&view.matrix, (double *)base, size1, size2, 0);
    return view;
}

matrix_view_t matrix_submatrix(matrix_t *m, int k1, int k2, int n1, int n2)
{
    matrix_view_t view;
    double *subdata = m->data + k1 * m->tda + k2;
    init_view_matrix(&view.matrix, subdata, n1, n2, 0);
    view.matrix.tda = m->tda;
    return view;
}

vector_view_t vector_subvector(vector_t *v, int offset, int n)
{
    vector_view_t view;
    memset(&view.vector, 0, sizeof(vector_t));
    view.vector.data = v->data + offset * v->stride;
    view.vector.size = n;
    view.vector.stride = v->stride;
    view.vector.owns_data = 0;
    return view;
}

int linalg_LU_decomp(matrix_t *A, permutation_t *p, int *signum)
{
    int i, j, k;
    int N = A->size1;
    assert(A->size1 == A->size2);

    for (i = 0; i < N; i++)
        p->data[i] = i;
    *signum = 1;

    for (j = 0; j < N - 1; j++) {
        double max_val = fabs(matrix_get(A, j, j));
        int max_row = j;
        for (i = j + 1; i < N; i++) {
            double val = fabs(matrix_get(A, i, j));
            if (val > max_val) {
                max_val = val;
                max_row = i;
            }
        }

        if (max_val < 1e-30)
            return -1;

        if (max_row != j) {
            for (k = 0; k < N; k++) {
                double tmp = matrix_get(A, j, k);
                matrix_set(A, j, k, matrix_get(A, max_row, k));
                matrix_set(A, max_row, k, tmp);
            }
            {
                int tmp = p->data[j];
                p->data[j] = p->data[max_row];
                p->data[max_row] = tmp;
            }
            *signum = -(*signum);
        }

        double ajj = matrix_get(A, j, j);
        if (fabs(ajj) < 1e-30)
            return -1;

        for (i = j + 1; i < N; i++) {
            double aij = matrix_get(A, i, j) / ajj;
            matrix_set(A, i, j, aij);
            for (k = j + 1; k < N; k++) {
                matrix_set(A, i, k,
                    matrix_get(A, i, k) - aij * matrix_get(A, j, k));
            }
        }
    }
    return 0;
}

int linalg_LU_invert(const matrix_t *LU, const permutation_t *p, matrix_t *inverse)
{
    int i, j, k;
    int N = LU->size1;
    double *col = (double *)malloc((size_t)N * sizeof(double));

    for (j = 0; j < N; j++) {
        for (i = 0; i < N; i++)
            col[i] = (p->data[i] == j) ? 1.0 : 0.0;

        for (i = 0; i < N; i++) {
            double s = col[i];
            for (k = 0; k < i; k++)
                s -= matrix_get(LU, i, k) * col[k];
            col[i] = s;
        }

        for (i = N - 1; i >= 0; i--) {
            double s = col[i];
            for (k = i + 1; k < N; k++)
                s -= matrix_get(LU, i, k) * col[k];
            col[i] = s / matrix_get(LU, i, i);
        }

        for (i = 0; i < N; i++)
            matrix_set(inverse, i, j, col[i]);
    }

    free(col);
    return 0;
}

static int svd_2x2(const double Ain[4], double U[4], double V[4], double S[2])
{
    double a = Ain[0], b = Ain[1], c = Ain[2], d = Ain[3];

    double ata = a * a + c * c;
    double atb = a * b + c * d;
    double btb = b * b + d * d;

    double trace = ata + btb;
    double det   = ata * btb - atb * atb;

    double disc = sqrt(MAX(trace * trace - 4.0 * det, 0.0));
    S[0] = sqrt((trace + disc) / 2.0);
    S[1] = (S[0] > 1e-30) ? sqrt(MAX(det, 0.0)) / S[0] : 0.0;

    if (S[0] < S[1]) {
        double t = S[0]; S[0] = S[1]; S[1] = t;
    }

    double s1sq = S[0] * S[0];

    double v1x, v1y;
    if (fabs(atb) < 1e-15) {
        v1x = 1.0; v1y = 0.0;
    } else {
        v1x = atb;
        v1y = s1sq - ata;
        double nrm = sqrt(v1x * v1x + v1y * v1y);
        v1x /= nrm; v1y /= nrm;
    }

    V[0] = v1x;  V[1] = -v1y;
    V[2] = v1y;  V[3] =  v1x;

    double inv_s0 = (S[0] > 1e-15) ? 1.0 / S[0] : 0.0;
    double inv_s1 = (S[1] > 1e-15) ? 1.0 / S[1] : 0.0;

    U[0] = (a * V[0] + b * V[2]) * inv_s0;
    U[2] = (c * V[0] + d * V[2]) * inv_s0;
    U[1] = (a * V[1] + b * V[3]) * inv_s1;
    U[3] = (c * V[1] + d * V[3]) * inv_s1;

    if (S[1] < 1e-15) {
        double nrm = sqrt(U[0] * U[0] + U[2] * U[2]);
        if (nrm > 0.0) { U[0] /= nrm; U[2] /= nrm; }
        U[1] = -U[2];
        U[3] =  U[0];
    }

    return 0;
}

int linalg_SV_decomp(matrix_t *A, matrix_t *V, vector_t *S, vector_t *work)
{
    (void)work;
    assert(A->size1 == 2 && A->size2 == 2);
    assert(V->size1 == 2 && V->size2 == 2);
    assert(S->size == 2);

    double Ain[4] = {
        matrix_get(A, 0, 0), matrix_get(A, 0, 1),
        matrix_get(A, 1, 0), matrix_get(A, 1, 1)
    };
    double U[4], Vout[4], sv[2];

    svd_2x2(Ain, U, Vout, sv);

    matrix_set(A, 0, 0, U[0]); matrix_set(A, 0, 1, U[1]);
    matrix_set(A, 1, 0, U[2]); matrix_set(A, 1, 1, U[3]);

    matrix_set(V, 0, 0, Vout[0]); matrix_set(V, 0, 1, Vout[1]);
    matrix_set(V, 1, 0, Vout[2]); matrix_set(V, 1, 1, Vout[3]);

    vector_set(S, 0, sv[0]);
    vector_set(S, 1, sv[1]);

    return 0;
}

int linalg_QR_decomp(matrix_t *A, vector_t *tau)
{
    int i, j, k;
    int M = A->size1;
    int N = A->size2;
    int K = MIN(M, N);

    for (k = 0; k < K; k++) {
        double norm_x = 0.0;
        for (i = k; i < M; i++) {
            norm_x += matrix_get(A, i, k) * matrix_get(A, i, k);
        }
        norm_x = sqrt(norm_x);

        if (norm_x < 1e-30) {
            vector_set(tau, k, 0.0);
            continue;
        }

        double xk = matrix_get(A, k, k);
        double alpha = (xk > 0.0) ? -norm_x : norm_x;

        double vk = xk - alpha;
        matrix_set(A, k, k, alpha);

        for (i = k + 1; i < M; i++) {
            matrix_set(A, i, k, matrix_get(A, i, k) / vk);
        }

        double sum_vsq = 1.0;
        for (i = k + 1; i < M; i++) {
            double v = matrix_get(A, i, k);
            sum_vsq += v * v;
        }
        vector_set(tau, k, 2.0 / sum_vsq);

        for (j = k + 1; j < N; j++) {
            double w = matrix_get(A, k, j);
            for (i = k + 1; i < M; i++) {
                w += matrix_get(A, i, k) * matrix_get(A, i, j);
            }
            w *= vector_get(tau, k);

            matrix_set(A, k, j, matrix_get(A, k, j) - w);
            for (i = k + 1; i < M; i++) {
                matrix_set(A, i, j,
                    matrix_get(A, i, j) - w * matrix_get(A, i, k));
            }
        }
    }

    return 0;
}

int linalg_QR_lssolve(const matrix_t *QR, const vector_t *tau,
                      const vector_t *b, vector_t *x, vector_t *residual)
{
    int i, j, k;
    int M = QR->size1;
    int N = QR->size2;
    int K = MIN(M, N);
    int need_free_work = 0;
    vector_t *work;

    if (residual) {
        work = residual;
    } else {
        work = vector_alloc(M);
        need_free_work = 1;
    }

    for (i = 0; i < M; i++)
        vector_set(work, i, vector_get(b, i));

    for (k = 0; k < K; k++) {
        double tau_k = vector_get(tau, k);
        if (tau_k == 0.0) continue;

        double w = vector_get(work, k);
        for (i = k + 1; i < M; i++) {
            w += matrix_get(QR, i, k) * vector_get(work, i);
        }
        w *= tau_k;

        vector_set(work, k, vector_get(work, k) - w);
        for (i = k + 1; i < M; i++) {
            vector_set(work, i,
                vector_get(work, i) - w * matrix_get(QR, i, k));
        }
    }

    for (i = N - 1; i >= 0; i--) {
        double s = vector_get(work, i);
        for (j = i + 1; j < N; j++) {
            s -= matrix_get(QR, i, j) * vector_get(x, j);
        }
        double rii = matrix_get(QR, i, i);
        vector_set(x, i, (fabs(rii) < 1e-30) ? 0.0 : (s / rii));
    }

    if (need_free_work)
        vector_free(work);

    return 0;
}

int blas_dgemm(CBLAS_TRANSPOSE_t TransA, CBLAS_TRANSPOSE_t TransB,
               double alpha, const matrix_t *A, const matrix_t *B,
               double beta, matrix_t *C)
{
    int i, j, k;
    int m = (TransA == CblasNoTrans) ? A->size1 : A->size2;
    int n = (TransB == CblasNoTrans) ? B->size2 : B->size1;
    int inner = (TransA == CblasNoTrans) ? A->size2 : A->size1;

    assert(C->size1 == m);
    assert(C->size2 == n);

    for (i = 0; i < m; i++) {
        for (j = 0; j < n; j++) {
            double sum = 0.0;
            for (k = 0; k < inner; k++) {
                double aik = (TransA == CblasNoTrans)
                    ? matrix_get(A, i, k)
                    : matrix_get(A, k, i);
                double bkj = (TransB == CblasNoTrans)
                    ? matrix_get(B, k, j)
                    : matrix_get(B, j, k);
                sum += aik * bkj;
            }
            double cij = matrix_get(C, i, j);
            matrix_set(C, i, j, alpha * sum + beta * cij);
        }
    }

    return 0;
}
