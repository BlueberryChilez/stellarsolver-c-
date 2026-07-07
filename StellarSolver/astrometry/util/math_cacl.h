#ifndef MATH_CACL_H
#define MATH_CACL_H

#ifdef __cplusplus
extern "C" {
#endif

typedef enum { CblasNoTrans = 111, CblasTrans = 112 } CBLAS_TRANSPOSE_t;

typedef struct {
    double *data;
    int size1;
    int size2;
    int tda;
    int owns_data;
} matrix_t;

typedef struct {
    double *data;
    int size;
    int stride;
    int owns_data;
} vector_t;

typedef struct {
    matrix_t matrix;
} matrix_view_t;

typedef struct {
    matrix_t matrix;
} matrix_const_view_t;

typedef struct {
    vector_t vector;
} vector_view_t;

typedef struct {
    int *data;
    int size;
    int owns_data;
} permutation_t;

matrix_t *matrix_alloc(int size1, int size2);
void matrix_free(matrix_t *m);
vector_t *vector_alloc(int size);
void vector_free(vector_t *v);
permutation_t *permutation_alloc(int size);
void permutation_free(permutation_t *p);

void matrix_set(matrix_t *m, int i, int j, double x);
double matrix_get(const matrix_t *m, int i, int j);
void vector_set(vector_t *v, int i, double x);
double vector_get(const vector_t *v, int i);
void matrix_memcpy(matrix_t *dest, const matrix_t *src);

matrix_view_t matrix_view_array(double *base, int size1, int size2);
matrix_const_view_t matrix_const_view_array(const double *base, int size1, int size2);
matrix_view_t matrix_submatrix(matrix_t *m, int k1, int k2, int n1, int n2);
vector_view_t vector_subvector(vector_t *v, int offset, int n);

int linalg_LU_decomp(matrix_t *A, permutation_t *p, int *signum);
int linalg_LU_invert(const matrix_t *LU, const permutation_t *p, matrix_t *inverse);

int linalg_SV_decomp(matrix_t *A, matrix_t *V, vector_t *S, vector_t *work);

int linalg_QR_decomp(matrix_t *A, vector_t *tau);
int linalg_QR_lssolve(const matrix_t *QR, const vector_t *tau,
                      const vector_t *b, vector_t *x, vector_t *residual);

int blas_dgemm(CBLAS_TRANSPOSE_t TransA, CBLAS_TRANSPOSE_t TransB,
               double alpha, const matrix_t *A, const matrix_t *B,
               double beta, matrix_t *C);

#ifdef __cplusplus
}
#endif

#endif
