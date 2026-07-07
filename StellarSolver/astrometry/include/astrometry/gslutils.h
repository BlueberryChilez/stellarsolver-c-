#ifndef AN_GSL_UTILS_H
#define AN_GSL_UTILS_H

#include "math_cacl.h"

typedef matrix_t              gsl_matrix;
typedef vector_t              gsl_vector;
typedef permutation_t         gsl_permutation;
typedef matrix_view_t         gsl_matrix_view;
typedef matrix_const_view_t   gsl_matrix_const_view;
typedef vector_view_t         gsl_vector_view;
typedef vector_view_t         _gsl_vector_view;
typedef matrix_view_t         _gsl_matrix_view;

#define gsl_matrix_alloc(r,c)          matrix_alloc(r,c)
#define gsl_matrix_free(m)             matrix_free(m)
#define gsl_vector_alloc(s)            vector_alloc(s)
#define gsl_vector_free(v)             vector_free(v)
#define gsl_permutation_alloc(s)       permutation_alloc(s)
#define gsl_permutation_free(p)        permutation_free(p)

#define gsl_matrix_set(m,i,j,x)        matrix_set(m,i,j,x)
#define gsl_matrix_get(m,i,j)          matrix_get(m,i,j)
#define gsl_vector_set(v,i,x)          vector_set(v,i,x)
#define gsl_vector_get(v,i)            vector_get(v,i)
#define gsl_matrix_memcpy(d,s)         matrix_memcpy(d,s)

#define gsl_matrix_view_array(d,r,c)          matrix_view_array(d,r,c)
#define gsl_matrix_const_view_array(d,r,c)    matrix_const_view_array(d,r,c)
#define gsl_matrix_submatrix(m,k1,k2,n1,n2)   matrix_submatrix(m,k1,k2,n1,n2)
#define gsl_vector_subvector(v,off,n)         vector_subvector(v,off,n)

#define gsl_linalg_LU_decomp(LU,p,s)     linalg_LU_decomp(LU,p,s)
#define gsl_linalg_LU_invert(LU,p,inv)   linalg_LU_invert(LU,p,inv)
#define gsl_linalg_SV_decomp(A,V,S,w)    linalg_SV_decomp(A,V,S,w)
#define gsl_linalg_QR_decomp(A,tau)      linalg_QR_decomp(A,tau)
#define gsl_linalg_QR_lssolve(A,tau,b,x,r)  linalg_QR_lssolve(A,tau,b,x,r)

#define gsl_blas_dgemm(TA,TB,alpha,A,B,beta,C)  blas_dgemm(TA,TB,alpha,A,B,beta,C)

#define gsl_set_error_handler(h)   ((void)0)
#define gsl_strerror(e)            "math_cacl"

void gslutils_use_error_system();

int gslutils_solve_leastsquares(gsl_matrix* A, gsl_vector** B,
                                gsl_vector** X, gsl_vector** resids,
                                int NB);

int gslutils_solve_leastsquares_v(gsl_matrix* A, int NB, ...);

void gslutils_matrix_multiply(gsl_matrix* C, const gsl_matrix* A, const gsl_matrix* B);

int gslutils_invert_3x3(const double* A, double* B);

#endif
