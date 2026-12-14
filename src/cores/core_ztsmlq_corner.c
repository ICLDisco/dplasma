/**
 *
 * @file core_ztsmlq_corner.c
 *
 *  PLASMA core_blas kernel
 *  PLASMA is a software package provided by Univ. of Tennessee,
 *  Univ. of California Berkeley and Univ. of Colorado Denver
 *
 * @version 2.8.0
 * @precisions normal z -> c d s
 *
 **/
#include <lapacke.h>
#include "common.h"
#undef REAL
#define COMPLEX

/***************************************************************************//**
 *
 * @ingroup dplasma_cores_complex64
 *
 *  CORE_ztsmlq_corner: see CORE_ztsmlq
 *
 * This kernel is the LQ counterpart of CORE_ztsmqr_corner. It applies left
 * and right transformations as depicted below:
 * |I - V'TV| * | A1  A2 | * |I - V'T'V|
 *              | A2' A3 |
 * where A1 and A3 are hermitian matrices of which only the upper part is
 * referenced, and A2 is the (full) block located on the right of A1.
 * This is an adhoc implementation, can be further optimized...
 *
 * The parameters are the same as in CORE_ztsmqr_corner, with A2 being the
 * m2-by-n2 block on the right of A1 (m2 == m1), and A3 the m3-by-n3 block
 * (m3 == n3 == n2). WORK must be at least 4 blocks of nb columns, with
 * ldwork >= max(nb, ib).
 *
 ******************************************************************************/
#if defined(PLASMA_HAVE_WEAK)
#pragma weak CORE_ztsmlq_corner = PCORE_ztsmlq_corner
#define CORE_ztsmlq_corner PCORE_ztsmlq_corner
#define CORE_ztsmlq PCORE_ztsmlq
int  CORE_ztsmlq(PLASMA_enum side, PLASMA_enum trans,
                 int M1, int N1, int M2, int N2, int K, int IB,
                 PLASMA_Complex64_t *A1, int lda1,
                 PLASMA_Complex64_t *A2, int lda2,
                 const PLASMA_Complex64_t *V, int ldv,
                 const PLASMA_Complex64_t *T, int ldt,
                 PLASMA_Complex64_t *WORK, int ldwork);
#endif
int CORE_ztsmlq_corner( int m1, int n1, int m2, int n2, int m3, int n3,
                        int k, int ib, int nb,
                        PLASMA_Complex64_t *A1, int lda1,
                        PLASMA_Complex64_t *A2, int lda2,
                        PLASMA_Complex64_t *A3, int lda3,
                        const PLASMA_Complex64_t *V, int ldv,
                        const PLASMA_Complex64_t *T, int ldt,
                        PLASMA_Complex64_t *WORK, int ldwork)
{
    int i, j;
    PLASMA_enum side, trans;

    if ( m1 != n1 ) {
        coreblas_error(1, "Illegal value of M1, N1");
        return -1;
    }

    /*  Rebuild the hermitian block from its upper part: WORK <- A1 */
    for (j = 0; j < n1; j++)
        for (i = 0; i <= j; i++){
            *(WORK + i + j*ldwork) = *(A1 + i + j*lda1);
            if (i < j){
                *(WORK + j + i*ldwork) = conj( *(A1 + i + j*lda1) );
            }
        }

    /*  Copy the conjugate transpose of A2: WORK+nb*ldwork <- A2' */
    for (j = 0; j < n2; j++)
        for (i = 0; i < m2; i++){
            *(WORK + j + (i + nb) * ldwork) = conj( *(A2 + i + j*lda2) );
        }

    side  = PlasmaRight;
    trans = PlasmaConjTrans;

    /*  Right application on | A1 A2 | */
    CORE_ztsmlq(side, trans, m1, n1, m2, n2, k, ib,
                WORK, ldwork, A2, lda2,
                V, ldv, T, ldt,
                WORK + 3*nb*ldwork, ldwork);

    /*  Rebuild the hermitian block from its upper part: WORK+2*nb*ldwork <- A3 */
    for (j = 0; j < n3; j++)
        for (i = 0; i <= j; i++){
            *(WORK + i + (j + 2*nb) * ldwork) = *(A3 + i + j*lda3);
            if (i < j){
                *(WORK + j + (i + 2*nb) * ldwork) = conj( *(A3 + i + j*lda3) );
            }
        }

    /*  Right application on | A2' A3 | */
    CORE_ztsmlq(side, trans, n2, m2, m3, n3, k, ib,
                WORK+nb*ldwork, ldwork, WORK+2*nb*ldwork, ldwork,
                V, ldv, T, ldt,
                WORK + 3*nb*ldwork, ldwork);

    side  = PlasmaLeft;
    trans = PlasmaNoTrans;

    /*  Left application on | A1  | */
    /*                      | A2' | */
    CORE_ztsmlq(side, trans, m1, n1, n2, m2, k, ib,
                WORK, ldwork, WORK+nb*ldwork, ldwork,
                V, ldv, T, ldt,
                WORK + 3*nb*ldwork, ldwork);

    /*  Copy back the final result to the upper part of A1 */
    for (j = 0; j < n1; j++)
        for (i = 0; i <= j; i++)
            *(A1 + i + j*lda1) = *(WORK + i + j*ldwork);

    /*  Left application on | A2 | */
    /*                      | A3 | */
    CORE_ztsmlq(side, trans, m2, n2, m3, n3, k, ib,
                A2, lda2, WORK+2*nb*ldwork, ldwork,
                V,  ldv,  T, ldt,
                WORK + 3*nb*ldwork, ldwork);

    /*  Copy back the final result to the upper part of A3 */
    for (j = 0; j < n3; j++)
        for (i = 0; i <= j; i++)
            *(A3 + i + j*lda3) = *(WORK + i + (j+ 2*nb) * ldwork);

    return PLASMA_SUCCESS;
}
