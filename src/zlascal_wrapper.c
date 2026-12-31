/*
 * Copyright (c) 2011-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> c d s
 *
 */

#include <cblas.h>
#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasmaaux.h"
#include "cores/core_blas.h"


static int
dplasma_zlascal_operator( parsec_execution_stream_t *es,
                         const parsec_tiled_matrix_t *descA,
                         void *_A,
                         dplasma_enum_t uplo, int m, int n,
                         void *args )
{
    dplasma_complex64_t *A     = (dplasma_complex64_t*)_A;
    dplasma_complex64_t  alpha = *((dplasma_complex64_t*)args);
    int i;
    int tempmm, tempnn, ldam;
    (void)es;

    tempmm = ((m)==((descA->mt)-1)) ? ((descA->m)-(m*(descA->mb))) : (descA->mb);
    tempnn = ((n)==((descA->nt)-1)) ? ((descA->n)-(n*(descA->nb))) : (descA->nb);
    ldam = BLKLDD( descA, m );

    /* Overwrite uplo when outside the diagonal */
    if (m != n) {
        uplo = dplasmaUpperLower;
    }

    switch ( uplo ) {
    case dplasmaUpper:
        for(i=0; i<tempnn; i++) {
            cblas_zscal( dplasma_imin( i+1, tempmm ), CBLAS_SADDR(alpha), A+i*ldam, 1 );
        }
        break;

    case dplasmaLower:
        for(i=0; i<dplasma_imin( tempnn, tempmm ); i++) {
            cblas_zscal( tempmm-i, CBLAS_SADDR(alpha), A+i*ldam+i, 1 );
        }
        break;
    default:
        for(i=0; i<tempnn; i++) {
            cblas_zscal( tempmm, CBLAS_SADDR(alpha), A+i*ldam, 1 );
        }
        break;
    }

    return 0;
}

#if defined(DPLASMA_HAVE_CUDA_KERNELS) || defined(DPLASMA_HAVE_HIP)
static int
dplasma_zlascal_gpu_operator( parsec_device_gpu_module_t *gpu_device,
                              parsec_gpu_exec_stream_t *gpu_stream,
                              const parsec_tiled_matrix_t *descA,
                              void *A,
                              int uplo, int m, int n,
                              void *args )
{
    int tempmm = ((m)==((descA->mt)-1)) ? ((descA->m)-(m*(descA->mb))) : (descA->mb);
    int tempnn = ((n)==((descA->nt)-1)) ? ((descA->n)-(n*(descA->nb))) : (descA->nb);
    int ldam = BLKLDD( descA, m );
#if defined(PRECISION_z) || defined(PRECISION_c)
    const int is_complex = 1;
#else
    const int is_complex = 0;
#endif

    if( m != n ) {
        uplo = dplasmaUpperLower;
    }
#if defined(DPLASMA_HAVE_CUDA_KERNELS)
    if( PARSEC_DEV_CUDA == gpu_device->super.type ) {
        return dplasma_cuda_lascal( uplo, tempmm, tempnn,
                                    sizeof(dplasma_complex64_t), is_complex,
                                    args, A, ldam,
                                    ((parsec_cuda_exec_stream_t*)gpu_stream)->cuda_stream );
    }
#endif
#if defined(DPLASMA_HAVE_HIP)
    if( PARSEC_DEV_HIP == gpu_device->super.type ) {
        return dplasma_hip_lascal( uplo, tempmm, tempnn,
                                   sizeof(dplasma_complex64_t), is_complex,
                                   args, A, ldam,
                                   ((parsec_hip_exec_stream_t*)gpu_stream)->hip_stream );
    }
#endif
    return -1;
}
#endif  /* defined(DPLASMA_HAVE_CUDA_KERNELS) || defined(DPLASMA_HAVE_HIP) */

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zlascal_New - Generates the taskpool that scales a matrix by a given scalar.
 *
 * See dplasma_apply_New() for further information.
 *
 *  WARNINGS:
 *      - The computations are not done by this call.
 *      - This routine is equivalent to the pzlascal routine from ScaLapack and
 *  not to the zlascl/pzlascl routines from Lapack/ScaLapack.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *          Specifies which part of matrix A is set:
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is referenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *          = dplasmaUpperHessenberg: A is an upper Hessenberg matrix (Not
 *          supported)
 *
 * @param[in] alpha
 *          The scalar to use to scale the matrix.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A. Any tiled matrix
 *          descriptor can be used.
 *          On exit, the matrix A is scaled by alpha.
 *
 *******************************************************************************
 *
 * @return
 *          \retval NULL if incorrect parameters are given.
 *          \retval The parsec taskpool describing the operation that can be
 *          enqueued in the runtime with parsec_context_add_taskpool(). It, then, needs to be
 *          destroy with dplasma_zlascal_Destruct();
 *
 *******************************************************************************
 *
 * @sa dplasma_zlascal
 * @sa dplasma_zlascal_Destruct
 * @sa dplasma_clascal_New
 * @sa dplasma_dlascal_New
 * @sa dplasma_slascal_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zlascal_New( dplasma_enum_t uplo,
                     dplasma_complex64_t alpha,
                     parsec_tiled_matrix_t *A )
{
    dplasma_complex64_t *a = (dplasma_complex64_t*)malloc(sizeof(dplasma_complex64_t));
    *a = alpha;

    parsec_taskpool_t *tp = dplasma_apply_New( uplo, A, dplasma_zlascal_operator, (void*)a );
#if defined(DPLASMA_HAVE_CUDA_KERNELS) || defined(DPLASMA_HAVE_HIP)
    /* Without the operator, the device bodies are trimmed and A is updated in
     * place on the CPU. */
    if( NULL != tp && dplasma_tiles_on_device( tp, uplo, A ) ) {
        dplasma_apply_set_gpu_operator( tp, dplasma_zlascal_gpu_operator );
    }
#endif
    return tp;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zlascal_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zlascal_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlascal_New
 * @sa dplasma_zlascal
 *
 ******************************************************************************/
void
dplasma_zlascal_Destruct( parsec_taskpool_t *tp )
{
    dplasma_apply_Destruct(tp);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zlascal - Scales a matrix by a given scalar.
 *
 *
 *  WARNINGS:
 *      - This routine is equivalent to the pzlascal routine from ScaLapack and
 *  not to the zlascl/pzlascl routines from Lapack/ScaLapack.
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * @param[in] uplo
 *          Specifies which part of matrix A is set:
 *          = dplasmaUpperLower: All matrix is referenced.
 *          = dplasmaUpper:      Only upper part is referenced.
 *          = dplasmaLower:      Only lower part is referenced.
 *          = dplasmaUpperHessenberg: A is an upper Hessenberg matrix (Not
 *          supported)
 *
 * @param[in] alpha
 *          The scalar to use to scale the matrix.
 *
 * @param[in,out] A
 *          Descriptor of the distributed matrix A. Any tiled matrix
 *          descriptor can be used.
 *          On exit, the matrix A is scaled by alpha.
 *
 *******************************************************************************
 *
 * @return
 *          \retval -i if the ith parameters is incorrect.
 *          \retval 0 on success.
 *
 *******************************************************************************
 *
 * @sa dplasma_zlascal_New
 * @sa dplasma_zlascal_Destruct
 * @sa dplasma_clascal
 * @sa dplasma_dlascal
 * @sa dplasma_slascal
 *
 ******************************************************************************/
int
dplasma_zlascal( parsec_context_t     *parsec,
                 dplasma_enum_t          uplo,
                 dplasma_complex64_t    alpha,
                 parsec_tiled_matrix_t *A )
{
    parsec_taskpool_t *parsec_zlascal = NULL;

    /* Check input arguments */
    if ((uplo != dplasmaLower) &&
        (uplo != dplasmaUpper) &&
        (uplo != dplasmaUpperLower))
    {
        dplasma_error("dplasma_zlascal", "illegal value of type");
        return -2;
    }

    parsec_zlascal = dplasma_zlascal_New(uplo, alpha, A);

    if ( parsec_zlascal != NULL ) {
        parsec_context_add_taskpool(parsec, (parsec_taskpool_t*)parsec_zlascal);
        dplasma_wait_until_completion(parsec);
        dplasma_zlascal_Destruct( parsec_zlascal );
    }
    return 0;
}
