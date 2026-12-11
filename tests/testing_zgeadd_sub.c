/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

/**
 * zgeadd on a submatrix that ends in the middle of a tile, of a LAPACK storage
 * matrix that continues after the submatrix: the last tile of the view is
 * partial while the storage under it is complete. Check that the update is
 * correct inside the view, and that no element outside of the view is touched.
 */

#include "common.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int Aseed = 3872;
    int Bseed = 2873;
    int ret = 0;
    int i, j;
    dplasma_complex64_t alpha = 0.43;
    dplasma_complex64_t beta  = 0.78;

#if defined(PRECISION_z) || defined(PRECISION_c)
    alpha -= I * 0.32;
    beta  += I * 0.21;
#endif

    /* Set defaults for non argv iparams */
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);
    iparam[IPARAM_NGPUS] = DPLASMA_ERR_NOT_SUPPORTED;

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);

    if( nodes > 1 ) {
        /* The reference is computed on the memory of one process */
        if( 0 == rank ) printf("testing_zgeadd_sub: single process test, skipped\n");
        cleanup_parsec(parsec, iparam);
        return 0;
    }

    /* The storage is larger than the view by (at least) one tile, and the view
     * does not end on a tile boundary unless the user asks for it. */
    int LM = M + MB;
    int LN = N + NB;

    PASTE_CODE_ALLOCATE_MATRIX(dcA0, 1,
        parsec_matrix_block_cyclic_lap, (&dcA0, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_LAPACK,
                               rank, MB, NB, LM, LN, 0, 0,
                               LM, LN, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_ALLOCATE_MATRIX(dcB0, 1,
        parsec_matrix_block_cyclic_lap, (&dcB0, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_LAPACK,
                               rank, MB, NB, LM, LN, 0, 0,
                               LM, LN, 1, 1, 1, 1, 0, 0));

    dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA0, Aseed);
    dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcB0, Bseed);

    /* Keep the initial content of B to build the reference */
    size_t nelem = (size_t)LM * (size_t)LN;
    dplasma_complex64_t *A  = (dplasma_complex64_t*)dcA0.mat;
    dplasma_complex64_t *B  = (dplasma_complex64_t*)dcB0.mat;
    dplasma_complex64_t *B0 = (dplasma_complex64_t*)malloc(nelem * sizeof(dplasma_complex64_t));
    memcpy(B0, B, nelem * sizeof(dplasma_complex64_t));

    parsec_tiled_matrix_t *subA = parsec_tiled_matrix_submatrix( (parsec_tiled_matrix_t *)&dcA0, 0, 0, M, N );
    parsec_tiled_matrix_t *subB = parsec_tiled_matrix_submatrix( (parsec_tiled_matrix_t *)&dcB0, 0, 0, M, N );

    ret = dplasma_zgeadd( parsec, dplasmaNoTrans, alpha, subA, beta, subB );
    if( 0 != ret ) {
        fprintf(stderr, "dplasma_zgeadd failed (%d)\n", ret);
    }

    /* B = alpha * A + beta * B inside the view, unchanged outside of it */
    double eps = LAPACKE_dlamch_work('e');
    long wrong_in = 0, wrong_out = 0;
    for( j = 0; j < LN; j++ ) {
        for( i = 0; i < LM; i++ ) {
            size_t pos = (size_t)i + (size_t)j * (size_t)LM;
            if( (i < M) && (j < N) ) {
                dplasma_complex64_t expected = alpha * A[pos] + beta * B0[pos];
                double scale = cabs(alpha * A[pos]) + cabs(beta * B0[pos]);
                if( !(cabs(B[pos] - expected) <= 10.0 * eps * (scale + 1.0)) ) wrong_in++;
            } else {
                if( B[pos] != B0[pos] ) wrong_out++;
            }
        }
    }

    if( 0 == rank ) {
        printf(" ---- TESTING ZGEADD on a %dx%d view of a %dx%d matrix (tile %dx%d): "
               "%ld wrong elements inside, %ld modified outside ...... %s\n",
               M, N, LM, LN, MB, NB, wrong_in, wrong_out,
               (0 == ret) && (0 == wrong_in) && (0 == wrong_out) ? "PASSED !" : "FAILED !");
    }
    if( (0 != ret) || (0 != wrong_in) || (0 != wrong_out) ) ret = 1;

    free(B0);
    free(subA);
    free(subB);
    parsec_data_free(dcA0.mat);
    parsec_tiled_matrix_destroy( (parsec_tiled_matrix_t*)&dcA0);
    parsec_data_free(dcB0.mat);
    parsec_tiled_matrix_destroy( (parsec_tiled_matrix_t*)&dcB0);

    cleanup_parsec(parsec, iparam);
    return ret;
}
