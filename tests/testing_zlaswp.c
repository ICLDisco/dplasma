/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"
#include "dplasmaaux.h"

/* The row interchanges use the GPUs only for a matrix that is already on
 * one, or prefers one. */
static void advise_on_gpus( parsec_context_t *parsec, parsec_tiled_matrix_t *A )
{
#if defined(DPLASMA_HAVE_CUDA) || defined(DPLASMA_HAVE_HIP)
    dplasma_advise_data_on_device( parsec, dplasmaUpperLower, A,
                                   (parsec_tiled_matrix_unary_op_t)dplasma_advise_data_on_device_ops_2D, NULL );
#else
    (void)parsec; (void)A;
#endif
}

/* Pivots as dgetrf picks them, row r with a row in [r, M), the first npiv
 * rows: 1-based and global for LAPACK, as every process draws them from the
 * same seed. */
static void
draw_pivots( int M, int npiv, unsigned int seed, int *ipiv )
{
    for( int r = 0; r < npiv; r++ ) {
        seed = seed * 1103515245u + 12345u;
        ipiv[r] = r + 1 + (int)((seed >> 8) % (unsigned int)(M - r));
    }
}

/* The pivots of tile k of IPIV, relative to the first row of tile row k. */
static void
fill_ipiv( parsec_tiled_matrix_t *IPIV, const int *ipiv )
{
    parsec_data_collection_t *dc = &IPIV->super;

    for( int k = 0; k < IPIV->nt; k++ ) {
        if( (int)dc->myrank != (int)dc->rank_of( dc, 0, k ) ) continue;
        parsec_data_t *data = dc->data_of( dc, 0, k );
        int *tile = (int *)parsec_data_copy_get_ptr( parsec_data_get_copy( data, 0 ) );
        int npiv = dplasma_imin( IPIV->nb, IPIV->n - k * IPIV->nb );
        for( int i = 0; i < npiv; i++ ) {
            tile[i] = ipiv[k * IPIV->nb + i] - k * IPIV->nb;
        }
    }
}

/* Swap the rows of A (generated from seed) on any device, and require the
 * result to match exactly LAPACK's laswp on a copy of A held by process 0. */
static int
check_zlaswp( parsec_context_t *parsec, int loud, int seed, int inc,
              parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *IPIV, const int *ipiv )
{
    int rank = A->super.myrank;
    int M = A->m, N = A->n;
    int mismatches = 0;

    dplasma_zplrnt( parsec, 0, A, seed );
    if( 0 != dplasma_zlaswp( parsec, A, IPIV, inc ) ) {
        return 1;
    }

    PASTE_CODE_ALLOCATE_MATRIX(dcRef, 1,
        parsec_matrix_block_cyclic_lap, (&dcRef, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_LAPACK,
                                         rank, A->mb, A->nb, M, N, 0, 0,
                                         M, N, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_ALLOCATE_MATRIX(dcRes, 1,
        parsec_matrix_block_cyclic_lap, (&dcRes, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_LAPACK,
                                         rank, A->mb, A->nb, M, N, 0, 0,
                                         M, N, 1, 1, 1, 1, 0, 0));
    PASTE_CODE_REGISTER_MATRIX(dcRef);
    PASTE_CODE_REGISTER_MATRIX(dcRes);
    dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcRef, seed );
    dplasma_zlacpy( parsec, dplasmaUpperLower, A, (parsec_tiled_matrix_t *)&dcRes );

    if( 0 == rank ) {
        dplasma_complex64_t *ref = dcRef.mat;
        dplasma_complex64_t *res = dcRes.mat;

        LAPACKE_zlaswp_work( LAPACK_COL_MAJOR, N, ref, M, 1, IPIV->n, ipiv, inc );
        for( int j = 0; j < N; j++ ) {
            for( int i = 0; i < M; i++ ) {
                mismatches += (ref[(size_t)j * M + i] != res[(size_t)j * M + i]);
            }
        }
        if( loud > 2 ) {
            printf("  %d elements differ from LAPACK\n", mismatches);
        }
    }
#if defined(PARSEC_HAVE_MPI)
    MPI_Bcast( &mismatches, 1, MPI_INT, 0, MPI_COMM_WORLD );
#endif

    PASTE_CODE_FREE_MATRIX(dcRes);
    PASTE_CODE_FREE_MATRIX(dcRef);
    return (0 == mismatches) ? 0 : 1;
}

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int info = 0;
    int Aseed = 3872;

    /* Set defaults for non argv iparams */
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);
    iparam[IPARAM_K] = -1;

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);

    /* -K sets the number of pivots, all the rows of A by default. */
    int npiv = ((K <= 0) || (K > M)) ? M : K;
    LDA = max(LDA, M);

    int *ipiv = malloc( npiv * sizeof(int) );
    draw_pivots( M, npiv, (unsigned int)random_seed, ipiv );

    PASTE_CODE_ALLOCATE_MATRIX(dcIPIV, 1,
        parsec_matrix_block_cyclic, (&dcIPIV, PARSEC_MATRIX_INTEGER, PARSEC_MATRIX_TILE,
                                     rank, 1, MB, 1, npiv, 0, 0,
                                     1, npiv, P, nodes/P, KP, KQ, IP, JQ));
    fill_ipiv( (parsec_tiled_matrix_t *)&dcIPIV, ipiv );
    PASTE_CODE_REGISTER_MATRIX(dcIPIV);

    for( int lapack = 0; lapack < 2; lapack++ ) {
        const char *layout = lapack ? "LAPACK" : "TILE";

        /* A LAPACK matrix takes LDA >= M as the leading dimension of its
         * local array, which holds all the rows only on a single row of
         * processes. */
        if( lapack && P > 1 ) {
            if( rank == 0 ) {
                printf(" ---- TESTING ZLASWP (LAPACK) ...... SKIPPED (P > 1)\n");
            }
            continue;
        }

        /* Both initializations take the same arguments; the LAPACK one also
         * sets the LAPACK tile datatype that the conversions rely on. */
#define laswp_matrix_init (lapack ? parsec_matrix_block_cyclic_lap_init : parsec_matrix_block_cyclic_init)
        typedef parsec_matrix_block_cyclic_t laswp_matrix_t;
        PASTE_CODE_ALLOCATE_MATRIX(dcA, 1,
            laswp_matrix, (&dcA, PARSEC_MATRIX_COMPLEX_DOUBLE,
                           lapack ? PARSEC_MATRIX_LAPACK : PARSEC_MATRIX_TILE,
                           rank, MB, NB, LDA, N, 0, 0,
                           M, N, P, nodes/P, KP, KQ, IP, JQ));
#undef laswp_matrix_init
        PASTE_CODE_REGISTER_MATRIX(dcA);
        advise_on_gpus( parsec, (parsec_tiled_matrix_t *)&dcA );

        for( int inc = 1; inc >= -1; inc -= 2 ) {
            int rc = check_zlaswp( parsec, (rank == 0) ? loud : 0, Aseed, inc,
                                   (parsec_tiled_matrix_t *)&dcA,
                                   (parsec_tiled_matrix_t *)&dcIPIV, ipiv );
            if( rank == 0 ) {
                printf(" ---- TESTING ZLASWP (inc %2d, %s) ...... %s\n",
                       inc, layout, (0 == rc) ? "PASSED !" : "FAILED !");
            }
            info |= rc;
        }

        PASTE_CODE_FREE_MATRIX(dcA);
    }

    PASTE_CODE_FREE_MATRIX(dcIPIV);
    free( ipiv );

    cleanup_parsec(parsec, iparam);

    return info;
}
