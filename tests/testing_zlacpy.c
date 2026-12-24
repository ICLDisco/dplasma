/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"

static const dplasma_enum_t lacpy_uplos[3]   = { dplasmaUpperLower, dplasmaUpper, dplasmaLower };
static const char          *lacpy_uplostr[3] = { "UpperLower", "Upper", "Lower" };

static uint64_t
gpu_tasks(void)
{
    uint64_t total = 0;
    for( unsigned int i = 0; i < parsec_nb_devices; ++i ) {
        if( parsec_mca_device_is_gpu(i) )
            total += parsec_mca_device_get(i)->executed_tasks;
    }
    return total;
}

static void
run_zlacpy_cpu( parsec_context_t *parsec, dplasma_enum_t uplo,
                parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B )
{
    parsec_taskpool_t *tp = dplasma_zlacpy_New( uplo, A, B );
    tp->devices_index_mask = 1<<0; /* Only CPU ! */
    parsec_context_add_taskpool( parsec, tp );
    parsec_context_start( parsec );
    parsec_context_wait( parsec );
    dplasma_zlacpy_Destruct( tp );
}

/* Copy uplo of A into a copy of B0, on any device, and require the result to
 * match exactly a reference that still holds B0 outside of uplo. LAPACKE
 * computes the reference of a LAPACK matrix on the arrays themselves, so that
 * it does not share the conversions to and from the tiles with the result.
 * DPLASMA computes the reference of a tiled matrix on the CPU only. */
static int
check_zlacpy( parsec_context_t *parsec, int loud, dplasma_enum_t uplo,
              parsec_tiled_matrix_t *A, parsec_tiled_matrix_t *B0,
              parsec_tiled_matrix_t *B, parsec_tiled_matrix_t *Bref, int expect_gpu )
{
    run_zlacpy_cpu( parsec, dplasmaUpperLower, B0, B );
    uint64_t before = gpu_tasks();
    int status = dplasma_zlacpy( parsec, uplo, A, B );
    uint64_t executed = gpu_tasks() - before;
    int wrong_device = (executed != 0) != expect_gpu;
    if( wrong_device ) {
        fprintf(stderr, "LACPY: expected %s, got %llu GPU tasks\n",
                expect_gpu ? "GPU work" : "host-only copy", (unsigned long long)executed);
    }

    if( PARSEC_MATRIX_LAPACK == B->storage ) {
        const dplasma_complex64_t *a  = ((parsec_matrix_block_cyclic_t *)A)->mat;
        const dplasma_complex64_t *b0 = ((parsec_matrix_block_cyclic_t *)B0)->mat;
        const dplasma_complex64_t *b  = ((parsec_matrix_block_cyclic_t *)B)->mat;
        dplasma_complex64_t *bref = ((parsec_matrix_block_cyclic_t *)Bref)->mat;
        int ldb = B->llm;
        long mismatches = 0;

        memcpy( bref, b0, (size_t)ldb * B->n * sizeof(dplasma_complex64_t) );
        LAPACKE_zlacpy_work( LAPACK_COL_MAJOR, dplasma_lapack_const( uplo ),
                             B->m, B->n, a, A->llm, bref, ldb );
        for( int j = 0; j < B->n; j++ ) {
            for( int i = 0; i < B->m; i++ ) {
                mismatches += (b[(size_t)j * ldb + i] != bref[(size_t)j * ldb + i]);
            }
        }
        if( loud > 2 ) {
            printf("  %ld elements of B differ from Bref\n", mismatches);
        }
        return status || wrong_device || (0 != mismatches);
    }

    run_zlacpy_cpu( parsec, dplasmaUpperLower, B0, Bref );
    run_zlacpy_cpu( parsec, uplo, A, Bref );

    dplasma_zgeadd( parsec, dplasmaNoTrans, -1., Bref, 1., B );
    double Rnorm = dplasma_zlange( parsec, dplasmaMaxNorm, B );
    if( loud > 2 ) {
        printf("  ||B - Bref||_max = %e\n", Rnorm);
    }
    return status || wrong_device || (0. != Rnorm);
}

/* Different tile grids cannot use map2. Check the entire allocation, including
 * the padding and everything outside the two offset views. */
static int
check_lapack_views( parsec_context_t *parsec )
{
    parsec_matrix_block_cyclic_t source, dest;
    dplasma_complex64_t input[13 * 12], output[17 * 14];
    int failed = 0;
    parsec_matrix_block_cyclic_lap_init(&source, PARSEC_MATRIX_COMPLEX_DOUBLE,
        PARSEC_MATRIX_LAPACK, 0, 4, 4, 13, 12, 4, 4, 7, 5, 1, 1, 1, 1, 0, 0);
    parsec_matrix_block_cyclic_lap_init(&dest, PARSEC_MATRIX_COMPLEX_DOUBLE,
        PARSEC_MATRIX_LAPACK, 0, 3, 3, 17, 14, 3, 6, 7, 5, 1, 1, 1, 1, 0, 0);
    source.mat = input;
    dest.mat = output;
    for( int i = 0; i < 13 * 12; ++i )
        input[i] = i + 1;
    for( int u = 0; u < 3; ++u ) {
        for( int i = 0; i < 17 * 14; ++i )
            output[i] = -1;
        failed |= dplasma_zlacpy(parsec, lacpy_uplos[u], &source.super, &dest.super);
        for( int j = 0; j < 14; ++j ) {
            for( int i = 0; i < 17; ++i ) {
                int row = i - 3, col = j - 6;
                int copied = row >= 0 && row < 7 && col >= 0 && col < 5 &&
                             (lacpy_uplos[u] != dplasmaUpper || row <= col) &&
                             (lacpy_uplos[u] != dplasmaLower || row >= col);
                failed |= output[i + 17*j] != (copied ? input[row + 4 + 13*(col + 4)] : -1);
            }
        }
    }
    parsec_tiled_matrix_destroy(&dest.super);
    parsec_tiled_matrix_destroy(&source.super);
    return failed;
}

/* Shift ten complete columns by one. Separate region copies would race at
 * each boundary even though each memmove is individually overlap-safe. */
static int
check_lapack_overlap( parsec_context_t *parsec )
{
    parsec_matrix_block_cyclic_t source, dest;
    dplasma_complex64_t buffer[17 * 11];
    parsec_matrix_block_cyclic_lap_init(&source, PARSEC_MATRIX_COMPLEX_DOUBLE,
        PARSEC_MATRIX_LAPACK, 0, 8, 1, 17, 11, 0, 0, 17, 10, 1, 1, 1, 1, 0, 0);
    parsec_matrix_block_cyclic_lap_init(&dest, PARSEC_MATRIX_COMPLEX_DOUBLE,
        PARSEC_MATRIX_LAPACK, 0, 8, 1, 17, 11, 0, 1, 17, 10, 1, 1, 1, 1, 0, 0);
    source.mat = dest.mat = buffer;
    for( int i = 0; i < 17 * 11; ++i )
        buffer[i] = i;
    int failed = dplasma_zlacpy(parsec, dplasmaUpperLower, &source.super, &dest.super);
    for( int i = 0; i < 17 * 11; ++i )
        failed |= buffer[i] != (i < 17 ? i : i - 17);
    parsec_tiled_matrix_destroy(&dest.super);
    parsec_tiled_matrix_destroy(&source.super);
    return failed;
}

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    int iparam[IPARAM_SIZEOF];
    int info = 0;
    int Aseed = 3872;
    int Bseed = 2873;

    /* Set defaults for non argv iparams */
    iparam_default_gemm(iparam);
    iparam_default_ibnbmb(iparam, 0, 200, 200);

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);

    LDA = max(LDA, M);

    if( nodes == 1 ) {
        info = check_lapack_views(parsec);
        printf(" ---- TESTING ZLACPY (LAPACK offset views) ...... %s\n",
               info ? "FAILED !" : "PASSED !");
        int overlap = check_lapack_overlap(parsec);
        printf(" ---- TESTING ZLACPY (LAPACK overlap) ...... %s\n",
               overlap ? "FAILED !" : "PASSED !");
        info |= overlap;
    }

    int gpu = -1;
    for( unsigned int i = 0; i < parsec_nb_devices; ++i ) {
#if defined(DPLASMA_HAVE_CUDA_KERNELS)
        if( PARSEC_DEV_CUDA == parsec_mca_device_get(i)->type )
            gpu = i;
#endif
#if defined(DPLASMA_HAVE_HIP)
        if( PARSEC_DEV_HIP == parsec_mca_device_get(i)->type )
            gpu = i;
#endif
    }

    for( int lapack = 0; lapack < 2; lapack++ ) {
        const char *layout = lapack ? "LAPACK" : "TILE";

        /* The LAPACK matrices are entirely local, as the reference works on
         * their arrays (see parsec_matrix_block_cyclic_lap_t in common.h). */
        if( lapack && nodes > 1 ) {
            if( rank == 0 ) {
                printf(" ---- TESTING ZLACPY (LAPACK) ...... SKIPPED (single process only)\n");
            }
            continue;
        }

        /* Both initializations take the same arguments; the LAPACK one also
         * sets the LAPACK tile datatype that the conversions rely on. */
#define lacpy_matrix_init (lapack ? parsec_matrix_block_cyclic_lap_init : parsec_matrix_block_cyclic_init)
        typedef parsec_matrix_block_cyclic_t lacpy_matrix_t;
#define ALLOCATE_LACPY_MATRIX(DC)                                                        \
        PASTE_CODE_ALLOCATE_MATRIX(DC, 1,                                                \
            lacpy_matrix, (&DC, PARSEC_MATRIX_COMPLEX_DOUBLE,                            \
                           lapack ? PARSEC_MATRIX_LAPACK : PARSEC_MATRIX_TILE,           \
                           rank, MB, NB, LDA, N, 0, 0,                                   \
                           M, N, P, nodes/P, KP, KQ, IP, JQ))
        ALLOCATE_LACPY_MATRIX(dcA);
        ALLOCATE_LACPY_MATRIX(dcB0);
        ALLOCATE_LACPY_MATRIX(dcB);
        ALLOCATE_LACPY_MATRIX(dcBref);
#undef ALLOCATE_LACPY_MATRIX
#undef lacpy_matrix_init

        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA,  Aseed );
        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcB0, Bseed );
        dplasma_zlaset( parsec, dplasmaUpperLower, 0., 0., &dcB.super );
        dplasma_zlaset( parsec, dplasmaUpperLower, 0., 0., &dcBref.super );
        PASTE_CODE_REGISTER_MATRIX(dcA);
        PASTE_CODE_REGISTER_MATRIX(dcB0);
        PASTE_CODE_REGISTER_MATRIX(dcB);
        PASTE_CODE_REGISTER_MATRIX(dcBref);

        /* Registration alone must not offload. On one rank also exercise
         * source-only and destination-only affinity, one per layout. */
        int test_gpu = (gpu >= 0 && nodes == 1);
        for( int bound = 0; bound <= test_gpu; ++bound ) {
            if( bound ) {
                parsec_tiled_matrix_t *preferred = lapack ? &dcB.super : &dcA.super;
                for( int i = 0; i < preferred->nb_local_tiles; ++i ) {
                    if( NULL != preferred->data_map[i] )
                        parsec_advise_data_on_device(preferred->data_map[i], gpu,
                                                     PARSEC_DEV_DATA_ADVICE_PREFERRED_DEVICE);
                }
            }
            for( int u = 0; u < 3; u++ ) {
                int rc = check_zlacpy( parsec, (rank == 0) ? loud : 0, lacpy_uplos[u],
                                       &dcA.super, &dcB0.super, &dcB.super, &dcBref.super, bound );
                if( rank == 0 ) {
                    printf(" ---- TESTING ZLACPY (%s, %s, %s) ...... %s\n",
                           lacpy_uplostr[u], layout, bound ? "GPU" : "host",
                           (0 == rc) ? "PASSED !" : "FAILED !");
                }
                info |= rc;
            }
        }

        PASTE_CODE_FREE_MATRIX(dcBref);
        PASTE_CODE_FREE_MATRIX(dcB);
        PASTE_CODE_FREE_MATRIX(dcB0);
        PASTE_CODE_FREE_MATRIX(dcA);
    }

    cleanup_parsec(parsec, iparam);

    return info;
}
