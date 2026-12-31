/*
 * Copyright (c) 2009-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "common.h"
#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"

int main(int argc, char ** argv)
{
    parsec_context_t* parsec;
    double Cnorm, Rnorm, result;
    double threshold = 10.;
    double eps = LAPACKE_dlamch_work('e');
    char *resultstr;
    int iparam[IPARAM_SIZEOF];
    int ret = 0;
    int s, t;

    /* Set defaults for non argv iparams */
    iparam_default_facto(iparam);
    iparam_default_ibnbmb(iparam, 48, 192, 192);
    iparam[IPARAM_KP] = 1;
    iparam[IPARAM_KQ] = 4;
    iparam[IPARAM_LDA] = -'m';

    /* Initialize PaRSEC */
    parsec = setup_parsec(argc, argv, iparam);
    PASTE_CODE_IPARAM_LOCALS(iparam);

    if (N < K) {
        printf("WARNING: N must be greater or equal to K (Set N = K)\n");
        N = K;
        NT = KT;
    }

    LDA = max(N, LDA);

    /* initializing matrix structure */
    PASTE_CODE_ALLOCATE_MATRIX(dcA, 1,
        parsec_matrix_block_cyclic, (&dcA, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                               rank, MB, NB, LDA, N, 0, 0,
                               K, N, P, nodes/P, KP, KQ, IP, JQ));
    PASTE_CODE_ALLOCATE_MATRIX(dcT, 1,
        parsec_matrix_block_cyclic, (&dcT, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                               rank, IB, NB, MT*IB, N, 0, 0,
                               KT*IB, N, P, nodes/P, KP, KQ, IP, JQ));
    PASTE_CODE_ALLOCATE_MATRIX(dcQ, 1,
        parsec_matrix_block_cyclic, (&dcQ, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                               rank, MB, NB, LDA, N, 0, 0,
                               N, N, P, nodes/P, KP, KQ, IP, JQ));

    /* matrix generation */
    if(loud > 3) printf("+++ Generate matrices ... ");
    dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcA, 3872);
    PASTE_CODE_REGISTER_MATRIX(dcA);
    dplasma_zlaset( parsec, dplasmaUpperLower, 0., 0., (parsec_tiled_matrix_t *)&dcT);
    PASTE_CODE_REGISTER_MATRIX(dcT);
    if(loud > 3) printf("Done\n");

    if(loud > 3) printf("+++ Factorize A ... ");
    dplasma_zgelqf(parsec,
                   (parsec_tiled_matrix_t*)&dcA,
                   (parsec_tiled_matrix_t*)&dcT);
    if(loud > 3) printf("Done\n");

    if(loud > 3) printf("+++ Generate Q ... ");
    if( gpus > 0 )
        dplasma_zlaset( parsec, dplasmaUpperLower, 0., 0., &dcQ.super );
    PASTE_CODE_REGISTER_MATRIX(dcQ);
    dplasma_zunglq( parsec,
                    (parsec_tiled_matrix_t *)&dcA,
                    (parsec_tiled_matrix_t *)&dcT,
                    (parsec_tiled_matrix_t *)&dcQ);
    if(loud > 3) printf("Done\n");

    for (s=0; s<2; s++) {

        int Cm = (sides[s] == dplasmaLeft) ? N : M;
        int Cn = (sides[s] == dplasmaLeft) ? M : N;
        LDC = max(LDC, Cm);

        PASTE_CODE_ALLOCATE_MATRIX(dcC, 1,
            parsec_matrix_block_cyclic, (&dcC, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                   rank, MB, NB, LDC, Cn, 0, 0,
                                   Cm, Cn, P, nodes/P, KP, KQ, IP, JQ));
        PASTE_CODE_ALLOCATE_MATRIX(dcC0, 1,
            parsec_matrix_block_cyclic, (&dcC0, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
                                   rank, MB, NB, LDC, Cn, 0, 0,
                                   Cm, Cn, P, nodes/P, KP, KQ, IP, JQ));

        dplasma_zplrnt( parsec, 0, (parsec_tiled_matrix_t *)&dcC0, 2354);
        PASTE_CODE_REGISTER_MATRIX(dcC0);
        Cnorm = dplasma_zlange(parsec, dplasmaOneNorm, (parsec_tiled_matrix_t *)&dcC0);

        if (Cnorm == 0.)
            Cnorm = 1.;

        for (t=0; t<2; t++) {
#if defined(PRECISION_z) || defined(PRECISION_c)
            if (t==1) t++;
#endif

            dplasma_zlacpy( parsec, dplasmaUpperLower,
                            (parsec_tiled_matrix_t *)&dcC0,
                            (parsec_tiled_matrix_t *)&dcC);
            PASTE_CODE_REGISTER_MATRIX(dcC);

            dplasma_zunmlq( parsec, sides[s], trans[t],
                            (parsec_tiled_matrix_t *)&dcA,
                            (parsec_tiled_matrix_t *)&dcT,
                            (parsec_tiled_matrix_t *)&dcC);

            if (sides[s] == dplasmaLeft ) {
                dplasma_zgemm( parsec, trans[t], dplasmaNoTrans,
                               -1., (parsec_tiled_matrix_t *)&dcQ,
                                    (parsec_tiled_matrix_t *)&dcC0,
                               1.,  (parsec_tiled_matrix_t *)&dcC);
            } else {
                dplasma_zgemm( parsec, dplasmaNoTrans, trans[t],
                               -1., (parsec_tiled_matrix_t *)&dcC0,
                                    (parsec_tiled_matrix_t *)&dcQ,
                               1.,  (parsec_tiled_matrix_t *)&dcC);
            }

            Rnorm = dplasma_zlange(parsec, dplasmaOneNorm, (parsec_tiled_matrix_t *)&dcC);
            result = Rnorm / ((double)N * Cnorm * eps);

            if (loud && rank == 0) {
                printf("***************************************************\n");
                if ( loud > 3 ) {
                    printf( "-- ||C||_1 = %e, ||R||_1 = %e, ||R||_1 / (N * ||C||_1 * eps) = %e\n",
                            Cnorm, Rnorm, result );
                }

                if (  isnan(Rnorm) || isinf(Rnorm) ||
                      isnan(result) || isinf(result) || (result >= threshold) ) {
                    resultstr = " FAILED";
                    ret |= 1;
                }
                else{
                    resultstr = "... PASSED";
                }
                printf(" ---- TESTING ZUNMLQ (%s, %s) ...%s !\n",
                       sidestr[s], transstr[t], resultstr);
            }
        }

        PASTE_CODE_FREE_MATRIX(dcC0);
        PASTE_CODE_FREE_MATRIX(dcC);
    }

    PASTE_CODE_FREE_MATRIX(dcA);
    PASTE_CODE_FREE_MATRIX(dcT);
    PASTE_CODE_FREE_MATRIX(dcQ);

    cleanup_parsec(parsec, iparam);

    return ret;
}
