/*
 * Copyright (c) 2010-2023 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasmaaux.h"
#include "cores/core_blas.h"
#include "parsec/data_dist/matrix/matrix.h"
#include "parsec/private_mempool.h"

#include <math.h>
#include <stdlib.h>
#include <cblas.h>
#include <string.h>

#include "butterfly_map.h"
#include "zhebut.h"
#include "zgebut.h"
#include "zgebmm.h"
#include <lapacke.h>

#define CREATE_N_ENQUEUE 0x0
#define DESTRUCT         0x1


/* HE for Hermitian */

/*
 * dplasma_zhebut_New()
 */
parsec_taskpool_t*
dplasma_zhebut_New( parsec_tiled_matrix_t *A, dplasma_complex64_t *U_but_vec, int i_block, int j_block, int level, int *info)
{
    parsec_taskpool_t *parsec_zhebut = NULL;
    parsec_seg_dc_t *seg_descA;
    parsec_memory_pool_t* pool_0;
    dplasma_complex64_t *U_before, *U_after;
    int mt, nt, N;

    (void)info;

    seg_descA = parsec_seg_dc_new(A, level, i_block, j_block,
                                  parsec_datatype_double_complex_t, sizeof(dplasma_complex64_t));
    if( NULL == seg_descA ) return NULL;

    N  = A->lm;
    mt = seg_descA->seg_info.tot_seg_cnt_m;
    nt = seg_descA->seg_info.tot_seg_cnt_n;

    pool_0 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( pool_0, A->mb * A->nb * sizeof(dplasma_complex64_t) );

    U_before = &U_but_vec[level*N];
    U_after  = &U_but_vec[level*N];

    parsec_zhebut = (parsec_taskpool_t *)parsec_zhebut_new(seg_descA,U_before, U_after, nt, mt, pool_0);

    return parsec_zhebut;
}

void
dplasma_zhebut_Destruct( parsec_taskpool_t *tp )
{
    parsec_zhebut_taskpool_t *obut = (parsec_zhebut_taskpool_t *)tp;
    parsec_seg_dc_t *seg_descA = obut->_g_descA;
    parsec_memory_pool_t *pool_0 = obut->_g_pool_0;

    parsec_taskpool_free(tp);

    /* The datatypes of the segments and the pool are not used anymore */
    parsec_seg_dc_free(seg_descA);
    dplasma_private_memory_fini(pool_0);
    free(pool_0);
}

/* GE for General */

/*
 * dplasma_zgebut_New()
 */
parsec_taskpool_t*
dplasma_zgebut_New( parsec_tiled_matrix_t *A, dplasma_complex64_t *U_but_vec, int i_block, int j_block, int level, int *info)
{
    parsec_taskpool_t *parsec_zgebut = NULL;
    parsec_seg_dc_t *seg_descA;
    parsec_memory_pool_t *pool_0;
    int mt, nt, N;
    dplasma_complex64_t *U_before, *U_after;

    (void)info;

    seg_descA = parsec_seg_dc_new(A, level, i_block, j_block,
                                  parsec_datatype_double_complex_t, sizeof(dplasma_complex64_t));
    if( NULL == seg_descA ) return NULL;

    N  = A->lm;
    mt = seg_descA->seg_info.tot_seg_cnt_m;
    nt = seg_descA->seg_info.tot_seg_cnt_n;

    U_before = &U_but_vec[level*N];
    U_after  = &U_but_vec[level*N];

    pool_0 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( pool_0, A->mb * A->nb * sizeof(dplasma_complex64_t) );

    parsec_zgebut = (parsec_taskpool_t *)parsec_zgebut_new(seg_descA, U_before, U_after, nt, mt, pool_0);

    return parsec_zgebut;
}

void
dplasma_zgebut_Destruct( parsec_taskpool_t *tp )
{
    parsec_zgebut_taskpool_t *obut = (parsec_zgebut_taskpool_t *)tp;
    parsec_seg_dc_t *seg_descA = obut->_g_descA;
    parsec_memory_pool_t *pool_0 = obut->_g_pool_0;

    parsec_taskpool_free(tp);

    /* The datatypes of the segments and the pool are not used anymore */
    parsec_seg_dc_free(seg_descA);
    dplasma_private_memory_fini(pool_0);
    free(pool_0);
}

/*
 * dplasma_zgebmm_New()
 */
parsec_taskpool_t*
dplasma_zgebmm_New( parsec_tiled_matrix_t *A, dplasma_complex64_t *U_but_vec, int i_block, int j_block, int level, dplasma_enum_t trans, int *info)
{
    parsec_taskpool_t *parsec_zgebmm = NULL;
    parsec_seg_dc_t *seg_descA;
    parsec_memory_pool_t *pool_0;
    int mt, nt, N;

    (void)info;

    seg_descA = parsec_seg_dc_new(A, level, i_block, j_block,
                                  parsec_datatype_double_complex_t, sizeof(dplasma_complex64_t));
    if( NULL == seg_descA ) return NULL;

    N  = A->lm;
    mt = seg_descA->seg_info.tot_seg_cnt_m;
    nt = seg_descA->seg_info.tot_seg_cnt_n;

    U_but_vec = &U_but_vec[level*N];

    pool_0 = (parsec_memory_pool_t*)malloc(sizeof(parsec_memory_pool_t));
    parsec_private_memory_init( pool_0, A->mb * A->nb * sizeof(dplasma_complex64_t) );

    parsec_zgebmm = (parsec_taskpool_t *)parsec_zgebmm_new(seg_descA, U_but_vec, nt, mt, trans, pool_0);

    return parsec_zgebmm;
}

void
dplasma_zgebmm_Destruct( parsec_taskpool_t *tp )
{
    parsec_zgebmm_taskpool_t *obmm = (parsec_zgebmm_taskpool_t *)tp;
    parsec_seg_dc_t *seg_descA = obmm->_g_descA;
    parsec_memory_pool_t *pool_0 = obmm->_g_pool_0;

    parsec_taskpool_free(tp);

    /* The datatypes of the segments and the pool are not used anymore */
    parsec_seg_dc_free(seg_descA);
    dplasma_private_memory_fini(pool_0);
    free(pool_0);
}



/*
 * Blocking Interface
 */

static parsec_taskpool_t **iterate_ops(parsec_tiled_matrix_t *A, int tmp_level,
                                    int target_level, int i_block, int j_block,
                                    parsec_taskpool_t **subop,
                                    parsec_context_t *parsec,
                                    dplasma_complex64_t *U_but_vec,
                                    int destroy, int *info)
{
    if(tmp_level == target_level){
        if( i_block == j_block ){
            if( destroy ){
                dplasma_zhebut_Destruct(*subop);
            }else{
                *subop = dplasma_zhebut_New(A, U_but_vec, i_block, j_block, target_level, info);
            }
        }else{
            if( destroy ){
                dplasma_zgebut_Destruct(*subop);
            }else{
                *subop = dplasma_zgebut_New(A, U_but_vec, i_block, j_block, target_level, info);
            }
        }
        if( !destroy ){
            parsec_context_add_taskpool(parsec, *subop);
        }
        return subop+1;
    }else{
        if( i_block == j_block ){
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block,   2*j_block,   subop, parsec, U_but_vec, destroy, info);
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block+1, 2*j_block,   subop, parsec, U_but_vec, destroy, info);
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block+1, 2*j_block+1, subop, parsec, U_but_vec, destroy, info);
        }else{
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block,   2*j_block,   subop, parsec, U_but_vec, destroy, info);
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block+1, 2*j_block,   subop, parsec, U_but_vec, destroy, info);
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block,   2*j_block+1, subop, parsec, U_but_vec, destroy, info);
            subop = iterate_ops(A, tmp_level+1, target_level, 2*i_block+1, 2*j_block+1, subop, parsec, U_but_vec, destroy, info);
        }
        return subop;
    }

}

static void RBT_zrandom(int N, dplasma_complex64_t *V)
{
    int i;

    for (i=0; i<N; i++){
        V[i] = (dplasma_complex64_t)exp(((random()/(double)RAND_MAX)-0.5)/10.0);
    }

}


int dplasma_zhebut(parsec_context_t *parsec, parsec_tiled_matrix_t *A, dplasma_complex64_t **U_but_ptr, int levels)
{
    parsec_taskpool_t **subop;
    dplasma_complex64_t *U_but_vec, beta;
    int cur_level, N;
    int info = 0;
    int nbhe = 1<<levels;
    int nbge;
    int final_nt = A->nt/(2*nbhe);
#if defined(DEBUG_BUTTERFLY)
    int i;
#endif
    nbge = (levels>0) ? (1<<(levels-1))*((1<<levels)-1) : 0;

    if( PARSEC_MATRIX_TILE != A->storage ){
        fprintf(stderr,"The butterfly transformation requires a matrix stored by tiles\n");
        return -1;
    }
    if( final_nt == 0 ){
        fprintf(stderr,"Too many butterflies. Death by starvation.\n");
        return -1;
    }
    if( A->ln%nbhe != 0 ){
        fprintf(stderr,"Please use a matrix size that is divisible by %d\n - Current Matrix size=%d\n - Number of Hermitian Blocks for this level of RBT=%d\n", 2*nbhe, A->ln, nbhe);
        return -1;
    }

    N = A->lm;

    U_but_vec = (dplasma_complex64_t *)malloc( (levels+1)*N*sizeof(dplasma_complex64_t) );
    *U_but_ptr = U_but_vec;
    srandom(0);
    RBT_zrandom((levels+1)*N, U_but_vec);

    beta = (dplasma_complex64_t)pow(1.0/sqrt(2.0), levels);
    cblas_zscal(levels*N, CBLAS_SADDR(beta), U_but_vec, 1);
#if defined(DEBUG_BUTTERFLY)
    for(i=0; i<levels*N; i++){
        printf("U[%d]: %lf\n",i,creal(U_but_vec[i]));
    }
#endif

    for(cur_level = levels; cur_level >=0; cur_level--){
        nbhe = 1<<cur_level;
        nbge = cur_level > 0 ? (1<<(cur_level-1))*((1<<cur_level)-1) : 0;
        final_nt = A->nt/(2*nbhe);
        if( final_nt == 0 ){
            fprintf(stderr,"Too many butterflies. Death by starvation.\n");
            return -1;
        }
        if( A->ln%nbhe != 0 ){
            fprintf(stderr,"Please use a matrix size that is divisible by %d\n - Current Matrix size=%d\n - Number of Hermitian Blocks for this level of RBT=%d\n", 2*nbhe, A->ln, nbhe);
            return -1;
        }

#if defined(DEBUG_BUTTERFLY)
        printf("\n  =====  Applying Butterfly at level %d\n\n", cur_level);
        fflush(stdout);
#endif

        subop = (parsec_taskpool_t **)malloc((nbhe+nbge) * sizeof(parsec_taskpool_t*));
        (void)iterate_ops(A, 0, cur_level, 0, 0, subop, parsec, U_but_vec, CREATE_N_ENQUEUE, &info);
        dplasma_wait_until_completion(parsec);
        (void)iterate_ops(A, 0, cur_level, 0, 0, subop, parsec, NULL, DESTRUCT, &info);
        free(subop);

#if defined(DEBUG_BUTTERFLY)
        printf("\n\n -+-+-+> Matrix after level %d\n\n", cur_level);
        dplasma_zprint(parsec, dplasmaLower, A);
        printf("\n\n");
#endif

        if( info != 0 ){
            fprintf(stderr,"Terminating the application of butterflies at level: %d\n", cur_level);
            return info;
        }
    }

    return info;
}


