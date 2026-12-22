/*
 * Copyright (c) 2010-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation.  All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 * Copyright (c) 2013      Inria. All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 */

#include "dplasma.h"
#include "dplasma/types.h"
#include "dplasmaaux.h"

#include "parsec/data_dist/matrix/two_dim_rectangle_cyclic.h"
#include "parsec/data_dist/matrix/sym_two_dim_rectangle_cyclic.h"
#include "parsec/data_dist/matrix/diag_band_to_rect.h"
#include "zhbrdt.h"

#include <pthread.h>

/* The taskpool returned by dplasma_zheev_New() is a compound of three
 * taskpools, and the compound does not own its components. Record what has to
 * be released when the compound is destroyed, indexed by the compound itself.
 */
typedef struct zheev_ctx_s {
    struct zheev_ctx_s                *next;
    parsec_taskpool_t                 *compound;
    parsec_taskpool_t                 *zherbt;
    parsec_diag_band_to_rect_taskpool_t *band2rect;
    parsec_taskpool_t                 *zhbrdt;
    parsec_matrix_block_cyclic_t      *T;
    int                                workspace_registered;
} zheev_ctx_t;

static zheev_ctx_t *zheev_ctx_list = NULL;
static pthread_mutex_t zheev_ctx_lock = PTHREAD_MUTEX_INITIALIZER;

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zheev_New - TO FILL IN CORRECTLY BY THE PERSON WORKING ON IT !!!
 *
 * WARNING: The computations are not done by this call.
 *
 *******************************************************************************
 *
 * @param[in] uplo
 *
 * @param[in,out] A
 *
 * @param[out] info
 *
 *******************************************************************************
 *
 * @return
 *
 *******************************************************************************
 *
 * @sa dplasma_zheev
 * @sa dplasma_zheev_Destruct
 * @sa dplasma_cheev_New
 * @sa dplasma_dheev_New
 * @sa dplasma_sheev_New
 *
 ******************************************************************************/
parsec_taskpool_t*
dplasma_zheev_New(dplasma_enum_t jobz, dplasma_enum_t uplo,
                  parsec_tiled_matrix_t* A,
                  parsec_tiled_matrix_t* W,  /* Should be removed: internal workspace as T */
                  parsec_tiled_matrix_t* Z,
                  int* info )
{
    (void)Z;
    *info = 0;

    /* Check input arguments */
    if( (jobz != dplasmaNoVec) && (jobz != dplasmaVec) ) {
        dplasma_error("dplasma_zheev_New", "illegal value of jobz");
        *info = -1;
        return NULL;
    }
    if( (uplo != dplasmaLower) && (uplo != dplasmaUpper) ) {
        dplasma_error("dplasma_zheev_New", "illegal value of uplo");
        *info = -2;
        return NULL;
    }

    /* TODO: remove those extra check when those options will be implemented */
    if( jobz == dplasmaVec ) {
        dplasma_error("dplasma_zheev_New", "dplasmaVec not implemented (yet)");
        *info = -1;
        return NULL;
    }

    if( dplasmaLower == uplo ) {
        parsec_taskpool_t* zherbt_obj, * zhbrdt_obj;
        parsec_diag_band_to_rect_taskpool_t* band2rect_obj;
        parsec_taskpool_t* zheev_compound;
        parsec_matrix_sym_block_cyclic_t* As = (parsec_matrix_sym_block_cyclic_t*)A;
        int ib=A->nb/3;

        parsec_matrix_block_cyclic_t* T = calloc(1, sizeof(parsec_matrix_block_cyclic_t));
        parsec_matrix_block_cyclic_init(T, PARSEC_MATRIX_COMPLEX_DOUBLE, PARSEC_MATRIX_TILE,
             A->super.myrank, ib, A->nb, A->mt*ib, A->n, 0, 0,
             A->mt*ib, A->n, As->grid.rows, As->grid.cols, As->grid.krows, As->grid.krows, As->grid.ip, As->grid.jq);
        T->mat = parsec_data_allocate((size_t)T->super.nb_local_tiles *
                                     (size_t)T->super.bsiz *
                                     (size_t)parsec_datadist_getsizeoftype(T->super.mtype));
        parsec_data_collection_set_key((parsec_data_collection_t*)T, "zheev_dcT");

        int workspace_registered = dplasma_register_workspace(&T->super);
        zherbt_obj = (parsec_taskpool_t*)dplasma_zherbt_New( uplo, ib, A, (parsec_tiled_matrix_t*)T );
        band2rect_obj = parsec_diag_band_to_rect_new((parsec_matrix_sym_block_cyclic_t*)A, (parsec_matrix_block_cyclic_t*)W,
                A->mt, A->nt, A->mb, A->nb, sizeof(dplasma_complex64_t));
        zhbrdt_obj = (parsec_taskpool_t*)dplasma_zhbrdt_New(W);
        zheev_compound = parsec_compose( zherbt_obj, (parsec_taskpool_t*)band2rect_obj );
        zheev_compound = parsec_compose( zheev_compound, zhbrdt_obj );

        parsec_arena_datatype_t* adt = &band2rect_obj->arenas_datatypes[PARSEC_diag_band_to_rect_DEFAULT_ADT_IDX];
        dplasma_add2arena_tile( adt,
                                A->mb*A->nb*sizeof(dplasma_complex64_t),
                                PARSEC_ARENA_ALIGNMENT_SSE,
                                parsec_datatype_double_complex_t, A->mb );

        zheev_ctx_t* ctx = (zheev_ctx_t*)malloc(sizeof(zheev_ctx_t));
        ctx->compound  = zheev_compound;
        ctx->zherbt    = zherbt_obj;
        ctx->band2rect = band2rect_obj;
        ctx->zhbrdt    = zhbrdt_obj;
        ctx->T         = T;
        ctx->workspace_registered = workspace_registered;
        pthread_mutex_lock(&zheev_ctx_lock);
        ctx->next = zheev_ctx_list;
        zheev_ctx_list = ctx;
        pthread_mutex_unlock(&zheev_ctx_lock);

        return zheev_compound;
    }
    dplasma_error("dplasma_zheev_New", "dplasmaUpper not implemented (yet)");
    *info = -2;
    return NULL;
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 *  dplasma_zheev_Destruct - Free the data structure associated to an taskpool
 *  created with dplasma_zheev_New().
 *
 *******************************************************************************
 *
 * @param[in,out] taskpool
 *          On entry, the taskpool to destroy.
 *          On exit, the taskpool cannot be used anymore.
 *
 *******************************************************************************
 *
 * @sa dplasma_zheev_New
 * @sa dplasma_zheev
 *
 ******************************************************************************/
void
dplasma_zheev_Destruct( parsec_taskpool_t *tp )
{
    zheev_ctx_t *ctx, **prev;

    pthread_mutex_lock(&zheev_ctx_lock);
    for( prev = &zheev_ctx_list; NULL != (ctx = *prev); prev = &ctx->next ) {
        if( ctx->compound == tp ) {
            *prev = ctx->next;
            break;
        }
    }
    pthread_mutex_unlock(&zheev_ctx_lock);

    /* Not created by dplasma_zheev_New(): nothing else to release */
    if( NULL == ctx ) {
        parsec_taskpool_free(tp);
        return;
    }

    /* The compound references the other taskpools, release it first */
    parsec_taskpool_free(tp);

    /* These unwrap the data collections they wrapped */
    dplasma_zherbt_Destruct(ctx->zherbt);
    dplasma_zhbrdt_Destruct(ctx->zhbrdt);

    dplasma_matrix_del2arena( &ctx->band2rect->arenas_datatypes[PARSEC_diag_band_to_rect_DEFAULT_ADT_IDX] );
    parsec_taskpool_free( &ctx->band2rect->super );

    dplasma_unregister_workspace(&ctx->T->super, ctx->workspace_registered);
    parsec_data_free(ctx->T->mat);
    parsec_tiled_matrix_destroy((parsec_tiled_matrix_t*)ctx->T);
    free(ctx->T);
    free(ctx);
}

/**
 *******************************************************************************
 *
 * @ingroup dplasma_complex64
 *
 * dplasma_zheev - TO FILL IN CORRECTLY BY THE PERSON WORKING ON IT !!!
 *
 *******************************************************************************
 *
 * @param[in,out] parsec
 *          The parsec context of the application that will run the operation.
 *
 * COPY OF NEW INTERFACE
 *
 *******************************************************************************
 *
 * @return
 *
 *******************************************************************************
 *
 * @sa dplasma_zheev_New
 * @sa dplasma_zheev_Destruct
 * @sa dplasma_cheev
 * @sa dplasma_dheev
 * @sa dplasma_sheev
 *
 ******************************************************************************/
int
dplasma_zheev( parsec_context_t *parsec,
               dplasma_enum_t jobz, dplasma_enum_t uplo,
               parsec_tiled_matrix_t* A,
               parsec_tiled_matrix_t* W, /* Should be removed */
               parsec_tiled_matrix_t* Z )
{
    parsec_taskpool_t *parsec_zheev = NULL;
    int info = 0;

    /* Check input arguments */
    if( (jobz != dplasmaNoVec) && (jobz != dplasmaVec) ) {
        dplasma_error("dplasma_zheev", "illegal value of jobz");
        return -1;
    }
    if( (uplo != dplasmaLower) && (uplo != dplasmaUpper) ) {
        dplasma_error("dplasma_zheev", "illegal value of uplo");
        return -2;
    }

    parsec_zheev = dplasma_zheev_New( jobz, uplo, A, W, Z, &info );

    if ( parsec_zheev != NULL )
    {
        parsec_context_add_taskpool( parsec, (parsec_taskpool_t*)parsec_zheev);
        dplasma_wait_until_completion(parsec);
        dplasma_zheev_Destruct( parsec_zheev );
        return info;
    }
    else {
        return -101;
    }
}
