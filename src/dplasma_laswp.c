/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */
#include <assert.h>
#include <pthread.h>
#include <string.h>

#include "parsec/utils/mca_param.h"
#include "dplasma_laswp.h"

int dplasma_laswp_build_map(const int *ipiv, int npiv, int ntop, int inc, int mb, int *map)
{
    int *top = DPLASMA_LASWP_MAP_TOP(map);
    int *pair_row = DPLASMA_LASWP_MAP_PAIR_ROW(map, mb);
    int *pair_src = DPLASMA_LASWP_MAP_PAIR_SRC(map, mb);
    int nlow = 0, npairs = 0;
    int step, i, j;

    assert((npiv <= ntop) && (ntop <= mb));
    for( i = 0; i < ntop; i++ ) top[i] = i;

    /* The rows below the top tile that have been touched, with their current
     * content, are kept in pair_row/pair_src: at most one per pivot. */
    for( step = 0; step < npiv; step++ ) {
        int row = (inc > 0) ? step : npiv - 1 - step;
        int piv = ipiv[row] - 1;
        int content;

        if( piv == row ) continue;
        if( piv < 0 ) return -1;
        if( piv < ntop ) {
            content = top[row]; top[row] = top[piv]; top[piv] = content;
            continue;
        }
        for( j = 0; (j < nlow) && (pair_row[j] != piv); j++ ) ;
        if( j == nlow ) {
            pair_row[nlow] = piv;
            pair_src[nlow] = piv;
            nlow++;
        }
        content = top[row];
        top[row] = pair_src[j];
        pair_src[j] = content;
    }

    /* Keep the rows that do not end up with their own content. They received
     * a row of the top tile, which is all the tiles below need to know. */
    for( j = 0; j < nlow; j++ ) {
        if( pair_src[j] == pair_row[j] ) continue;
        assert(pair_src[j] < ntop);
        pair_row[npairs] = pair_row[j];
        pair_src[npairs] = pair_src[j];
        npairs++;
    }
    DPLASMA_LASWP_MAP_NPAIRS(map) = npairs;
    return 0;
}

#define DPLASMA_LASWP_COPY_ROWS(T)                                            \
    do {                                                                      \
        const T *s = (const T *)src;                                          \
        T *d = (T *)dst;                                                      \
        for( e = 0; e < nent; e++ ) {                                         \
            int key = (DPLASMA_LASWP_SCATTER == mode) ? pair_row[e] : top[e]; \
            int drow, srow;                                                   \
            if( (key < lo) || (key >= hi) ) continue;                         \
            drow = (DPLASMA_LASWP_SCATTER == mode) ? key - lo : e;            \
            srow = (DPLASMA_LASWP_GATHER == mode) ? key - lo                  \
                 : (DPLASMA_LASWP_MERGE == mode) ? e : pair_src[e];           \
            for( j = 0; j < ncols; j++ )                                      \
                d[drow + (size_t)j * ldd] = s[srow + (size_t)j * lds];        \
        }                                                                     \
    } while(0)

typedef struct { double re, im; } dplasma_laswp_z_t;

void dplasma_laswp_rows(int mode, const int *map, int mb, int ntop, int lo, int hi,
                        int ncols, size_t elem_size,
                        const void *src, int lds, void *dst, int ldd)
{
    const int *top = DPLASMA_LASWP_MAP_TOP(map);
    const int *pair_row = DPLASMA_LASWP_MAP_PAIR_ROW(map, mb);
    const int *pair_src = DPLASMA_LASWP_MAP_PAIR_SRC(map, mb);
    int nent = (DPLASMA_LASWP_SCATTER == mode) ? DPLASMA_LASWP_MAP_NPAIRS(map) : ntop;
    int e, j;

    switch( elem_size ) {
    case sizeof(float):             DPLASMA_LASWP_COPY_ROWS(float); break;
    case sizeof(double):            DPLASMA_LASWP_COPY_ROWS(double); break;
    case sizeof(dplasma_laswp_z_t): DPLASMA_LASWP_COPY_ROWS(dplasma_laswp_z_t); break;
    default: assert(0);
    }
}

static pthread_once_t dplasma_laswp_gather_once = PTHREAD_ONCE_INIT;
static char *dplasma_laswp_gather_spec = NULL;

static void dplasma_laswp_gather_register(void)
{
    (void)parsec_mca_param_reg_string_name("dplasma", "laswp_gather",
        "How dplasma_zlaswp() brings the rows of the tiles below the diagonal "
        "back to the tile of each block of pivots: \"chain\" passes that tile "
        "down the column, \"tree\" reduces partial tiles with a binary tree.",
        false, false, "chain", &dplasma_laswp_gather_spec);
}

int dplasma_laswp_gather_from_mca(void)
{
    pthread_once(&dplasma_laswp_gather_once, dplasma_laswp_gather_register);
    if( (NULL != dplasma_laswp_gather_spec) && (0 == strcmp(dplasma_laswp_gather_spec, "tree")) )
        return DPLASMA_LASWP_GATHER_TREE;
    return DPLASMA_LASWP_GATHER_CHAIN;
}
