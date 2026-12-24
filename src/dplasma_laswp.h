/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */
#ifndef _DPLASMA_LASWP_H_
#define _DPLASMA_LASWP_H_

#include <stddef.h>

/*
 * The row interchanges of one block of pivots, in the form the tasks of
 * zlaswp.jdf use them. Rows are counted from the first row of the top tile
 * (the tile the block of pivots belongs to), from 0. Replaying the
 * interchanges only ever moves original rows of the top tile into the tiles
 * below it, so the block amounts to:
 *   - for each row i of the top tile, the row whose original content it ends
 *     up with (in the top tile or below it);
 *   - a list of pairs (r, i): row r, below the top tile, ends up with the
 *     original row i of the top tile.
 * Both are stored in one int buffer of DPLASMA_LASWP_MAP_SIZE(mb) elements.
 */
#define DPLASMA_LASWP_MAP_SIZE(mb)          (1 + 3 * (mb))
#define DPLASMA_LASWP_MAP_NPAIRS(map)       ((map)[0])
#define DPLASMA_LASWP_MAP_TOP(map)          ((map) + 1)
#define DPLASMA_LASWP_MAP_PAIR_ROW(map, mb) ((map) + 1 + (mb))
#define DPLASMA_LASWP_MAP_PAIR_SRC(map, mb) ((map) + 1 + 2 * (mb))

/* Builds the map of the npiv pivots of ipiv (1-based, relative to the top
 * tile, as LAPACK's laswp takes them), applied in increasing order if inc > 0
 * and in decreasing order otherwise. The top tile has ntop rows, and
 * npiv <= ntop <= mb. Returns -1 if a pivot is not positive. */
int dplasma_laswp_build_map(const int *ipiv, int npiv, int ntop, int inc, int mb, int *map);

/*
 * Copies of rows between two column-major buffers of ncols columns, driven by
 * the map. Only the rows whose index (relative to the top tile) falls in
 * [lo, hi) are involved:
 *   GATHER:  dst[i] = src[top[i] - lo]  for the top rows i whose source is in
 *            [lo, hi); src holds the rows [lo, hi).
 *   MERGE:   dst[i] = src[i]            for the same top rows; both buffers
 *            are top tiles.
 *   SCATTER: dst[r - lo] = src[i]       for the pairs (r, i) with r in
 *            [lo, hi); src is the original top tile, dst holds the rows
 *            [lo, hi).
 */
enum {
    DPLASMA_LASWP_GATHER  = 0,
    DPLASMA_LASWP_MERGE   = 1,
    DPLASMA_LASWP_SCATTER = 2
};

void dplasma_laswp_rows(int mode, const int *map, int mb, int ntop, int lo, int hi,
                        int ncols, size_t elem_size,
                        const void *src, int lds, void *dst, int ldd);

/* How the tiles below the top tile send their rows back to it. */
enum {
    DPLASMA_LASWP_GATHER_CHAIN = 0,  /* along the column, one tile after the other */
    DPLASMA_LASWP_GATHER_TREE  = 1   /* through a binary reduction tree */
};

/* The gather that the dplasma_laswp_gather MCA parameter selects ("chain",
 * the default, or "tree"). */
int dplasma_laswp_gather_from_mca(void);

#endif /* _DPLASMA_LASWP_H_ */
