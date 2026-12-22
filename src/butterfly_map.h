/*
 * Copyright (c) 2012-2022 The University of Tennessee and The University
 *                         of Tennessee Research Foundation. All rights
 *                         reserved.
 *
 */

#ifndef _RBT_MAPPING_H_
#define _RBT_MAPPING_H_
#include "parsec/data_distribution.h"
#include "parsec/data_dist/matrix/matrix.h"
#include "parsec/arena.h"

typedef struct{
  int m;
  int n;
} seg_count_t;

typedef struct{
  int m1;
  int m2;
  int n1;
  int n2;
} seg_size_t;

typedef struct{
  seg_count_t t_cnt, b_cnt, l_cnt, r_cnt, c_cnt;
  seg_size_t  t_sz,  b_sz,  l_sz,  r_sz,  c_sz;
  int c_seg_cnt_m;
  int c_seg_cnt_n;
  int tot_seg_cnt_m;
  int tot_seg_cnt_n;
  int spm, mpm, epm;
  int spn, mpn, epn;
} seg_info_t;

/* Number of different segment shapes: 6 horizontal x 6 vertical types, see
 * segment_to_type_index(). Not all of them exist for a given butterfly. */
#define BUTTERFLY_SEG_TYPES 36

/**
 * A data collection describing the segments of the tiles of A touched by one
 * butterfly. A segment is a rectangular piece of a tile of A, it is neither
 * a tile nor a full row of tiles, so it does not fit the data collection
 * wrapping done for the other matrices (see dplasma_wrap_data_collection):
 * what identifies the datatype of a segment is the shape of the segment, and
 * not its location in the matrix.
 *
 * Segments always live in their original tile, with the leading dimension of
 * the tile, and travel with that same leading dimension. A datatype
 * (parsec_arena_datatype_t) is built, through the shared dplasma datatype
 * cache, for each segment shape that appears in the butterfly. Use SEG_ADT()
 * in the JDF to get the datatype of the segment (m, n).
 */
typedef struct parsec_seg_dc{
 parsec_tiled_matrix_t super;
 parsec_tiled_matrix_t *A_org;
 seg_info_t seg_info;
 int level;
 size_t elem_size;                                    /* size of an element of A */
 parsec_arena_datatype_t seg_adt[BUTTERFLY_SEG_TYPES]; /* indexed by segment_to_type_index() */
 int seg_adt_valid[BUTTERFLY_SEG_TYPES];
 parsec_data_t **seg_data;                            /* the parsec_data_t of each segment, lazily created */
}parsec_seg_dc_t;

/* forward declarations */
seg_info_t parsec_rbt_calculate_constants(const parsec_tiled_matrix_t *A, int L, int ib, int jb);
void segment_to_tile(const parsec_seg_dc_t *seg_dc, int m, int n, int *m_tile, int *n_tile, uintptr_t *offset);
int type_index_to_sizes(const seg_info_t *seg, int type_index, unsigned *m_sz, unsigned *n_sz);
int segment_to_arena_index(const parsec_seg_dc_t* but_dc, int m, int n);
int segment_to_type_index(const seg_info_t *seg, int m, int n);

/**
 * Create the data collection of the segments of the butterfly (ib, jb) of level
 * L for the matrix A, with elements of type dtype and size elem_size. Returns
 * NULL if the segments cannot be described (A must use the tile storage).
 * The shape datatypes are set up, and released by parsec_seg_dc_free().
 */
parsec_seg_dc_t *parsec_seg_dc_new(parsec_tiled_matrix_t *A, int L, int ib, int jb,
                                   parsec_datatype_t dtype, size_t elem_size);
void parsec_seg_dc_free(parsec_seg_dc_t *seg_dc);

/* The datatype to use for the segment (m, n): for both sides of the shape of
 * a memory dependency, and for the data side of the shape of any other. */
static inline const parsec_arena_datatype_t *
SEG_ADT(const parsec_seg_dc_t *seg_dc, int m, int n)
{
    return &seg_dc->seg_adt[segment_to_type_index(&seg_dc->seg_info, m, n)];
}

#endif
