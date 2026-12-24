/*
 * Copyright (c) 2020-2024 The University of Tennessee and The University
 *                         of Tennessee Research Foundation. All rights
 *                         reserved.
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 */
#ifndef INCLUDE_DPLASMA_LAPACK_DTT_H
#define INCLUDE_DPLASMA_LAPACK_DTT_H

#include "dplasma/config.h"
#include <parsec.h>
#include <parsec/mca/device/device_gpu.h>
#include "dplasma/types.h"
#include "dplasma/types_lapack.h"

/* DON'T CHANGE SHAPE */
#define DPLASMA_SHAPE_SAME      -1

/* Obtain location on matrix.
 */
static inline
int LOC(const parsec_tiled_matrix_t *dM, int m, int n)
{
    return dplasma_tile_location(dM, m, n);
}

/* Obtain LDA of the current datacopy.
 */
static inline
int LDA_internal(const dplasma_data_collection_t *ddc, parsec_data_copy_t *cp)
{
    int rc;
    const lapack_info_t *info;
    const parsec_arena_datatype_t *adt;
    (void)rc;
    /* obtain the lda of this dc->dtt */
    rc = dplasma_get_info_from_datatype(ddc, cp->dtt, &info, &adt);
    assert(rc == 0);
    PARSEC_DEBUG_VERBOSE(14, parsec_debug_output,
        "CP %p [%p] [type %p] lda %d", cp, cp->device_private, cp->dtt, info->lda);
    return info->lda;
}
#define LDA(ddc, FLOW_NAME)\
    LDA_internal(ddc, _f_##FLOW_NAME)

/* Obtain the appropriate parsec_arena_datatype_t for a given location and shape in the datacollection
 */
static inline const parsec_arena_datatype_t*
ADTT_DC(const dplasma_data_collection_t *ddc, int loc, int target_shape, int target_layout)
{
    int rc;
    lapack_info_t info;
    const parsec_arena_datatype_t *adt;
    (void)rc;

    info.loc = loc;
    info.shape = target_shape;
    info.layout = target_layout;

    /* obtain the dtt for the location & layout with the target_shape */
    rc = dplasma_get_datatype_from_info(ddc, &info, &adt);
    assert(rc == 0);

    PARSEC_DEBUG_VERBOSE(18, parsec_debug_output,
        "LOC %d target_shape %d target_layout %d-> dtt %p ", loc, target_shape, target_layout, adt->opaque_dtt);
    return adt;
}

/* Obtain the appropriate parsec_arena_datatype_t that represents the type of the datacopy with the given shape
 */
static parsec_arena_datatype_t adt_null_dc;
static inline const parsec_arena_datatype_t*
ADTT_CP(parsec_data_copy_t *cp, const dplasma_data_collection_t *ddc, int target_loc, int target_shape)
{
    const parsec_arena_datatype_t *adt;
    const lapack_info_t* cp_info;
    int rc;
    (void)rc;

    if(cp == NULL) {
      /* this flow is not actually originating an output dep */
      /* this case happens because the JDF generated code obtains the ADT before
       * evaluating the guards for the successors during iterate successors.
       */
      return &adt_null_dc;
    }

    /* obtain the location & layout of this dc->dtt */
    rc = dplasma_get_info_from_datatype(ddc, cp->dtt, &cp_info, &adt);
    assert(rc == 0);

    if(( cp_info->shape == target_shape )||(target_shape == DPLASMA_SHAPE_SAME)){
      PARSEC_DEBUG_VERBOSE(18, parsec_debug_output,
                           "CP %p [type %p] -> target_shape %d target_loc %d dtt %p",
                            cp, cp->dtt, target_shape, target_loc, adt->opaque_dtt);
      return adt;
    }

    /* make a copy of the info, don't alter the one currently in the hash table */
    lapack_info_t info = *cp_info;
    info.loc = target_loc;
    info.shape = target_shape;
    /* obtain the equivalent dtt for the same location with the target_shape */
    rc = dplasma_get_datatype_from_info(ddc, &info, &adt);
    assert(rc == 0);
    PARSEC_DEBUG_VERBOSE(18, parsec_debug_output,
                         "CP %p [type %p] loc %d layout %d -> dtt %p target_shape %d",
                          cp, cp->dtt, target_loc, info.layout, adt->opaque_dtt, target_shape);
    return adt;
}

/* Datatype used by a memory input dep, for the two sides of its shape.
 * With DPLASMA_FULL_CONVERSION (CMake option, OFF by default) the tiles read
 * from a LAPACK-layout collection are converted to the tiled layout; without
 * it they stay in LAPACK layout unless the wrapper requests packed tiles
 * for GPU write-back. A panel spanning several tiles in place must retain
 * the array stride and defines DPLASMA_ADTT_KEEP_LAPACK_LAYOUT.
 */
#if defined(DPLASMA_ADTT_KEEP_LAPACK_LAYOUT)
#define ADTT_READ(dM, loc, shape, layout) ADTT_DC(dM, loc, shape, LAPACK)
#elif defined(DPLASMA_FULL_CONVERSION)
#define ADTT_READ(dM, loc, shape, layout) ADTT_DC(dM, loc, shape, layout)
#else
#define ADTT_READ(dM, loc, shape, layout) \
    ADTT_DC(dM, loc, shape, (layout) == TILED ? (dM)->task_layout : LAPACK)
#endif

/* Shorthands for the arena datatypes that the shape of a dependency
 * ([ shape = %{ ... %} ]) names, so that the JDF does not have to carry a
 * loc_<FLOW> variable per flow.
 *
 * They all take the matrix NAME M (as in descM / ddescM / M_SHAPE) and the
 * coordinates (i, j) of the tile in M where the data originates. These are
 * the coordinates of the memory reference for a flow that touches the data
 * collection, and the coordinates of the tile the producer read for a flow
 * that comes from another task, which is not necessarily the tile the task
 * is bound to.
 *
 *   ADTT_REMOTE(M, i, j)            what an input dep from a task receives (spec->data)
 *   ADTT_MEM_IN(M, i, j)            what a memory input dep hands to the task (spec->task)
 *   ADTT_MEM_IN_DATA(M, i, j)       the tile a memory input dep reads (spec->data)
 *   ADTT_MEM_OUT(F, M, i, j)        the data of flow F a memory output dep writes back (spec->task)
 *   ADTT_MEM_OUT_DATA(M, i, j)      the tile a memory output dep writes to (spec->data)
 *
 * A dependency names these through a SHAPE_* macro inside
 * [ shape = %{ ... %} ]. parsec-ptgpp compares that invocation, white
 * space included (jdf_compare_expr on the shape text), to decide whether
 * two dependencies share a datatype, and with it one payload when they
 * send to the same process. Spell every invocation with a single space
 * after each comma. The C compiler expands the macro later.
 *
 *   SHAPE_FROM_REMOTE(M, i, j)      input from a task
 *   SHAPE_FROM_LOCAL(M, i, j)       input from the collection on this process
 *   SHAPE_WRITE_TILE(F, M, i, j)    output to the collection
 *
 * A shaped tile, a segment, a named arena datatype, a NEW buffer or a
 * send whose local side is a chosen arena uses SHAPE_DATA, SHAPE_READ,
 * SHAPE_WRITE, SHAPE_NEW or SHAPE_SEND, which take the arena datatypes
 * directly.
 *
 * The JDF must define M_SHAPE for each matrix. A matrix that is used with
 * several shapes in the same JDF (e.g. the LOWER and UPPER parts of A in
 * GEQRF) uses the _S flavors, that take the shape explicitly:
 *
 *   ADTT_REMOTE_S(M, S, i, j)
 *   ADTT_MEM_IN_S(M, S, i, j)
 *   ADTT_MEM_IN_DATA_S(M, S, i, j)
 *   ADTT_MEM_OUT_S(F, M, S, i, j)
 *   ADTT_MEM_OUT_DATA_S(M, S, i, j)
 */
#define ADTT_REMOTE_S(M, S, i, j) \
    ADTT_DC(ddesc##M, LOC(desc##M, i, j), S, TILED)
#define ADTT_MEM_IN_S(M, S, i, j) \
    ADTT_READ(ddesc##M, LOC(desc##M, i, j), S, TILED)
#define ADTT_MEM_IN_DATA_S(M, S, i, j) \
    ADTT_READ(ddesc##M, LOC(desc##M, i, j), S, LAPACK)
#define ADTT_MEM_OUT_S(F, M, S, i, j) \
    ADTT_CP(_f_##F, ddesc##M, LOC(desc##M, i, j), S)
#define ADTT_MEM_OUT_DATA_S(M, S, i, j) \
    ADTT_DC(ddesc##M, LOC(desc##M, i, j), S, LAPACK)

#define ADTT_REMOTE(M, i, j)         ADTT_REMOTE_S(M, M##_SHAPE, i, j)
#define ADTT_MEM_IN(M, i, j)         ADTT_MEM_IN_S(M, M##_SHAPE, i, j)
#define ADTT_MEM_IN_DATA(M, i, j)    ADTT_MEM_IN_DATA_S(M, M##_SHAPE, i, j)
#define ADTT_MEM_OUT(F, M, i, j)     ADTT_MEM_OUT_S(F, M, M##_SHAPE, i, j)
#define ADTT_MEM_OUT_DATA(M, i, j)   ADTT_MEM_OUT_DATA_S(M, M##_SHAPE, i, j)

/* What is received from another task, or sent on the wire. */
#define SHAPE_DATA(adt) \
    parsec_dep_type_set_adt(&spec->data, (adt))

/* A tile read from a collection: the tile, then what the task is handed. */
#define SHAPE_READ(tile, seen) \
    parsec_dep_type_set_adt(&spec->data, (tile)); \
    parsec_dep_type_set_adt(&spec->task, (seen))

/* A tile written back. Layouts only; the arena is the one the flow already has. */
#define SHAPE_WRITE(seen, tile) \
    parsec_dep_type_set_datatype(&spec->task, (seen)->opaque_dtt); \
    parsec_dep_type_set_datatype(&spec->data, (tile)->opaque_dtt)

/* A NEW buffer. Only the task side exists. */
#define SHAPE_NEW(seen) \
    parsec_dep_type_set_adt(&spec->task, (seen))

/* Sent to another task: the local arena, and the datatype on the wire. */
#define SHAPE_SEND(task_arena, adt) \
    parsec_dep_type_set_arena(&spec->task, (task_arena)); \
    parsec_dep_type_set_adt(&spec->data, (adt))

/* From another task. */
#define SHAPE_FROM_REMOTE(M, i, j)  SHAPE_DATA(ADTT_REMOTE(M, i, j))
/* From the collection on this process. */
#define SHAPE_FROM_LOCAL(M, i, j)   SHAPE_READ(ADTT_MEM_IN_DATA(M, i, j), ADTT_MEM_IN(M, i, j))
/* Written back to the collection. F is the flow, M the matrix. */
#define SHAPE_WRITE_TILE(F, M, i, j) \
    SHAPE_WRITE(ADTT_MEM_OUT(F, M, i, j), ADTT_MEM_OUT_DATA(M, i, j))

/* Obtain number of rows give datacopy and datacollection */
static inline
void ADTT_INFO_internal(parsec_data_copy_t *cp, const dplasma_data_collection_t *ddc, int *lda, int *rows, int *cols)
{
    int rc;
    const lapack_info_t* info;
    const parsec_arena_datatype_t *adt;
    (void)rc;
    assert(cp != NULL);
    /* obtain the location & layout of this dc->dtt */
    rc = dplasma_get_info_from_datatype(ddc, cp->dtt, &info, &adt);
    assert(rc == 0);
    *lda = info->lda;
    *rows = info->rows;
    *cols = info->cols;
}

#define ADTT_INFO(ddc, FLOW_NAME, lda, rows, cols)\
    ADTT_INFO_internal(_f_##FLOW_NAME, ddc, lda, rows, cols)



/* The collection a flow of a task comes from, which gives the LAPACK layout of
 * its host copies. A copy received from another process carries no collection,
 * so the stage functions ask the JDF instead.
 */
typedef dplasma_data_collection_t *(dplasma_lapack_collection_fn_t)(const parsec_task_t *task,
                                                                    const parsec_flow_t *flow);

/* Functions to transfer data in and out of the GPU.
 * Assuming a full tiled has been allocated on the GPU (mb*nb*size(elem))
 */
#if defined(DPLASMA_HAVE_CUDA)
int
dplasma_cuda_lapack_stage_in(parsec_gpu_task_t *gtask,
                uint32_t flow_mask,
                parsec_gpu_exec_stream_t *gpu_stream,
                dplasma_lapack_collection_fn_t *collection_of);

int
dplasma_cuda_lapack_stage_out(parsec_gpu_task_t *gtask,
                 uint32_t flow_mask,
                 parsec_gpu_exec_stream_t *gpu_stream,
                 dplasma_lapack_collection_fn_t *collection_of);
#define DPLASMA_LAPACK_CUDA_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)                          \
static int PREFIX##_cuda_lapack_stage_in(parsec_gpu_task_t *gtask, uint32_t flow_mask,      \
                                         parsec_gpu_exec_stream_t *gpu_stream)              \
{                                                                                           \
    return dplasma_cuda_lapack_stage_in(gtask, flow_mask, gpu_stream, COLLECTION_OF);       \
}                                                                                           \
static int PREFIX##_cuda_lapack_stage_out(parsec_gpu_task_t *gtask, uint32_t flow_mask,     \
                                          parsec_gpu_exec_stream_t *gpu_stream)             \
{                                                                                           \
    return dplasma_cuda_lapack_stage_out(gtask, flow_mask, gpu_stream, COLLECTION_OF);      \
}
#else
#define DPLASMA_LAPACK_CUDA_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)
#endif /* defined(DPLASMA_HAVE_CUDA) */
#if defined(DPLASMA_HAVE_HIP)
int
dplasma_hip_lapack_stage_in(parsec_gpu_task_t *gtask,
                uint32_t flow_mask,
                parsec_gpu_exec_stream_t *gpu_stream,
                dplasma_lapack_collection_fn_t *collection_of);

int
dplasma_hip_lapack_stage_out(parsec_gpu_task_t *gtask,
                 uint32_t flow_mask,
                 parsec_gpu_exec_stream_t *gpu_stream,
                 dplasma_lapack_collection_fn_t *collection_of);
#define DPLASMA_LAPACK_HIP_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)                           \
static int PREFIX##_hip_lapack_stage_in(parsec_gpu_task_t *gtask, uint32_t flow_mask,       \
                                        parsec_gpu_exec_stream_t *gpu_stream)               \
{                                                                                           \
    return dplasma_hip_lapack_stage_in(gtask, flow_mask, gpu_stream, COLLECTION_OF);        \
}                                                                                           \
static int PREFIX##_hip_lapack_stage_out(parsec_gpu_task_t *gtask, uint32_t flow_mask,      \
                                         parsec_gpu_exec_stream_t *gpu_stream)              \
{                                                                                           \
    return dplasma_hip_lapack_stage_out(gtask, flow_mask, gpu_stream, COLLECTION_OF);       \
}
#else
#define DPLASMA_LAPACK_HIP_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)
#endif /* defined(DPLASMA_HAVE_HIP) */

/* Define PREFIX_cuda_lapack_stage_in/out and PREFIX_hip_lapack_stage_in/out, the
 * stage functions a JDF names in the BODY of its GPU incarnations, finding the
 * collection of each flow with COLLECTION_OF.
 */
#define DPLASMA_LAPACK_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)                               \
    DPLASMA_LAPACK_CUDA_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)                              \
    DPLASMA_LAPACK_HIP_STAGE_FUNCTIONS(PREFIX, COLLECTION_OF)

#endif /* INCLUDE_DPLASMA_LAPACK_DTT_H */

