/*
 * Copyright (c) 2026      NVIDIA Corporation.  All rights reserved.
 *
 * @precisions normal z -> s d c
 *
 * Kernels written against the task interfaces of dplasma (z*.jdfi): they
 * serve, as incarnations, every task class that implements the interface,
 * whatever its JDF. In real precisions ZHERK is DSYRK and ZHER2K is DSYR2K,
 * hence the complex-only ZSYRK and ZHER2K kernels.
 */
#ifndef _dplasma_zkernels_h_
#define _dplasma_zkernels_h_

#include "parsec/parsec_config.h"
#include "parsec/parsec_internal.h"

BEGIN_C_DECLS

int dplasma_zpotrf_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrsm_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrmm_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zherk_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zgemm_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zsyr2k_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zlauum_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrtri_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
#if defined(PRECISION_z) || defined(PRECISION_c)
int dplasma_zsyrk_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zher2k_cpu(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
#endif

#if defined(DPLASMA_HAVE_CUDA)
int dplasma_zpotrf_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrsm_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrmm_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zherk_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zgemm_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zsyr2k_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
#if defined(PRECISION_z) || defined(PRECISION_c)
int dplasma_zsyrk_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zher2k_cuda(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
#endif
#endif  /* defined(DPLASMA_HAVE_CUDA) */

#if defined(DPLASMA_HAVE_HIP)
int dplasma_zpotrf_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrsm_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_ztrmm_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zherk_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zgemm_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zsyr2k_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
#if defined(PRECISION_z) || defined(PRECISION_c)
int dplasma_zsyrk_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
int dplasma_zher2k_hip(parsec_execution_stream_t *es, parsec_task_exec_t *exec);
#endif
#endif  /* defined(DPLASMA_HAVE_HIP) */

END_C_DECLS

#endif  /* _dplasma_zkernels_h_ */
