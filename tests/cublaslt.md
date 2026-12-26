# Choosing a CUDA kernel for NN SUMMA

`testing_dgemm_lt` is a prototype for the next GEMM wrapper, not a new
library API. It measures the whole taskpool on PaRSEC's execution streams.
The fastest isolated GEMM is not necessarily the best kernel when several
GEMMs share a GPU.

## Run the experiment

Use a CUDA-enabled build with tests, double precision and cuBLASLt (tested
with CUDA 12.9). The target is not built by default. From the build directory:

```sh
cmake --build . --target testing_dgemm_lt
export CUDA_VISIBLE_DEVICES=0 OPENBLAS_NUM_THREADS=1
export PARSEC_MCA_device_shift_completion=1
./tests/testing_dgemm_lt -g 1 -c 13 -N 6144 -t 1536 --nruns=3
```

Use one rank, one visible GPU and square matrices with no partial tiles.
Choose an order that fits all three matrices in GPU memory. For the larger
experiment below, use `-N 30720` and repeat with `-t 512`, `768`, `1024`,
`1536` and `2048`. The matrices occupy about 21 GiB, before runtime overhead.

By default the tool compares classic cuBLAS (candidate 0) with up to 256
zero-workspace cuBLASLt heuristic results. To replay one result, set
`DPLASMA_LT_CANDIDATE` to its printed number and repeat the same command.
This number is a position in the current heuristic list, **not** an algorithm
ID or a portable configuration. Check the printed attributes when comparing
runs. Only the benchmark reads this variable.

For each candidate the tool initializes fresh matrices, runs one untimed
GEMM to populate device memory, then reports the median of `--nruns` calls
including taskpool construction and destruction. It rejects timed transfers
and unexpected GPU task counts. A final untimed `C = 0 AB + C` restores the
normal output edge and copies C to the host. The tool verifies the writeback
size and checks 64 entries against long-double dot products, including the
warmup and every application of beta.

## Results that motivated the prototype

The original experiment used a benchmark-only cuBLAS interposer, one H100
SXM 80 GB, CUDA 12.9, 13 CPU workers, four CUDA execution streams, delegated
completions and an experimental PaRSEC loop submitting one task per stream
visit. That loop is **not** required or included here. The initial harness
prefetched the matrices; both versions exclude transfers from timing.

At M = N = K = 30,720 we tested 39 heuristic suggestions and one extra
CTA mapping. These are median TFLOP/s (% of 66.91 TFLOP/s dense FP64
Tensor Core peak). The two leading plans and baseline were repeated in
reverse order for six warm measurements each. All listed plans were in
algorithm family 35. Tuples are tile, stages, inner shape and CTA swizzle IDs.

* NB 512: 28.92 (43.2%) to 32.75 (49.0%), `11/9/4/0`.
* NB 768: 46.79 (69.9%) to 51.83 (77.5%), `15/9/4/0`.
* NB 1024: 51.87 (77.5%) to 55.37 (82.8%), `17/3/3/0`.
* NB 1536: 45.94 (68.7%) to 56.90 (85.0%), `17/3/3/0`.
  `20/9/3/0` was within 0.1%.
* NB 2048: 56.73 (84.8%) to 57.41 (85.8%), `20/9/3/1`.
  The difference changed sign between passes.

At NB 1536, CUPTI showed a **longer** median kernel duration (217 to
238 microseconds) but more overlapping kernels (1.38 to 1.94 on average).
This is why selection should optimize taskpool throughput, not kernel
duration or the first heuristic suggestion.

## Replay with this target

On the same H100 with stock PaRSEC `afd2464ad`, delegation enabled and
NB 1536, the classic baseline took 1.2614 s (45.97 TFLOP/s, 68.7% of peak).
The two leading plans took 1.0181 s and 1.0169 s (56.95 and 57.02 TFLOP/s,
85.1% and 85.2% of peak). These are medians of five warm calls. To repeat
the comparison with the same heuristic list:

```sh
for candidate in 0 6 8; do
    DPLASMA_LT_CANDIDATE=$candidate ./tests/testing_dgemm_lt \
        -g 1 -c 13 -N 30720 -t 1536 --nruns=5
done
```

## Where to resume

The benchmark sets two private NN SUMMA fields before enqueue. One selects
a read-only launch plan, the other controls the final host writeback. They
are independent: the baseline can keep C resident without using cuBLASLt.
Normal taskpools leave both fields at their defaults.

Move plan selection and lifetime into the wrapper when its interface settles.
Keep classic cuBLAS as a fallback. A persistent choice must be revalidated
for the GPU, CUDA/cuBLASLt version, stream count, types, transpose flags,
dimensions, leading dimensions, alignment and workspace budget. Do not
cache heuristic positions or assume the printed subset of attributes fully
describes every algorithm. Handle edge tiles, concurrent taskpools and
per-stream workspace before extending this beyond the single-GPU experiment.
