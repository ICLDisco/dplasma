DPLASMA_ is the leading implementation of a dense linear algebra package
for distributed, accelerated, heterogeneous systems. It is designed to 
deliver sustained performance for distributed systems where each node featuring
multiple sockets of multicore processors, and if available, accelerators like
GPUs or Intel Xeon Phi. DPLASMA achieves this objective through the state of
the art PaRSEC_ runtime, porting the Parallel Linear Algebra Software for
Multicore Architectures (PLASMA) algorithms to the distributed memory realm.

.. _DPLASMA: https://github.com/icldisco/dplasma
.. _PaRSEC: https://github.com/icldisco/parsec

.. contents:: Table of Contents


Features
========

DPLASMA’s feature set includes:

* Linear systems of equations (Cholesky, LU [inc. pivoting, PP], LDL [prototype]).
* Least squares (QR & LQ).
* Symmetric eigenvalue problem (Reduction to Band [prototype]).
* Level 3 Tile BLAS (GEMM, TRSM, TRMM, HEMM/SYMM, HERK/SYRK, HER2K/SYR2k.
* Covers double real, double complex, single real, and single complex (D, Z, S, C) precisions.
* Provides ScaLAPACK-compatible interface for matrices in F77 column-major layout
* Supports: Linux, Windows, Mac OS X, UN*X (depends on MPI, hwloc)


History
=======

DPLASMA started as the distributed version of ICL PLASMA linear algebra package
implemented on top of the PaRSEC_ runtime, a generic framework for architecture
aware scheduling and management of micro-tasks on distributed many-core heterogeneous
architectures. For a long period, the DPLASMA library was packaged as part of the PaRSEC
project. DPLASMA is now an independent project and uses PaRSEC as a dependency.


Installation
============

Please read the INSTALL.rst_ file for the software dependencies and the installation
instructions. In addition, the `PaRSEC wiki`_ might contain additional information.

.. _INSTALL.rst: https://github.com/ICLDisco/dplasma/blob/master/INSTALL.rst
.. _`PaRSEC wiki`: https://github.com/icldisco/parsec/wiki


Registering matrices for accelerators
=====================================

Register each allocation once, **after its first parallel fill** and before
the first PTG or DTD taskpool that needs it on an accelerator. Pinning
untouched pages can place them all on the registering thread's NUMA node.
Use the allocation size including padding. For example, for a double
precision block-cyclic matrix ``matrix`` in tile storage::

    const size_t bytes = (size_t)matrix.super.nb_local_tiles * matrix.super.bsiz *
                         parsec_datadist_getsizeoftype(matrix.super.mtype);
    matrix.mat = (0 == bytes) ? NULL : parsec_data_allocate(bytes);
    dplasma_dplrnt(parsec, 0, &matrix.super, 3872);
    int rc = parsec_data_collection_register_memory(&matrix.super.super,
                                                    bytes, PARSEC_DEVICES_ALL);

Keep the base address ``NULL`` on ranks with no local storage so that
unregistration is a no-op. Check the return code. PaRSEC can exclude a GPU
from a taskpool if the matrix is not registered on that device. Submatrices
and DPLASMA's datatype wrappers share the original registration; do not
register them separately.

After destroying the last taskpool that uses the matrix, and before freeing
its storage, call::

    rc = parsec_data_collection_unregister_memory(&matrix.super.super,
                                                  PARSEC_DEVICES_ALL);

Check for success before freeing the storage. ``PARSEC_ERR_BUSY`` means
the registration is still in use; waiting for the tasks alone is not enough.
See ``examples/dqr_driver.c`` for the complete sequence.


Parallel LAPACK copies
======================

For a copy between local host arrays in LAPACK layout, synchronous
``dplasma_*lacpy`` can split the data into disjoint regions, each on a
PaRSEC worker. A full, contiguous copy gives each region one ``memmove``.
Padded and triangular copies give each region interleaved blocks of
columns. Set the process default
with ``--mca dplasma_lacpy_regions 8`` or ``PARSEC_MCA_dplasma_lacpy_regions=8``.
Override it for one call in any precision with ``dplasma_*lacpy_ex``::

    dplasma_args_t args = DPLASMA_ARGS_INITIALIZER;
    args.flags = DPLASMA_LACPY_REGIONS;
    args.lacpy.regions = 8;
    int rc = dplasma_dlacpy_ex(context, dplasmaUpperLower, source, dest, &args);

The original API, a null argument pointer, and an unset flag all inherit
the process default. An explicitly selected zero overrides it.

* ``-1``: force the tile taskpool (requires matching tile grids).
* ``0`` (default): use one copy below 4 MiB for contiguous copies, or below
  1 MiB of copied data for padded and triangular ones. Otherwise allow one
  region per sixteenth of that size, up to the number of PaRSEC workers.
* ``1``: use a single ``memmove``, or one LAPACKE call for padded and
  triangular copies.
* Larger values request that many regions, capped by the worker count.

Values below ``-1`` return ``-5`` when the option applies. Overlap takes
precedence over forced tiles: overlapping compact copies use one
``memmove``; overlapping strided or triangular views copy through a
snapshot, in regions as above. Views of one array whose row ranges are
disjoint do not overlap. Requests with less than 64 bytes per region also
use one ``memmove``.

The option is ignored for tiled or mixed storage, distributed matrices,
contexts with more than one rank, GPU-bound data and non-idle contexts. The asynchronous ``*_New`` API
always returns a taskpool. Registration alone does not select the GPU:
a tile in the requested region must have a preferred GPU or GPU owner.
For local GPU execution, ``dplasma_map2_copy_New`` uses a write-only
packed output for complete overwrites. Diagonal tiles of a triangular
copy and physical tiles extending past the view retain read/write access.
Ordinary host tile tasks bind the destination directly. Distributed copies
keep the same forwarding graph on every rank.

Measuring copy performance
--------------------------

Build the ``benchmark_dlacpy`` target with double precision enabled.
For example, with a nominal single-socket bandwidth of 307.2 GB/s::

    for size in 512 1024 2048 4096 8192 10000 20000; do
        DPLASMA_PEAK_GBS=307.2 ./tests/benchmark_dlacpy \
            -N "$size" -t 200 -c 16 -g 1 --nruns 9
    done

Run on one rank. ``--LDA`` pads the arrays, ``DPLASMA_BENCH_UPLO=U`` or
``L`` copies a triangle, and ``DPLASMA_BENCH_HALVES=1`` copies the top half
of one array into its bottom half. Each size compares ``memmove`` (compact
full copies only), LAPACKE, the unmodified API (``default``), forced tiles, automatic, serial
and powers of two up to the worker count, including that count. Each method
has two warmups. The median includes taskpool creation, synchronization and
any transfers. First touch, registration, clearing the destination before
each call and bytewise verification afterwards are outside the timer.

CSV output reports milliseconds, effective GB/s (one read plus one write),
percentage of the supplied peak (blank if omitted), speedup over ``memmove``
and GPU tasks across timed calls. Use a bandwidth appropriate for the
memory placement, not a floating-point peak. Cache-resident copies can
exceed a DRAM reference. ``DPLASMA_BENCH_DEFAULT_ONLY=1`` stops after the
default API. ``DPLASMA_BENCH_GPU=1`` also sets a GPU preference on the
destination and requires actual GPU work. It does not preload either
matrix: the benchmark starts and ends with host-readable data.


Links
=====

When referencing DPLASMA in a publication please use the following reference:
`[10.1109/IPDPS.2011.299]`_: Flexible Development of Dense Linear Algebra Algorithms on Massively Parallel Architectures with DPLASMA [bibtex_].

.. _[10.1109/IPDPS.2011.299]: http://www.icl.utk.edu/node/617
.. _bibtex: http://www.icl.utk.edu/publications/export/bibtex/617
 
If you are interested in this project and want to join the users community, our
mailman will be happy to accept you on the project user (moderated) mailing list
at dplasma-users@icl.utk.edu.

Happy hacking,
  The PaRSEC team.

