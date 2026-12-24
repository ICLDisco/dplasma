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

For a full, contiguous copy between two local host arrays in LAPACK layout,
synchronous ``dplasma_*lacpy`` can split the data into disjoint regions.
Each region is one ``memmove`` on a PaRSEC worker. Set the number of regions
with ``--mca dplasma_lacpy_regions 8`` or ``PARSEC_MCA_dplasma_lacpy_regions=8``.

* ``0`` (default): use one copy below 16 MiB. Otherwise allow one region
  per MiB, up to the number of PaRSEC workers.
* ``1``: use a single ``memmove``.
* Larger values request that many regions, capped by the worker count.

Overlapping ranges and requests with less than 64 bytes per region always
use a single ``memmove``. This setting does not affect padded or triangular
copies, GPU-bound operands, distributed copies, or the asynchronous API.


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

