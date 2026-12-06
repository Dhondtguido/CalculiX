#ifndef CCX_PASTIX_OPENBLAS64_LAPACKE_H
#define CCX_PASTIX_OPENBLAS64_LAPACKE_H
#ifndef LAPACK_ILP64
#define LAPACK_ILP64
#endif
#include <openblas64/lapacke.h>
_Static_assert(sizeof(lapack_int) == 8, "OpenBLAS LAPACKE ABI must be ILP64");
#endif
