#ifndef CCX_PASTIX_OPENBLAS64_CBLAS_H
#define CCX_PASTIX_OPENBLAS64_CBLAS_H
#include <openblas64/cblas.h>
_Static_assert(sizeof(blasint) == 8, "OpenBLAS CBLAS ABI must be ILP64");
#endif
