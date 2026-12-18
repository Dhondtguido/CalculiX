#include "cblas.h"
#include "lapacke.h"
typedef void (*dtrsm_t)(CBLAS_ORDER, CBLAS_SIDE, CBLAS_UPLO,
                       CBLAS_TRANSPOSE, CBLAS_DIAG, blasint, blasint,
                       double, const double *, blasint, double *, blasint);
typedef void (*strsm_t)(CBLAS_ORDER, CBLAS_SIDE, CBLAS_UPLO,
                       CBLAS_TRANSPOSE, CBLAS_DIAG, blasint, blasint,
                       float, const float *, blasint, float *, blasint);
_Static_assert(__builtin_types_compatible_p(__typeof__(&cblas_dtrsm), dtrsm_t),
               "Incorrect CBLAS DTRSM declaration");
_Static_assert(__builtin_types_compatible_p(__typeof__(&cblas_strsm), strsm_t),
               "Incorrect CBLAS STRSM declaration");
int main(void) { return 0; }
