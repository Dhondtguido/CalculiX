/* Independent ILP64 runtime ABI checks for the exact UCRT64 archives.
 * Keep these tests separate from the CalculiX numerical smoke test. */
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <pastix.h>
#include <spm.h>
#include <scotch.h>
#include <openblas64/cblas.h>
#include <openblas64/lapacke.h>
#include <arpack_64/arpack.h>

_Static_assert(sizeof(pastix_int_t) == 8, "PaStiX header is not ILP64");
_Static_assert(sizeof(spm_int_t) == 8, "SPM header is not ILP64");
_Static_assert(sizeof(SCOTCH_Num) == 8, "SCOTCH header is not ILP64");
_Static_assert(sizeof(blasint) == 8, "CBLAS header is not ILP64");
_Static_assert(sizeof(lapack_int) == 8, "LAPACKE header is not ILP64");
_Static_assert(sizeof(a_int) == 8, "ARPACK header is not ILP64");

#define REQUIRE(cond) do { if (!(cond)) { \
    fprintf(stderr, "ABI check failed: %s\n", #cond); return 1; \
} } while (0)

int main(void)
{
    setvbuf(stdout, NULL, _IONBF, 0);
    const char *config = openblas_get_config();
    printf("OpenBLAS config: %s\n", config);
    REQUIRE(strstr(config, "USE64BITINT") != NULL);
    double v[2] = {1., 2.};
    cblas_dscal(2, 2., v, 1);
    REQUIRE(v[0] == 2. && v[1] == 4.);
    /* PaStiX's failing path used a transposed, lower triangular solve.
     * Exercise both precisions on the same static OpenBLAS64 archive. */
    const float sa[4] = {2.f, 3.f, 0.f, 4.f};
    float sb[2] = {8.f, 8.f};
    cblas_strsm(CblasColMajor, CblasLeft, CblasLower, CblasTrans,
                CblasNonUnit, 2, 1, 1.f, sa, 2, sb, 2);
    REQUIRE(fabsf(sb[0]-1.f) < 1e-6f && fabsf(sb[1]-2.f) < 1e-6f);
    puts("PASS: OpenBLAS64 single-precision STRSM");
    const double da[4] = {2., 3., 0., 4.};
    double db[2] = {8., 8.};
    cblas_dtrsm(CblasColMajor, CblasLeft, CblasLower, CblasTrans,
                CblasNonUnit, 2, 1, 1., da, 2, db, 2);
    REQUIRE(fabs(db[0]-1.) < 1e-12 && fabs(db[1]-2.) < 1e-12);
    puts("PASS: OpenBLAS64 double-precision DTRSM");

    /* Test LAPACKE output integer width, not just small scalar arguments. */
    double a[4] = {2., 0., 0., 4.}, b[2] = {2., 8.};
    lapack_int piv[3] = {INT64_C(0x1234567800000000),
                         INT64_C(0x1234567800000000),
                         INT64_C(0x1234567800000000)};
    REQUIRE(LAPACKE_dgesv(LAPACK_COL_MAJOR, 2, 1, a, 2, piv, b, 2) == 0);
    REQUIRE(piv[0] == 1 && piv[1] == 2 && piv[2] == INT64_C(0x1234567800000000));
    REQUIRE(fabs(b[0]-1.) < 1e-12 && fabs(b[1]-2.) < 1e-12);
    puts("PASS: OpenBLAS64 / CBLAS / LAPACKE runtime ABI");

    /* LARNV writes four lapack_int seed elements in place. Guard both
     * ends of the array and compare reproducible output and updated seeds. */
    const lapack_int guard = INT64_C(0x123456789abcdef);
    lapack_int seed[6] = {guard, 26, 67, 52, 197, guard};
    lapack_int seed2[4] = {26, 67, 52, 197};
    double random1[16], random2[16];
    REQUIRE(LAPACKE_dlarnv_work(3, seed + 1, 16, random1) == 0);
    REQUIRE(LAPACKE_dlarnv_work(3, seed2, 16, random2) == 0);
    REQUIRE(seed[0] == guard && seed[5] == guard);
    int changed = 0;
    const lapack_int original[4] = {26, 67, 52, 197};
    for (int k = 0; k < 4; ++k) {
        REQUIRE(seed[k+1] == seed2[k]);
        REQUIRE(seed[k+1] >= 0 && seed[k+1] <= 4095);
        if (seed[k+1] != original[k]) changed = 1;
    }
    REQUIRE(changed && (seed[4] % 2 == 1));
    for (int k = 0; k < 16; ++k)
        REQUIRE(isfinite(random1[k]) && random1[k] == random2[k]);
    puts("PASS: LAPACKE64 LARNV seed update and memory guards");

    /* Solve the symmetric eigenproblem diag(1,2,3,4) using reverse
     * communication. Request its largest eigenvalue, which is exactly 4. */
    a_int ido = 0, info = 1;
    a_int iparam[11] = {0}, ipntr[14] = {0};
    double resid[4] = {1., 1., 1., 1.};
    double vec[16] = {0}, workd[12] = {0}, workl[48] = {0};
    double eigenvalue[1] = {0}, z[4] = {0};
    a_int select[4] = {0};
    iparam[0] = 1;    /* exact shifts */
    iparam[2] = 100;  /* maximum iterations */
    iparam[6] = 1;    /* standard eigenproblem */
    int finished = 0;
    for (int iter = 0; iter < 1000; ++iter) {
        dsaupd_c(&ido, "I", 4, "LM", 1, 1e-12, resid, 4, vec, 4,
                 iparam, ipntr, workd, workl, 48, &info);
        printf("ARPACK dsaupd: ido=%lld info=%lld\n",
               (long long)ido, (long long)info);
        REQUIRE(info >= 0);
        if (ido == 99) { finished = 1; break; }
        REQUIRE(ido == -1 || ido == 1 || ido == 2);
        REQUIRE(ipntr[0] >= 1 && ipntr[0] <= 9);
        REQUIRE(ipntr[1] >= 1 && ipntr[1] <= 9);
        double *x = workd + ipntr[0] - 1;
        double *y = workd + ipntr[1] - 1;
        for (int k = 0; k < 4; ++k)
            y[k] = (ido == 2 ? 1. : (double)(k+1)) * x[k];
    }
    REQUIRE(finished && info == 0 && iparam[4] >= 1);
    dseupd_c(1, "A", select, eigenvalue, z, 4, 0., "I", 4, "LM",
             1, 1e-12, resid, 4, vec, 4, iparam, ipntr,
             workd, workl, 48, &info);
    printf("ARPACK eigenvalue=%.16g info=%lld\n", eigenvalue[0], (long long)info);
    REQUIRE(info == 0 && fabs(eigenvalue[0]-4.) < 1e-10);
    double norm = 0., residual = 0.;
    for (int k = 0; k < 4; ++k) {
        norm += z[k]*z[k];
        double r = ((double)(k+1)-eigenvalue[0])*z[k];
        residual += r*r;
    }
    REQUIRE(fabs(norm-1.) < 1e-10 && sqrt(residual) < 1e-10);
    puts("PASS: ARPACK64 eigenvalue and eigenvector");

    REQUIRE(SCOTCH_numSizeof() == 8);
    SCOTCH_Graph graph;
    SCOTCH_Strat strategy;
    SCOTCH_Num offsets[5] = {0, 2, 4, 6, 8};
    SCOTCH_Num edges[8] = {1, 3, 0, 2, 1, 3, 0, 2};
    SCOTCH_Num perm[4] = {-1,-1,-1,-1}, inverse[4] = {-1,-1,-1,-1};
    REQUIRE(SCOTCH_graphInit(&graph) == 0);
    REQUIRE(SCOTCH_graphBuild(&graph, 0, 4, offsets, NULL, NULL, NULL,
                              8, edges, NULL) == 0);
    REQUIRE(SCOTCH_graphCheck(&graph) == 0);
    REQUIRE(SCOTCH_stratInit(&strategy) == 0);
    REQUIRE(SCOTCH_graphOrder(&graph, &strategy, perm, inverse,
                              NULL, NULL, NULL) == 0);
    for (int i = 0; i < 4; ++i) {
        REQUIRE(perm[i] >= 0 && perm[i] < 4);
        REQUIRE(inverse[perm[i]] == i);
    }
    SCOTCH_stratExit(&strategy);
    SCOTCH_graphExit(&graph);
    puts("PASS: SCOTCH64 runtime ABI and ordering");
    return 0;
}
