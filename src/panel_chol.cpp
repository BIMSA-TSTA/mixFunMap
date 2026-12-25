#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <R_ext/Lapack.h>
#include <algorithm>
#include <vector>
#include <cstring>
#include <cstdlib>

#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && !defined(__FAST_MATH__) && !defined(__FMA__)
#include <immintrin.h>
namespace {
constexpr int panel = 64;
#if defined(__GNUC__)
__attribute__((target("avx2"),optimize("O3","fp-contract=off")))
#endif
static void update(double* a, int n, int first, int start, double* pack) {
    const int k = first;
    for (int i = first; i < start; i += 8) {
        for (int l = 0; l < k; ++l) {
            double *row = pack + 8*l;
            for (int r = 0; r < 8; ++r) row[r] = a[(i+r)*n+l];
        }
        int j = start;
        for (; j+3 < n; j += 4) {
            __m256d lo[4], hi[4];
            for (int c=0; c<4; ++c) lo[c] = hi[c] = _mm256_setzero_pd();
            for (int l=0; l<k; ++l) {
                const __m256d x = _mm256_loadu_pd(pack+8*l);
                const __m256d y = _mm256_loadu_pd(pack+8*l+4);
                for (int c=0; c<4; ++c) {
                    const __m256d b = _mm256_broadcast_sd(a+(j+c)*n+l);
                    lo[c] = _mm256_add_pd(lo[c],_mm256_mul_pd(x,b));
                    hi[c] = _mm256_add_pd(hi[c],_mm256_mul_pd(y,b));
                }
            }
            for (int c=0; c<4; ++c) {
                double* col = a+(j+c)*n+i;
                _mm256_storeu_pd(col,_mm256_sub_pd(_mm256_loadu_pd(col),lo[c]));
                _mm256_storeu_pd(col+4,_mm256_sub_pd(_mm256_loadu_pd(col+4),hi[c]));
            }
        }
        for (; j<n; ++j) {
            __m256d lo=_mm256_setzero_pd(),hi=_mm256_setzero_pd();
            for (int l=0; l<k; ++l) {
                const __m256d b = _mm256_broadcast_sd(a+j*n+l);
                lo = _mm256_add_pd(lo,_mm256_mul_pd(_mm256_loadu_pd(pack+8*l),b));
                hi = _mm256_add_pd(hi,_mm256_mul_pd(_mm256_loadu_pd(pack+8*l+4),b));
            }
            double* col = a+j*n+i;
            _mm256_storeu_pd(col,_mm256_sub_pd(_mm256_loadu_pd(col),lo));
            _mm256_storeu_pd(col+4,_mm256_sub_pd(_mm256_loadu_pd(col+4),hi));
        }
    }
}
static int factor(double* a, int n) {
    const double one=1., minus=-1.;
    std::vector<double> pack(8*n);
    for(int first=0; first<n; first+=panel) {
        int len=std::min(panel,n-first),start=first+len,rest=n-start;
        int info=0;
        double* diagonal=a+first*n+first;
        if(first) F77_CALL(dsyrk)("U","T",&len,&first,&minus,a+first*n,&n,
                                    &one,diagonal,&n FCONE FCONE);
        F77_CALL(dpotrf)("U",&len,diagonal,&n,&info FCONE);
        if(info) return first+info;
        if(rest) {
            if(first) update(a,n,first,start,pack.data());
            F77_CALL(dtrsm)("L","U","T","N",&len,&rest,&one,diagonal,&n,
                            a+start*n+first,&n FCONE FCONE FCONE FCONE);
        }
    }
    return 0;
}
static bool compatible() {
    if(!__builtin_cpu_supports("avx2")) return false;
    for(int n : {199, 320}) {
        std::vector<double> a(n*n);
        for(int j=0;j<n;++j) for(int i=0;i<=j;++i)
            a[j*n+i]=(i==j ? n+0.5 : ((i*83+j*41+i*j*11)%213-106)*0.00731);
        std::vector<double> b=a;
        int info=0;
        F77_CALL(dpotrf)("U",&n,a.data(),&n,&info FCONE);
        if(info || factor(b.data(),n)) return false;
        for(int j=0;j<n;++j)
            if(std::memcmp(&a[j*n],&b[j*n],(j+1)*sizeof(double))) return false;
    }
    return true;
}
}
#define MIXFUNMAP_PANEL_AVAILABLE
#endif

bool mixfunmap_panel_chol(double* x, int n, int& info) {
#ifdef MIXFUNMAP_PANEL_AVAILABLE
    if(n < 256 || n > 32000) return false;
    const char* off=std::getenv("MIXFUNMAP_PANEL_CHOL");
    if(off && std::strcmp(off,"0")==0) return false;
    static const bool enabled=compatible();
    if(!enabled) return false;
    info=factor(x,n);
    return true;
#else
    return false;
#endif
}
