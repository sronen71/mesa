// Playback of the simple reversible part of a MESA midpoint evaluation.
// Match the multiplication and summation order in net_derivs.f90. Compile
// without fast math or implicit FMA contraction. The two explicit FMAs
// retain the fraction lost to rounding of the leading products.
#ifdef __CUDACC_RTC__
#define INLINE __device__ __forceinline__
#else
#include <cmath>
#include <algorithm>
#define INLINE inline
#endif

constexpr double eps = 0x1p-52, floor_val = 0x1p-1022;

struct Pair {
    double flux, tail, weight;
};

INLINE Pair evaluate(const int *idx, const double *y, const double *rates) {
    const double k = rates[0], r = rates[1];
    if (k == 0. && r == 0.) return {0.,0.,0.};
    const double a = y[idx[0]] * y[idx[1]];
    const double b = idx[3] >= 0 ? y[idx[2]] * y[idx[3]] : y[idx[2]];
    const double fwd = a * k, rev = b * r;
    const double x = fwd - rev, z = x - fwd;
    const double tail = ((fwd - (x - z)) + (-rev - z))
                        + (fma(a,k,-fwd) - fma(b,r,-rev));
    return {x,tail,eps*eps*(fabs(fwd)+fabs(rev))+floor_val};
}

INLINE void add(double &hi, double &lo, double &error, const Pair p, double sign) {
    const double x = sign*p.flux, t = sign*p.tail;
    const double s = hi+x, r = s-hi;
    const double low = (hi-(s-r))+(x-r);
    error = error+p.weight+eps*(fabs(low)+fabs(lo)+fabs(t))+eps*eps*fabs(s);
    lo = lo+(low+t);
    hi = s;
}

#ifdef __CUDACC_RTC__
extern "C" __global__ void gather(int n, int m, const int *ids, const int *ptr,
                                   const int *edges, const double *inputs, double *outputs) {
    extern __shared__ Pair buf[];
    const int b = blockIdx.x;
    const double *y = inputs+b*(n+2*m);
    for (int i=threadIdx.x; i<m; i+=blockDim.x)
        buf[i] = evaluate(ids+4*i, y, y+n+2*i);
    __syncthreads();
    double *o = outputs + b*(3*n);
    for (int j=threadIdx.x; j<n; j+=blockDim.x) {
        double hi=0.,lo=0.,err=0.;
        for (int k=ptr[j];k<ptr[j+1];k++) {
            const int i=edges[k];
            const Pair p=buf[abs(i)-1];
            if (p.weight!=0.) add(hi,lo,err,p,i>0 ? 1. : -1.);
        }
        o[j]=hi;
        o[n+j]=lo;
        o[2*n+j]=err;
    }
}
#else
extern "C" void scatter(int count,int n,int m,const int *ids,const double *inputs,double *outputs) {
    #pragma omp parallel for
    for (int b=0;b<count;b++) {
        const double *y=inputs+b*(n+2*m);
        double *o=outputs+b*3*n;
        std::fill(o,o+3*n,0.);
        for (int i=0;i<m;i++) {
            auto p=evaluate(ids+4*i,y,y+n+2*i);
            if(p.weight == 0.) continue;
            for(int k=0;k<4;k++){
                int j=ids[4*i+k];
                if(j>=0) add(o[j],o[n+j],o[2*n+j],p,k<2?-1.:1.);
            }
        }
    }
}

extern "C" void dgetrf_(const int*, const int*, double*, const int*, int*, int*);
extern "C" int shifts(int count,int n,const double *raw,double *out) {
    int bad=0;
    #pragma omp parallel reduction(+:bad)
    {
        double *a = new double[n*n];
        int *p = new int[n];
        #pragma omp for
        for(int b=0;b<count;b++) {
            int info=0;
            const double *src=raw+(size_t)b*(1+n*n+n);
            double *x=out+b*n;
            for(int i=0;i<n*n;i++) a[i]=-src[0]*src[1+i];
            for(int i=0;i<n;i++) {
                a[i*(n+1)] += 1.;
                x[i]=src[1+n*n+i];
            }
            dgetrf_(&n,&n,a,&n,p,&info);
            if(info){bad++;continue;}
            // Same pivot, forward and backward substitutions as my_getrs1.
            for(int i=0;i<n;i++) std::swap(x[i],x[p[i]-1]);
            for(int k=0;k<n;k++) {
                const double v=x[k];
                if(v==0.) continue;
                #pragma omp simd
                for(int i=k+1;i<n;i++) x[i]-=v*a[i+k*n];
            }
            for(int k=n-1;k>=0;k--) {
                if(x[k]==0.) continue;
                const double v=(x[k]/=a[k+n*k]);
                #pragma omp simd
                for(int i=0;i<k;i++) x[i]-=v*a[i+k*n];
            }
        }
        delete[] p;
        delete[] a;
    }
    return bad;
}
#endif

#ifdef __CUDACC_RTC__
extern "C" __global__ void form(int n, const double *inputs, double *a, double *b){
    int k=blockIdx.x;
    const double *v=inputs+k*(1+n*n+n);
    for(int i=threadIdx.x;i<n*n;i+=blockDim.x)
        a[k*n*n+i]=-v[0]*v[1+i]+(i%(n+1)==0 ? 1. : 0.);
    for(int i=threadIdx.x;i<n;i+=blockDim.x)
        b[k*n+i]=v[1+n*n+i];
}
#endif
