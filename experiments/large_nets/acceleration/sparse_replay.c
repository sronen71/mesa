/* Optional SuiteSparse comparison on a saved MESA Jacobian. No stellar
 * executable links these solvers. Input blocks have Fortran storage order. */
#define _POSIX_C_SOURCE 200809L
#include <float.h>
#include <klu.h>
#include <math.h>
#include <umfpack.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double cpu(void) {
    struct timespec now;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &now);
    return now.tv_sec + 1e-9 * now.tv_nsec;
}

/* Walk a block column from top to bottom. Count and then copy exactly
 * nonzero entries. Neighboring rows use their own upper or lower block. */
static int pack(int n, int zones, const double *lower, const double *diag,
                const double *upper, int *p, int *indices, double *values) {
    int count = 0;
    for (int k = 0; k < zones; k++) {
        for (int j = 0; j < n; j++) {
            p[k*n+j] = count;
            for (int r = (k ? k-1 : k); r <= k+1 && r < zones; r++) {
                const double *block = r < k ? upper : (r == k ? diag : lower);
                const double *col = block + ((size_t)r*n + j)*n;
                for (int i = 0; i < n; i++) {
                    if (col[i] == 0) continue;
                    if (indices) {
                        indices[count] = r*n+i;
                        values[count] = col[i];
                    }
                    count++;
                }
            }
        }
    }
    p[zones*n] = count;
    return count;
}

/* UMFPACK refines internally. Give KLU a correction solve if it misses
 * the same backward-error target used by the block solver. */
static int improve(int n, int m, const int *p, const int *indices,
                   const double *a, const double *b, double *x,
                   klu_symbolic *s, klu_numeric *lu, klu_common *c) {
    long double *r = malloc(m*sizeof(*r)), *w = malloc(m*sizeof(*w));
    double *d = malloc(m*sizeof(*d));
    int ok = 0;
    if (!r || !w || !d) goto done;
    for (int i = 0; i < m; ++i) {
        r[i] = b[i];
        w[i] = 1 + fabsl(r[i]);
    }
    for (int col = 0; col < m; ++col) {
        for (int j = p[col]; j < p[col+1]; ++j) {
            long double term = (long double)a[j] * x[col];
            r[indices[j]] -= term;
            w[indices[j]] += fabsl(term);
        }
    }
    int refine = 0;
    for (int i = 0; i < m; ++i) {
        if (fabsl(r[i]) > 128*n*DBL_EPSILON*w[i]) refine = 1;
        d[i] = r[i];
    }
    if (refine) {
        if (!klu_solve(s,lu,m,1,d,c)) goto done;
        for (int i = 0; i < m; ++i) x[i] += d[i];
    }
    ok = 1;
done:
    free(r);
    free(w);
    free(d);
    return ok;
}

/* Times include conversion to CSC and fresh ordering for every trial.
 * Fill counts include both diagonals and the off-block BTF entries. */
int sparse_replay(int solver, int n, int zones, const double *lower,
                  const double *diag, const double *upper, const double *b,
                  double *x, double *stats) {
    int ok = 0;
    if (n <= 0 || zones <= 0 || n > INT32_MAX/3/n/zones) return 1;
    int m = n*zones;
    double t0 = cpu();
    int *p = malloc((m+1)*sizeof(*p));
    if (!p) return 1;
    int nnz = pack(n,zones,lower,diag,upper,p,NULL,NULL);
    int *i = malloc(nnz*sizeof(*i));
    double *a = malloc(nnz*sizeof(*a));
    if (!i || !a) goto done;
    pack(n,zones,lower,diag,upper,p,i,a);
    double start = cpu();
    stats[0] = nnz;
    stats[1] = start - t0;
    if (solver == 0) {
        klu_common c;
        klu_defaults(&c);
        klu_symbolic *s = klu_analyze(m,p,i,&c);
        double ordered = cpu();
        klu_numeric *lu = s ? klu_factor(p,i,a,s,&c) : NULL;
        double factored = cpu();
        if (lu) {
            memcpy(x,b,m*sizeof(*x));
            ok = klu_solve(s,lu,m,1,x,&c) && improve(n,m,p,i,a,b,x,s,lu,&c);
            stats[4] = cpu() - factored;
            stats[5] = (double)lu->lnz + lu->unz + s->nzoff;
            stats[6] = c.mempeak;
            klu_free_numeric(&lu,&c);
        }
        if (s) klu_free_symbolic(&s,&c);
        stats[2] = ordered - start;
        stats[3] = factored - ordered;
    } else {
        void *s = NULL, *lu = NULL;
        double control[UMFPACK_CONTROL], info[UMFPACK_INFO];
        umfpack_di_defaults(control);
        int status = umfpack_di_symbolic(m,m,p,i,a,&s,control,info);
        double ordered = cpu();
        if (status == UMFPACK_OK)
            status = umfpack_di_numeric(p,i,a,s,&lu,control,info);
        double factored = cpu();
        if (status == UMFPACK_OK) {
            stats[5] = info[UMFPACK_LNZ] + info[UMFPACK_UNZ];
            stats[6] = info[UMFPACK_SIZE_OF_UNIT] * info[UMFPACK_PEAK_MEMORY];
            ok = umfpack_di_solve(UMFPACK_A,p,i,a,x,b,lu,control,info) == UMFPACK_OK;
            stats[4] = cpu() - factored;
        }
        umfpack_di_free_numeric(&lu);
        umfpack_di_free_symbolic(&s);
        stats[2] = ordered - start;
        stats[3] = factored - ordered;
    }
done:
    free(p);
    free(a);
    free(i);
    return !ok;
}
