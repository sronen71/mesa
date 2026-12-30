/* Functional test for column order, pivoting, callbacks and the end time.
 * All performance data use MESA, never this linear test. */
#include <math.h>
#include <stdio.h>
typedef void (*evaluate)(double *,double *,double *,int *);
extern void run_gear_(int *,double *,double *,double *,double *,int *,evaluate,evaluate,
                      int *,int *,int *,int *,double *,int *);
static void rhs(double *t,double *y,double *out,int *error) {
    (void)t;
    out[0]=-1000.*y[0]+y[1];
    out[1]=-out[0];
    *error=0;
}
static void jac(double *t,double *y,double *out,int *error) {
    (void)t; (void)y;
    out[0]=-1000.; out[1]=1000.; out[2]=1.; out[3]=-1.;
    *error=0;
}
int main(void) {
    for(int variant=0;variant<=3;variant+=3) {
        int n=2, limit=2000, steps, failures, lu, status;
        double y[2]={.75,.25}, dt=.1, eps=1.e-10, floor=1.e-5, h0;
        run_gear_(&n,y,&dt,&eps,&floor,&limit,rhs,jac,&variant,&steps,&failures,&lu,&h0,&status);
        double exact=1./1001.+(.75-1./1001.)*exp(-1001.*dt);
        if(status!=0 || !(fabs(y[0]-exact)<eps && fabs(y[1]+y[0]-1.)<eps && lu>0 && h0>0.))
            return 1;
        printf("BDF callback check %d passed after %d steps\n",variant,steps);
    }
    return 0;
}
