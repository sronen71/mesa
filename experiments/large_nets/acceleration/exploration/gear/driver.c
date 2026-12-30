/* CVODE BDF with analytic MESA callbacks and the same LP64 LAPACK as the
 * one-zone comparison. One context per independent integration. */
#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sunmatrix/sunmatrix_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <math.h>
#include <string.h>

_Static_assert(sizeof(sunrealtype)==sizeof(double), "double precision required");
typedef void (*evaluate)(double *, double *, double *, int *);
typedef struct {evaluate rhs, jac;} callbacks;
extern void dgetrf_(int *,int *,double *,int *,int *,int *);
extern void dgetrs_(char *,int *,int *,double *,int *,int *,double *,int *,int *,size_t);

static int factor(SUNLinearSolver solver, SUNMatrix A) {
    SUNLinearSolverContent_Dense c = solver->content;
    int n = (int)c->N, piv[n], info;
    dgetrf_(&n,&n,SUNDenseMatrix_Data(A),&n,piv,&info);
    c->last_flag = info;
    if(info) return info>0 ? SUNLS_LUFACT_FAIL : SUN_ERR_EXT_FAIL;
    for(int i=0;i<n;i++) c->pivots[i] = piv[i];
    return 0;
}

static int solve(SUNLinearSolver solver, SUNMatrix A, N_Vector x, N_Vector b, sunrealtype tol) {
    (void)tol;
    SUNLinearSolverContent_Dense c = solver->content;
    int n = (int)c->N, piv[n], one=1, info;
    for(int i=0;i<n;i++) piv[i]=(int)c->pivots[i];
    if(x!=b) N_VScale(1,b,x);
    dgetrs_("N",&n,&one,SUNDenseMatrix_Data(A),&n,piv,NV_DATA_S(x),&n,&info,1);
    c->last_flag=info;
    return info==0 ? 0 : SUN_ERR_EXT_FAIL;
}

static int rhs(double t,N_Vector y,N_Vector dy,void *user) {
    int err=0;
    ((callbacks*)user)->rhs(&t,NV_DATA_S(y),NV_DATA_S(dy),&err);
    return err!=0;
}

static int jac(double t,N_Vector y,N_Vector fy,SUNMatrix J,void *user,N_Vector a,N_Vector b,N_Vector c) {
    (void)fy; (void)a; (void)b; (void)c;
    int err=0;
    ((callbacks*)user)->jac(&t,NV_DATA_S(y),SUNDenseMatrix_Data(J),&err);
    return err!=0;
}

void run_gear_(int *n,double *x,double *dt,double *eps,double *scale,int *limit,
               evaluate f,evaluate j,int *variant,int *steps,int *reductions,int *lu,double *h0,int *error) {
    SUNContext ctx=NULL;
    N_Vector y=NULL,positive=NULL;
    SUNMatrix A=NULL;
    SUNLinearSolver ls=NULL;
    void *cv=NULL;
    callbacks cb={f,j};
    long nst=0,nrej=0,nlin=0;
    double end=0;
    *error=-1;
    *steps=*reductions=*lu=0;
    *h0=0;
    if(SUNContext_Create(SUN_COMM_NULL,&ctx)<0) return;
    if(!(y=N_VMake_Serial(*n,x,ctx))) goto done;
    if(!(A=SUNDenseMatrix(*n,*n,ctx))) goto done;
    if(!(ls=SUNLinSol_Dense(y,A,ctx))) goto done;
    ls->ops->setup=factor;
    ls->ops->solve=solve;
    if(!(cv=CVodeCreate(CV_BDF,ctx))) goto done;
    if(CVodeInit(cv,rhs,0,y)<0 || CVodeSetUserData(cv,&cb)<0 ||
       CVodeSStolerances(cv,*eps,(*scale)*(*eps))<0 ||
       CVodeSetLinearSolver(cv,ls,A)<0 || CVodeSetJacFn(cv,jac)<0 ||
       CVodeSetMaxNumSteps(cv,*limit)<0 || CVodeSetStopTime(cv,*dt)<0) goto done;
    if((*variant)&2) {
        if(!(positive=N_VClone(y))) goto done;
        N_VConst(1., positive);
        if(CVodeSetConstraints(cv,positive)<0) goto done;
    }
    *error=CVode(cv,*dt,y,&end,CV_NORMAL);
    if(*error>=0) *error=end==*dt ? 0 : -1;
    CVodeGetNumSteps(cv,&nst);
    CVodeGetNumErrTestFails(cv,&nrej);
    CVodeGetNumLinSolvSetups(cv,&nlin);
    CVodeGetActualInitStep(cv,h0);
    *steps=(int)nst;
    *reductions=(int)nrej;
    *lu=(int)nlin;
done:
    if(cv) CVodeFree(&cv);
    if(ls) SUNLinSolFree(ls);
    if(A) SUNMatDestroy(A);
    if(positive) N_VDestroy(positive);
    if(y) N_VDestroy(y);
    SUNContext_Free(&ctx);
}
