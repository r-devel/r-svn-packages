/* Internal workspace for the QT active-set least-squares solver.
   All matrices are column-major. The allocation dimensions n and q remain
   fixed while nw, the number of working constraints, changes. */
#ifndef MGCV_QP_H
#define MGCV_QP_H

typedef struct {
  int n,q,mi,mf,nw,lwork,info;
  const char *lapack;
  /* Q and T are q by q; Rf and PX are n by q, with those leading dimensions.
     Only the first nw rows of T contain working constraints: A_w Q=[0,Tc]. */
  double *Q,*T,*Rf,*PX,*Py,*tau,*work;
  /* Scratch vectors: res has length n; all remaining double vectors length q. */
  double *row,*s,*c,*next,*res,*step,*zstep,*g,*rhs;
  /* I and fixed have length q; ignore and delog have length mi. */
  int *I,*fixed,*ignore,*delog;
} qp_workspace;

#endif
