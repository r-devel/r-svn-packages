/* Copyright (C) 1991-2026 Simon N. Wood  simon.wood@r-project.org

This program is free software; you can redistribute it and/or
modify it under the terms of the GNU General Public License   
as published by the Free Software Foundation; either version 2
of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.
(www.gnu.org/copyleft/gpl.html)

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA  02111-1307,
USA.*/

/* Penalized constrained least squares by orthogonal transformations.
   Matrices use R/BLAS/LAPACK column-major storage. Working-set changes use
   a QT factorization of the constraints and coupled QR updates of the
   least-squares problem; no normal-equation matrix is formed. */

#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <string.h>
#include "mgcv.h"
#include "general.h"
#include "qp.h"

enum { QP_OK, QP_LAPACK, QP_RANK, QP_FIXED_DEPENDENT, QP_DEPENDENT,
       QP_BAD_ACTIVE, QP_INFEASIBLE, QP_MAXIT, QP_WORKSPACE };

static void qp_alloc(qp_workspace *w,int n,int q,int mi,int mf)
/* Allocate fixed-size column-major factors and reusable scratch arrays.
   n is the augmented observation count, q the coefficient count, mi the
   inequality count and mf the fixed-equality count. Every pointer starts
   null so the matching cleanup also handles an unused LAPACK workspace. */
{
  memset(w,0,sizeof(*w));w->n=n;w->q=q;w->mi=mi;w->mf=mf;
  w->Q=CALLOC((size_t)q*q,sizeof(double));w->T=CALLOC((size_t)q*q,sizeof(double));
  w->Rf=CALLOC((size_t)n*q,sizeof(double));w->PX=CALLOC((size_t)n*q,sizeof(double));
  w->Py=CALLOC((size_t)n,sizeof(double));w->tau=CALLOC((size_t)q,sizeof(double));
  w->row=CALLOC((size_t)q,sizeof(double));w->s=CALLOC((size_t)q,sizeof(double));
  w->c=CALLOC((size_t)q,sizeof(double));w->next=CALLOC((size_t)q,sizeof(double));
  w->res=CALLOC((size_t)n,sizeof(double));w->step=CALLOC((size_t)q,sizeof(double));
  w->zstep=CALLOC((size_t)q,sizeof(double));w->g=CALLOC((size_t)q,sizeof(double));
  w->rhs=CALLOC((size_t)q,sizeof(double));w->I=CALLOC((size_t)q,sizeof(int));
  w->fixed=CALLOC((size_t)q,sizeof(int));w->ignore=CALLOC((size_t)mi,sizeof(int));
  w->delog=CALLOC((size_t)mi,sizeof(int));
}

static void qp_free(qp_workspace *w)
/* Release the solver-owned buffers, including partially used LAPACK
   workspace. Caller-owned design, response, constraint and parameter arrays
   are never freed here. Every pointer is initialized before numerical work. */
{ FREE(w->Q);FREE(w->T);FREE(w->Rf);FREE(w->PX);FREE(w->Py);
  FREE(w->tau);FREE(w->work);FREE(w->row);FREE(w->s);FREE(w->c);
  FREE(w->next);FREE(w->res);FREE(w->step);FREE(w->zstep);
  FREE(w->g);FREE(w->rhs);FREE(w->I);FREE(w->fixed);
  FREE(w->ignore);FREE(w->delog);
}

static int qp_work(qp_workspace *w,double requested)
/* Grow the reusable LAPACK workspace after a workspace query. Sizes are
   returned by LAPACK as doubles but must fit its integer lwork argument.
   Allocation uses the package's portable CALLOC/FREE interface. */
{ int needed;
  if (!isfinite(requested) || requested<1 || requested>INT_MAX) return QP_WORKSPACE;
  needed=(int)ceil(requested);
  if (needed>w->lwork) {
    FREE(w->work);
    w->work=(double *)CALLOC((size_t)needed,sizeof(double));
    w->lwork=needed;
  }
  return QP_OK;
}

static int qp_qr(qp_workspace *w,double *A,int r,int c)
/* Unpivoted QR of the r by c array A, leading dimension r. On return its
   upper triangle is R and its lower triangle and w->tau hold reflectors.
   Keeping the column order is essential: the leading columns correspond
   to free search directions in the QT basis. Return a status instead of
   raising an error so that the enclosing solver can release its buffers. */
{ int query=-1,status;
  double size;
  w->lapack="dgeqrf";
  F77_CALL(dgeqrf)(&r,&c,A,&r,w->tau,&size,&query,&w->info);
  if (w->info) return QP_LAPACK;
  status=qp_work(w,size);if (status) return status;
  F77_CALL(dgeqrf)(&r,&c,A,&r,w->tau,w->work,&w->lwork,&w->info);
  return w->info ? QP_LAPACK:QP_OK;
}

static int qp_apply_P(qp_workspace *w,double *B,int c)
/* Apply P to n by c B in place, where F Q=P' Rf. The QR reflectors of F Q
   are still stored in Rf and tau, and P is their transposed orthogonal
   factor. B has leading dimension n. Used for both Py and PX=P F before
   the reflector entries in Rf are replaced by structural zeros. */
{ int query=-1,status,n=w->n,k=w->q;
  double size;
  const char left='L',transpose='T';
  w->lapack="dormqr";
  F77_CALL(dormqr)(&left,&transpose,&n,&c,&k,w->Rf,&n,w->tau,B,&n,
                   &size,&query,&w->info FCONE FCONE);
  if (w->info) return QP_LAPACK;
  status=qp_work(w,size);if (status) return status;
  F77_CALL(dormqr)(&left,&transpose,&n,&c,&k,w->Rf,&n,w->tau,B,&n,
                   w->work,&w->lwork,&w->info FCONE FCONE);
  return w->info ? QP_LAPACK:QP_OK;
}

static void qp_pair(int n,double *x,int incx,double *y,int incy,double c,double s)
/* Apply the symmetric orthogonal pair transformation

                    [ c  s ] [x]
                    [ s -c ] [y].

   x and y are vectors of length n with explicit strides, allowing either
   columns (stride one) or rows (stride equal to the leading dimension).
   Its determinant is -1: BLAS drot is followed by a sign change of y to
   implement this convention consistently in Q, T, Rf, PX and Py. */
{ double minus=-1.0;
  if (n<1) return;
  F77_CALL(drot)(&n,x,&incx,y,&incy,&c,&s);
  F77_CALL(dscal)(&n,&minus,y,&incy);
}

static void qp_coeff(double x,double y,double *c,double *s,double *r)
/* Coefficients mapping (x,y)' to (r,0)' with the pair transformation above.
   hypot protects the norm calculation against intermediate overflow and
   underflow. A zero pair still defines an orthogonal sign transformation. */
{ *r=hypot(x,y);
  if (*r==0.0) { *c=1.0;*s=0.0; }
  else { *c=x/ *r;*s=y/ *r; }
}

static int qp_init(qp_workspace *w,const double *F,const double *z,const double *Af)
/* Initialize the two orthogonal factorizations for n by q design F and
   response z. Af has mf equality rows, leading dimension mf. Equality
   targets are implicit in the initial coefficients, so only their row
   space is needed: every subsequent search direction is annihilated by Af.

   If J reverses q coordinates, QR of J Af'=Qr R gives Q=J Qr J and
   Af Q=R'J=[0,Tc], with Tc reverse lower triangular. Construct Q explicitly
   for repeated access to its null-space columns. T stores [0,Tc] in the
   first mf rows of a q by q allocation. Then QR of F Q supplies Rf=P F Q;
   apply P to F and z and clear the reflector entries below Rf's diagonal.
   All leading dimensions remain fixed throughout working-set updates. */
{ int i,j,q=w->q,n=w->n,mf=w->mf,one=1,status,query=-1;
  double size,scale,beta=0.0,alpha=1.0,tol=32.0*DBL_EPSILON*q;
  const char no='N';
  if (mf) {
    for (j=0;j<mf;j++) for (i=0;i<q;i++)
      w->Q[q-1-i + (ptrdiff_t)q*j]=Af[j + (ptrdiff_t)mf*i];
    status=qp_qr(w,w->Q,q,mf);if (status) return status;
    for (i=0;i<mf;i++) {
      scale=F77_CALL(dnrm2)(&q,Af+i,&mf);
      if (!(fabs(w->Q[i + (ptrdiff_t)q*i])>tol*scale)) return QP_FIXED_DEPENDENT;
      for (j=0;j<=i;j++) w->T[i + (ptrdiff_t)q*(q-1-j)]=w->Q[j + (ptrdiff_t)q*i];
    }
    /* Expand the compact QR reflectors into Qr, then reverse both axes. */
    w->lapack="dorgqr";
    F77_CALL(dorgqr)(&q,&q,&mf,w->Q,&q,w->tau,&size,&query,&w->info);
    if (w->info) return QP_LAPACK;
    status=qp_work(w,size);if (status) return status;
    F77_CALL(dorgqr)(&q,&q,&mf,w->Q,&q,w->tau,w->work,&w->lwork,&w->info);
    if (w->info) return QP_LAPACK;
    for (j=0;j<q;j++) for (i=0;i<q/2;i++) {
      size=w->Q[i + (ptrdiff_t)q*j];
      w->Q[i + (ptrdiff_t)q*j]=w->Q[q-1-i + (ptrdiff_t)q*j];
      w->Q[q-1-i + (ptrdiff_t)q*j]=size;
    }
    for (j=0;j<q/2;j++)
      F77_CALL(dswap)(&q,w->Q + (ptrdiff_t)q*j,&one,w->Q + (ptrdiff_t)q*(q-1-j),&one);
  } else for (i=0;i<q;i++) w->Q[i + (ptrdiff_t)q*i]=1.0;
  w->nw=mf;

  /* Factor FQ and transform the original design and response by the same P. */
  if (mf) F77_CALL(dgemm)(&no,&no,&n,&q,&q,&alpha,F,&n,w->Q,&q,&beta,w->Rf,&n FCONE FCONE);
  else memcpy(w->Rf,F,(size_t)n*q*sizeof(double)); /* Q is identity. */
  status=qp_qr(w,w->Rf,n,q);if (status) return status;
  memcpy(w->Py,z,(size_t)n*sizeof(double));
  memcpy(w->PX,F,(size_t)n*q*sizeof(double));
  status=qp_apply_P(w,w->Py,1);if (status) return status;
  status=qp_apply_P(w,w->PX,q);if (status) return status;
  for (j=0;j<q;j++) for (i=j+1;i<n;i++) w->Rf[i + (ptrdiff_t)n*j]=0.0;
  return QP_OK;
}

static int qp_add(qp_workspace *w,const double *a,int stride)
/* Add a constraint row a to A_w Q=[0,Tc], using q-nw-1 transformations
   on successive pairs of free columns. a has q elements with stride equal
   to the row count of its column-major constraint matrix. The final free
   direction becomes a constrained direction, reducing the nullity by one.

   Apply the same right transformations to Rf=P F Q, then restore its upper
   triangular form with left transformations. Those left transformations
   update PX=P F and Py=P z as well. Structural zeros in T's new row are
   written explicitly. QP_DEPENDENT means the projected row has no numerical
   component in the free space; in that case the factors are unchanged. */
{ int q=w->q,n=w->n,nfree=q-w->nw,i,j,k,one=1,ngiv;
  double alpha=1.0,beta=0.0,norm,scale,r,c,s;
  const char transpose='T';
  if (nfree<1) return QP_DEPENDENT;
  F77_CALL(dgemv)(&transpose,&q,&q,&alpha,w->Q,&q,a,&stride,&beta,w->row,&one FCONE);
  norm=F77_CALL(dnrm2)(&nfree,w->row,&one);
  scale=F77_CALL(dnrm2)(&q,a,&stride);
  if (!(norm>32.0*DBL_EPSILON*q*scale)) return QP_DEPENDENT;
  ngiv=nfree-1;
  for (i=0;i<ngiv;i++) {
    /* Rotate the first coefficient into the next coordinate, retaining a
       positive pivot r and the symmetric orthogonal sign convention. */
    r=hypot(w->row[i],w->row[i+1]);
    if (r==0.0) { c=1.0;s=0.0; }
    else { c=-w->row[i+1]/r;s=w->row[i]/r; }
    w->c[i]=c;w->s[i]=s;w->row[i]=0.0;w->row[i+1]=r;
    qp_pair(q,w->Q + (ptrdiff_t)q*i,1,w->Q + (ptrdiff_t)q*(i+1),1,c,s);
  }
  for (j=0;j<q;j++) w->T[w->nw + (ptrdiff_t)q*j]=w->row[j];

  /* Right updates introduce at most one subdiagonal in each affected column. */
  for (i=0;i<ngiv;i++) {
    k=i+2;if (k>n) k=n;
    qp_pair(k,w->Rf + (ptrdiff_t)n*i,1,w->Rf + (ptrdiff_t)n*(i+1),1,w->c[i],w->s[i]);
  }
  for (i=0;i<ngiv;i++) {
    qp_coeff(w->Rf[i + (ptrdiff_t)n*i],w->Rf[i+1 + (ptrdiff_t)n*i],&c,&s,&r);
    w->Rf[i + (ptrdiff_t)n*i]=r;w->Rf[i+1 + (ptrdiff_t)n*i]=0.0;
    qp_pair(q-i-1,w->Rf+i + (ptrdiff_t)n*(i+1),n,
            w->Rf+i+1 + (ptrdiff_t)n*(i+1),n,c,s);
    qp_pair(1,w->Py+i,1,w->Py+i+1,1,c,s);
    qp_pair(q,w->PX+i,n,w->PX+i+1,n,c,s);
  }
  w->nw++;
  return QP_OK;
}

static void qp_delete(qp_workspace *w,int which)
/* Delete working row which (zero based, including preceding equality rows).
   Right transformations restore the reverse-triangular constraint factor
   after the deletion. Each immediately introduces a subdiagonal entry in
   Rf, which is removed before the next right update. Applying these left
   transformations immediately to PX and Py maintains Rf=P F Q throughout.
   Finally compact the rows of T without changing its leading dimension q. */
{ int i,j,row,col0,col1,q=w->q,n=w->n,nw=w->nw;
  double r,c,s;
  for (i=which+1;i<nw;i++) {
    col0=q-i-1;col1=q-i;
    qp_coeff(w->T[i + (ptrdiff_t)q*col1],w->T[i + (ptrdiff_t)q*col0],&c,&s,&r);
    qp_pair(nw-i,w->T+i + (ptrdiff_t)q*col0,1,
            w->T+i + (ptrdiff_t)q*col1,1,-c,s);
    qp_pair(q,w->Q + (ptrdiff_t)q*col0,1,w->Q + (ptrdiff_t)q*col1,1,-c,s);
    qp_pair(col1+1,w->Rf + (ptrdiff_t)n*col0,1,w->Rf + (ptrdiff_t)n*col1,1,-c,s);

    /* Restore triangular form and update the left transformation P. */
    qp_coeff(w->Rf[col0 + (ptrdiff_t)n*col0],w->Rf[col1 + (ptrdiff_t)n*col0],&c,&s,&r);
    w->Rf[col0 + (ptrdiff_t)n*col0]=r;w->Rf[col1 + (ptrdiff_t)n*col0]=0.0;
    qp_pair(q-col1,w->Rf+col0 + (ptrdiff_t)n*col1,n,
            w->Rf+col1 + (ptrdiff_t)n*col1,n,c,s);
    qp_pair(1,w->Py+col0,1,w->Py+col1,1,c,s);
    qp_pair(q,w->PX+col0,n,w->PX+col1,n,c,s);
  }
  w->nw--;
  for (j=0;j<q;j++) {
    for (row=which;row<w->nw;row++) w->T[row + (ptrdiff_t)q*j]=w->T[row+1 + (ptrdiff_t)q*j];
    w->T[w->nw + (ptrdiff_t)q*j]=0.0;
  }
  for (row=0;row<w->nw;row++) for (j=0;j<q-row-1;j++) w->T[row + (ptrdiff_t)q*j]=0.0;
}

static int qp_step(qp_workspace *w,const double *A,const double *b,const double *p)
/* Take the full null-space step, shortened to the first blocking inequality
   if necessary. A has mi rows and q columns. ignore[i] is one for a working
   row, two for a numerically dependent row deferred until a deletion, or
   zero for a candidate. Preserve row-order tie breaking. Return the blocking
   row or -1 for the full step, placing the resulting coefficients in next. */
{ int i,j,which=-1,mi=w->mi,q=w->q;
  double proposal,ap,apk,alpha,best=1.0;
  for (j=0;j<q;j++) w->next[j]=p[j]+w->step[j];
  for (i=0;i<mi;i++) if (!w->ignore[i]) {
    proposal=0.0;
    for (j=0;j<q;j++) proposal+=A[i + (ptrdiff_t)mi*j]*w->next[j];
    if (b[i]-proposal>0.0) {
      ap=apk=0.0;
      for (j=0;j<q;j++) {
        ap+=A[i + (ptrdiff_t)mi*j]*p[j];
        apk+=A[i + (ptrdiff_t)mi*j]*w->step[j];
      }
      if (fabs(apk)>0.0) {
        alpha=(b[i]-ap)/apk;
        if (alpha<best) {
          best=alpha>0.0 ? alpha:0.0;which=i;
          for (j=0;j<q;j++) w->next[j]=p[j]+best*w->step[j];
        }
      }
    }
  }
  return which;
}

static int qp_lagrange(qp_workspace *w,const double *F,const double *z,const double *p)
/* At a minimum in the current null space, solve A_w' lambda=g, where
   g=F'(F p-z) is the gradient of half the least-squares objective. No F'F
   is formed. Since A_w Q=[0,Tc], solve Tc' lambda=Y'g, with Y the last nw
   columns of Q. Reversing columns of Tc makes it lower triangular; the
   backwards substitution below works directly with its reverse storage.

   Only inequality multipliers need computing: the first mf rows are fixed
   equalities and their multipliers are unrestricted. Return the working
   inequality position of the most negative multiplier, or -1 if none is
   negative. fixed[] implements the deletion-count anti-cycling rule. */
{ int n=w->n,q=w->q,nw=w->nw,one=1,i,j,which=-1;
  double alpha=1.0,beta=0.0,x,lowest=0.0;
  const char no='N',transpose='T';
  if (nw==w->mf) return -1;
  F77_CALL(dgemv)(&no,&n,&q,&alpha,F,&n,p,&one,&beta,w->res,&one FCONE);
  for (i=0;i<n;i++) w->res[i]-=z[i];
  F77_CALL(dgemv)(&transpose,&n,&q,&alpha,F,&n,w->res,&one,&beta,w->g,&one FCONE);
  F77_CALL(dgemv)(&transpose,&q,&nw,&alpha,w->Q + (ptrdiff_t)q*(q-nw),&q,
                  w->g,&one,&beta,w->rhs,&one FCONE);
  for (i=nw-1;i>=w->mf;i--) {
    x=0.0;
    for (j=i+1;j<nw;j++) x+=w->g[j]*w->T[j + (ptrdiff_t)q*(q-i-1)];
    w->g[i]=(w->rhs[nw-i-1]-x)/w->T[i + (ptrdiff_t)q*(q-i-1)];
  }
  for (i=w->mf;i<nw;i++) if (!w->fixed[i-w->mf] && w->g[i]<lowest) {
    lowest=w->g[i];which=i-w->mf;
  }
  return which;
}

static int qp_solve(const double *F,const double *z,double *p,const double *A,
                    const double *b,const double *Af,int n,int q,int mi,int mf,
                    int *active,const char **lapack,int *info)
/* Solve min ||F p-z||^2 subject to A p>=b and Af p=Af p_initial. n by q F
   is the augmented weighted design; A is mi by q and Af mf by q. All inputs
   except p and active are unchanged. A feasible initial p is required.

   Maintain A_w Q=[0,Tc], Q=[Z,Y], Rf=P F Q, PX=P F, Py=P z. A triangular
   solve in the first q-nw directions gives a null-space step. Add a blocking
   constraint, or remove an inequality with a negative multiplier, updating
   both factorizations. Equality rows always precede inequality rows and are
   never deleted. The deletion-count threshold is 100 per inequality.

   active has q+1 integers: a count followed by zero-based inequality rows.
   It seeds the working set on entry and receives an independent working
   set on exit. Dependent tight seed rows can be omitted without changing
   the feasible directions. Numerically dependent blocking rows are deferred
   until the working set loses a row; final feasibility is checked against
   every inequality, including deferred rows.

   Workspace is owned here and uses CALLOC/FREE. Helpers return status codes
   so numerical failures release all buffers before RPCLS reports an error.
   The zero-dimensional null-space case needs no triangular solve. */
{ qp_workspace w;
  int i,j,k,len,tk=0,status=QP_OK,nfree,one=1,seeds=active[0];
  size_t iter=0,maxit=10000*((size_t)q+mi+1);
  double alpha=1.0,beta=0.0,ap,scale;
  const char no='N',upper='U',unit='N';
  qp_alloc(&w,n,q,mi,mf);
  status=qp_init(&w,F,z,Af);if (status) goto cleanup;
  for (i=0;i<seeds;i++) {
    k=active[i+1];
    if (k<0 || k>=mi || w.ignore[k]) { status=QP_BAD_ACTIVE;goto cleanup; }
    status=qp_add(&w,A+k,mi);
    if (status==QP_DEPENDENT) { w.ignore[k]=2;status=QP_OK;continue; }
    if (status) goto cleanup;
    w.ignore[k]=1;w.I[tk++]=k;
  }
  while (1) {
    if (++iter>maxit) { status=QP_MAXIT;goto cleanup; }
    /* Solve in the free coordinates, retaining the allocated leading
       dimension n of Rf even when its leading square block is smaller. */
    F77_CALL(dgemv)(&no,&n,&q,&alpha,w.PX,&n,p,&one,&beta,w.res,&one FCONE);
    for (i=0;i<n;i++) w.res[i]=w.Py[i]-w.res[i];
    nfree=q-w.nw;
    memset(w.step,0,(size_t)q*sizeof(double));
    if (nfree) {
      /* Numerical rank is a property of the free block, not of F as a
         whole: equalities may remove unidentifiable coefficient directions.
         Compare each diagonal with its own column scale so differently
         scaled but independent columns are not rejected solely for scale. */
      for (j=0;j<nfree;j++) {
        len=j+1;scale=F77_CALL(dnrm2)(&len,w.Rf + (ptrdiff_t)n*j,&one);
        if (!(fabs(w.Rf[j + (ptrdiff_t)n*j])>DBL_EPSILON*((double)n+q)*scale)) {
          status=QP_RANK;goto cleanup;
        }
      }
      memcpy(w.zstep,w.res,(size_t)nfree*sizeof(double));
      F77_CALL(dtrtrs)(&upper,&no,&unit,&nfree,&one,w.Rf,&n,w.zstep,&nfree,&w.info FCONE FCONE FCONE);
      if (w.info) { status=w.info>0 ? QP_RANK:QP_LAPACK;w.lapack="dtrtrs";goto cleanup; }
      F77_CALL(dgemv)(&no,&q,&nfree,&alpha,w.Q,&q,w.zstep,&one,&beta,w.step,&one FCONE);
    }
    k=qp_step(&w,A,b,p);
    memcpy(p,w.next,(size_t)q*sizeof(double));
    if (k>=0) {
      status=qp_add(&w,A+k,mi);
      if (status==QP_DEPENDENT) { w.ignore[k]=2;status=QP_OK;continue; }
      if (status) goto cleanup;
      w.I[tk]=k;w.ignore[k]=1;w.fixed[tk]=w.delog[k]>100;tk++;
    } else {
      k=qp_lagrange(&w,F,z,p);
      if (k<0) break;
      qp_delete(&w,k+mf);
      w.ignore[w.I[k]]=0;w.delog[w.I[k]]++;
      for (i=k;i<tk-1;i++) { w.I[i]=w.I[i+1];w.fixed[i]=w.fixed[i+1]; }
      tk--;w.fixed[tk]=0;
      /* A previously dependent row may become independent after deletion. */
      for (i=0;i<mi;i++) if (w.ignore[i]==2) w.ignore[i]=0;
    }
  }
  /* Check the original inequalities, rather than just the independent
     working subset. Scale the residual tolerance by its dot-product terms. */
  for (i=0;i<mi;i++) {
    ap=0.0;scale=1.0+fabs(b[i]);
    for (j=0;j<q;j++) { alpha=A[i + (ptrdiff_t)mi*j]*p[j];ap+=alpha;scale+=fabs(alpha); }
    if (b[i]-ap>64.0*DBL_EPSILON*(q+1)*scale) { status=QP_INFEASIBLE;goto cleanup; }
  }
  active[0]=tk;
  for (i=0;i<tk;i++) active[i+1]=w.I[i];
cleanup:
  *lapack=w.lapack;*info=w.info;
  qp_free(&w);
  return status;
}

void RPCLS(double *X,double *p,double *y,double *weights,double *A,double *b,
           double *Af,double *S,int *off,int *dim,double *theta,int *m,int *nar,int *active)
/* R interface for penalized constrained weighted least squares:

      minimize ||W^(1/2)(X p-y)||^2 + p' B p,
      subject to A p>=b and Af p=Af p_initial,
      B=sum_k theta[k] S_k, W=diag(weights).

   nar contains n observations, q coefficients, mi inequality rows and mf
   equality rows. X is n by q, A mi by q and Af mf by q. p is a feasible
   initial coefficient vector, overwritten by the solution. Equality targets
   are supplied implicitly by that initial vector and may be nonzero.

   S contains m densely packed column-major square penalty blocks, with
   dimensions dim[k] and zero-based coefficient offsets off[k]. Their
   weighted sum must be positive semidefinite. Construct its square root
   C using mroot, then solve an ordinary constrained least-squares problem
   with augmented design F=[W^(1/2) X; C] and response z=[W^(1/2)y; 0].
   When m>0, reserve q penalty rows, with unused rows zero if B has lower rank.

   active has q+1 integers, containing a count and zero-based inequality
   indices on both entry and exit. Seed rows must be tight at the initial p;
   fixed equalities are not included in this array. Only p and active are
   modified. Work buffers use CALLOC/FREE; numerical errors are reported
   after the augmented arrays and the solver's workspace have been released.
*/
{ int n=nar[0],q=nar[1],mi=nar[2],mf=nar[3],N,i,j,k,rank,status,info=0;
  size_t start=0;
  double *F,*z,*C=NULL,w,ap,scale;
  const char *lapack=NULL;
  if (n<1 || q<1 || mi<0 || mf<0 || mf>q || *m<0 || (*m && n>INT_MAX-q))
    error(_("invalid dimensions in RPCLS"));
  N=n+(*m ? q:0);
  if (N<q) error(_("augmented model matrix has fewer rows than columns"));
  if (active[0]<0 || active[0]>q-mf) error(_("too many active constraints"));
  for (i=0;i<n;i++) if (!(weights[i]>=0.0)) error(_("negative weights in RPCLS"));
  for (k=0;k<*m;k++) if (dim[k]<1 || dim[k]>q || off[k]<0 || off[k]>q-dim[k] || !(theta[k]>=0.0))
    error(_("invalid penalty block in RPCLS"));
  for (i=0;i<active[0];i++) {
    k=active[i+1];
    if (k<0 || k>=mi) error(_("invalid active constraint index"));
    for (j=0;j<i;j++) if (active[j+1]==k) error(_("duplicate active constraint index"));
    ap=0.0;scale=1.0+fabs(b[k]);
    for (j=0;j<q;j++) { w=A[k + (ptrdiff_t)mi*j]*p[j];ap+=w;scale+=fabs(w); }
    if (fabs(ap-b[k])>pow(DBL_EPSILON,.75)*scale)
      error(_("supplied active constraints are not tight at the initial coefficients"));
  }

  /* Form the weighted observations and design, keeping caller inputs intact. */
  F=CALLOC((size_t)N*q,sizeof(double));z=CALLOC((size_t)N,sizeof(double));
  for (i=0;i<n;i++) {
    w=sqrt(weights[i]);z[i]=w*y[i];
    for (j=0;j<q;j++) F[i + (ptrdiff_t)N*j]=w*X[i + (ptrdiff_t)n*j];
  }
  if (*m) {
    C=CALLOC((size_t)q*q,sizeof(double));
    for (k=0;k<*m;k++) {
      for (j=0;j<dim[k];j++) for (i=0;i<dim[k];i++)
        C[i+off[k] + (ptrdiff_t)q*(j+off[k])]+=theta[k]*S[start+i + (ptrdiff_t)dim[k]*j];
      start+=(size_t)dim[k]*dim[k];
    }
    rank=-1;mroot(C,&rank,&q);
    for (j=0;j<q;j++) for (i=0;i<rank;i++) F[n+i + (ptrdiff_t)N*j]=C[i + (ptrdiff_t)rank*j];
    FREE(C);
  }
  status=qp_solve(F,z,p,A,b,Af,N,q,mi,mf,active,&lapack,&info);
  FREE(F);FREE(z);
  if (status==QP_LAPACK) error(_("LAPACK routine %s failed: error code %d"),lapack,info);
  if (status==QP_RANK) error(_("QPCLS - Rank deficiency in model"));
  if (status==QP_FIXED_DEPENDENT) error(_("fixed constraints are linearly dependent"));
  if (status==QP_BAD_ACTIVE) error(_("invalid active constraint indices"));
  if (status==QP_INFEASIBLE) error(_("QPCLS failed to satisfy the inequality constraints"));
  if (status==QP_MAXIT) error(_("QPCLS failed to converge"));
  if (status==QP_WORKSPACE) error(_("LAPACK workspace is too large"));
  if (status) error(_("QPCLS failed with status %d"),status);
}
