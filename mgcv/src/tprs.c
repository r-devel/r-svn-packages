/* Copyright (C) 2000-2012 Simon N. Wood  simon.wood@r-project.org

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

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <float.h>
#include <string.h>
#include "mgcv.h"
#include "general.h"
#include "tprs.h"

/* Code for thin plate regression splines.
   Matrices are stored one column after another, as in R, BLAS and LAPACK.
   Unless a leading dimension is supplied explicitly, it is the row count. */

double eta_const(int m,int d) {
  /* compute the irrelevant constant for TPS basis */
  double pi,Ghalf; 
  double f;
  int i,k,d2,m2;
  pi=asin(1.0)*2;
  Ghalf = sqrt(pi); /* Gamma function of 0.5 = sqrt(pi) */
  d2 = d/2;m2 = 2*m;
  if (m2 <= d) error(_("You must have 2m>d for a thin plate spline."));
  if (d%2==0) /* then d even */
  { if ((m+1+d2)%2) f= -1.0; else f=1.0; /* finding (-1)^{m+1+d/2} */
    for (i=0;i<m2-1;i++) f/=2;  /* dividing by 2^{2m-1} */
    for (i=0;i<d2;i++) f/=pi;  /* dividing by pi^{d/2} */
    for (i=2;i<m;i++) f/=i; /* dividing by (m-1)! */
    for (i=2;i<=m-d2;i++) f/=i; /* dividing by (m-d/2)! */
  } else /* d odd */
  { f=Ghalf;
    k=m-(d-1)/2; /* 1/2 - d = d/2 -m */
    for (i=0;i<k;i++) f/= -0.5-i; /* f = gamma function of d/2-m */
    for (i=0;i<m;i++) f/= 4; /* divide by 2^{2m} */
    for (i=0;i<d2;i++) f/=pi;
    f /= Ghalf;                /* dividing by (pi^{d/2}) */
    for (i=2;i<m;i++) f/=i;  /* divide by (m-1)! */
  } 
  return(f);
}

static inline double fast_eta(int m,int d,double r,double f) {
  int d2,i;
  /* computation of eta given constant already in f and r^2 in r */
  d2 = d/2;
  if (r<=0.0) return(0.0); /* this is safe: even if eta() gets inlined so that r comes in in an fp register! */
  if (d%2==0) { /* then d even */
    f *= log(r) * .5; /* since r is really r^2 */
    for (i=0;i<m-d2;i++) f *= r; /* r^2m-d (noting r is really r^2) */
  } else { /* d odd */
    for (i=0;i<m-d2-1 ;i++) f *= r; /* note r really r^2 */
    f *= sqrt(r); 
  } 
  return(f);
}

static void tpsE(double *E,const double *X,int n,int m,int d)
/* Form the n by n TPS kernel matrix E, with

                  E[i,j] = eta(m,d,||X[i,]-X[j,]||).

   The rows of the n by d matrix X are the spline's knot locations. m is the
   derivative order in the wiggliness penalty and must satisfy 2*m>d.
   For radial coefficients delta satisfying the polynomial side constraints,
   delta'E delta is the wiggliness penalty of the full thin plate spline.

   X is unchanged. The caller supplies storage for E; both triangles and its
   zero diagonal are filled. fast_eta takes squared distances, avoiding an
   unnecessary square root when d is even. */
{ int i,j,k;
  double r,z,eta0=eta_const(m,d);
  for (i=0;i<n;i++) {
    E[i + (ptrdiff_t)n*i]=0.0;
    for (j=0;j<i;j++) {
      r=0.0;
      for (k=0;k<d;k++) {
        z=X[i + (ptrdiff_t)n*k]-X[j + (ptrdiff_t)n*k];
        r+=z*z;
      }
      E[i + (ptrdiff_t)n*j]=E[j + (ptrdiff_t)n*i]=fast_eta(m,d,r,eta0);
    }
  }
}

void gen_tps_poly_powers(int *pi,int *M,int *m, int *d)

/* generates the sequence of powers required to specify the M polynomials spanning the 
   null space of the penalty of a d-dimensional tps with wiggliness penalty order m 
   So, if x_i are the co-ordinates the kth polynomial is x_1^pi[k][1]*x_2^pi[k][2] ....
 
   pi[k][j] actually stored as pi[k + M * j] 
*/

{ int *index,i,j,sum;
  index=(int *)CALLOC((size_t) *d,sizeof(int));
  for (i=0;i < *M;i++)
  { /* copy index to pi */
    /* for (j=0;j<d;j++) pi[i][j]=index[j];*/
    for (j=0;j< *d;j++) pi[i + *M * j]=index[j];
    /* update index.... */
    sum=0;for (j=0;j< *d;j++) sum += index[j];
    if (sum< *m-1) /* then increase lowest index */
    index[0]++;
    else         /* pass the problem up */
    { sum -= index[0];
      index[0]=0;
      for (j=1;j< *d;j++)
      { index[j]++;sum++;
        if (sum== *m) { sum-=index[j];index[j]=0;}
        else break; /* problem resolved! */
      } 
    }
  }
  FREE(index); 
}


static void tpsT(double *T,const double *X,int n,int d,int M,const int *pin)
/* Form the n by M polynomial matrix T for knots in the rows of n by d X.
   The M columns span the null space of the TPS wiggliness penalty: all
   monomials of total degree less than m, including a constant in column 0.
   These are the unpenalized terms in the full spline. The radial coefficients
   delta must satisfy T'delta=0 to identify the radial and polynomial parts.

   pin is the M by d array of non-negative integer powers returned by
   gen_tps_poly_powers: T[i,j] = product_k X[i,k]^pin[j,k]. The penalty order
   is encoded in these powers and M=choose(m+d-1,d). X and pin are unchanged;
   the caller supplies storage for the output T. */
{ int i,j,k,z;
  double x;
  for (j=0;j<M;j++) for (i=0;i<n;i++) {
    x=1.0;
    for (k=0;k<d;k++) for (z=0;z<pin[j + (ptrdiff_t)M*k];z++)
      x*=X[i + (ptrdiff_t)n*k];
    T[i + (ptrdiff_t)n*j]=x;
  }
}

int null_space_dimension(int d, int m)

/* finds the dimension of the penalty null space for a d-dimensional smoother, with mth order 
   penalties: if 2m<=d then default setting is used, which uses smallest m such that 2*m>d+1
*/  

{ int M,i;
  if (2*m<=d) {m=1;while (2*m<d+2) m++;} 
  M=1;     /* dimension of penalty null space */
  for (i=0;i<d;i++) M*=d+m-1-i;/* get (m+d-1)!/(m-1)! = (m+d-1)*(m+d-2) ... *(m) -- d terms */ 
  for (i=2;i<=d;i++) M/=i;     /* M = (m+d-1)!/(d!(m-1)!) */
  return(M);
}


static void tps_basis(double *b,const double *Xu,int nu,const double *x,int d,
                      int m,int M,const int *pin,double eta0)
/* Evaluate the full TPS basis at the point x, a vector of d covariates.
   Xu contains nu distinct knot locations as rows of a nu by d matrix. m is
   the penalty order, M=choose(m+d-1,d), and pin is the M by d array of powers
   describing the polynomial null space. eta0=eta_const(m,d) is supplied so
   that this constant need not be recalculated at each evaluation point.

   The caller supplies b, of length nu+M. Its first nu entries are the radial
   basis values eta(m,d,||x-Xu[i,]||), followed by M polynomial values. Thus
   b'p evaluates the spline for full coefficients p=[delta',alpha']', with
   radial coefficients delta and polynomial coefficients alpha. In a reduced
   basis p=UZ*p_k, so b'UZ is a row of the regression spline design matrix.
   Only b is modified; the caller owns all storage and precomputed powers. */
{ int i,j,k;
  double r,z;
  for (i=0;i<nu;i++) {
    r=0.0;
    for (j=0;j<d;j++) {
      z=Xu[i + (ptrdiff_t)nu*j]-x[j];r+=z*z;
    }
    b[i]=fast_eta(m,d,r,eta0);
  }
  /* Append the unpenalized monomials after the radial basis values. */
  for (i=0;i<M;i++) {
    r=1.0;
    for (j=0;j<d;j++) for (k=0;k<pin[i + (ptrdiff_t)M*j];k++) r*=x[j];
    b[nu+i]=r;
  }
}

static int tps_row_compare(const double *X,int n,int d,int a,int b)
/* Compare rows a and b of the n by d knot-location matrix X, using
   zero-based row indices. Return -1, 0 or 1 for lexicographically smaller,
   equal or larger rows. All d covariates participate in the comparison, so
   equality identifies repeated knot locations. X is unchanged. */
{ int j;
  double xa,xb;
  for (j=0;j<d;j++) {
    xa=X[a + (ptrdiff_t)n*j];xb=X[b + (ptrdiff_t)n*j];
    if (xa<xb) return -1;
    if (xa>xb) return 1;
  }
  return 0;
}

int Xd_strip(double *X,int *ind,int n,int d)
/* Find the distinct rows of an n by d covariate matrix X, sorting them in
   increasing lexicographic order. Repeated locations must be removed before
   constructing the TPS kernel, since they introduce redundant radial terms.

   The return value nu is the number of distinct rows. On entry X has leading
   dimension n; on return its first nu*d entries contain the distinct rows,
   packed with leading dimension nu. The rest of X is unspecified. The
   caller supplies an integer array ind of length n, filled so that original
   row i corresponds to output row ind[i], using zero-based indices. This map
   restores observation order when constructing the regression design matrix.
   For n=0, return zero without accessing X or ind.

   Sort row indices rather than the data, then copy through a temporary
   matrix so that repacking X cannot overwrite values still needed. All
   temporary arrays are allocated and freed here; X and ind belong to the
   caller. */
{ int *order,*work,*swap,i,j,nu;
  size_t width,lo,mid,hi,a,b,out;
  double *Xu;
  if (n<1) return 0;
  order=(int *)CALLOC((size_t)n,sizeof(int));
  work=(int *)CALLOC((size_t)n,sizeof(int));
  for (i=0;i<n;i++) order[i]=i;
  /* Merge sorted runs of row indices; ties retain their original order. */
  for (width=1;width<(size_t)n;width*=2) {
    for (lo=0;lo<(size_t)n;lo+=2*width) {
      mid=lo+width;if (mid>(size_t)n) mid=n;
      hi=mid+width;if (hi>(size_t)n) hi=n;
      a=lo;b=mid;out=lo;
      while (a<mid && b<hi) {
        if (tps_row_compare(X,n,d,order[a],order[b])<=0) work[out++]=order[a++];
        else work[out++]=order[b++];
      }
      while (a<mid) work[out++]=order[a++];
      while (b<hi) work[out++]=order[b++];
    }
    swap=order;order=work;work=swap;
  }
  /* Record each distinct location and map every original row to it.
     The sorting workspace now holds one representative index per location. */
  nu=1;work[0]=order[0];ind[order[0]]=0;
  for (i=1;i<n;i++) {
    if (tps_row_compare(X,n,d,order[i-1],order[i])) work[nu++]=order[i];
    ind[order[i]]=nu-1;
  }
  /* Repack with the reduced leading dimension only after reading all rows. */
  Xu=(double *)CALLOC((size_t)nu*d,sizeof(double));
  for (j=0;j<d;j++) for (i=0;i<nu;i++)
    Xu[i + (ptrdiff_t)nu*j]=X[work[i] + (ptrdiff_t)n*j];
  memcpy(X,Xu,(size_t)nu*d*sizeof(double));
  FREE(Xu);FREE(order);FREE(work);
  return nu;
}

static void tprs_reverse(double *A,int r,int c,int lda,int rows)
/* Reverse the coordinate order along one dimension of an r by c matrix A.
   With J a matrix having ones on its reverse diagonal, this replaces A by
   J_r A if rows!=0, or A J_c otherwise. These reversals allow a QR
   factorization to place constrained directions at the end of a TPS basis.

   A uses leading dimension lda, which may exceed r. Only its first r rows
   and c columns are modified, so any additional allocated rows are untouched.
   The operation is in place and requires no additional storage. */
{ int i,j;
  double z;
  if (rows) {
    for (j=0;j<c;j++) for (i=0;i<r/2;i++) {
      z=A[i + (ptrdiff_t)lda*j];
      A[i + (ptrdiff_t)lda*j]=A[r-1-i + (ptrdiff_t)lda*j];
      A[r-1-i + (ptrdiff_t)lda*j]=z;
    }
  } else {
    for (j=0;j<c/2;j++) for (i=0;i<r;i++) {
      z=A[i + (ptrdiff_t)lda*j];
      A[i + (ptrdiff_t)lda*j]=A[i + (ptrdiff_t)lda*(c-1-j)];
      A[i + (ptrdiff_t)lda*(c-1-j)]=z;
    }
  }
}

static int tprs_qmult(double *A,int r,int c,int lda,double *qr,int nq,int M,
                      double *tau,int left,int transpose)
/* Apply the TPS constraint transformation Q=J Qr J to an r by c matrix A,
   where J reverses nq coordinates. The first nq-M columns of Q span the
   null space of the constraint matrix; its last M columns span the
   constrained directions. Qr is represented by the M Householder reflectors
   in the nq by M array qr and the M multipliers tau, as returned by dgeqrf.

   If left!=0 replace A by Q A, otherwise by A Q; transpose!=0 applies Q'
   instead of Q. Thus nq must equal r for left multiplication, c otherwise.
   A has leading dimension lda, which may exceed r. qr has leading dimension
   nq. Only A is modified; qr and tau are reused for other transformations.

   Applying J before and after dormqr gives the required coordinate order
   without forming Q explicitly. Return LAPACK's info code (zero on success)
   so that the caller can release its own arrays before reporting an error.
   The LAPACK workspace is allocated and freed within this routine. */
{ char side=left ? 'L':'R',trans=transpose ? 'T':'N';
  int info,lwork=-1;
  double work1,*work;
  /* Query the workspace for this matrix size and multiplication side. */
  F77_CALL(dormqr)(&side,&trans,&r,&c,&M,qr,&nq,tau,A,&lda,
                   &work1,&lwork,&info FCONE FCONE);
  if (info) return info;
  lwork=(int)work1;
  work=(double *)CALLOC((size_t)lwork,sizeof(double));
  /* Apply Qr or Qr' between coordinate reversals on the selected side. */
  tprs_reverse(A,r,c,lda,left);
  F77_CALL(dormqr)(&side,&trans,&r,&c,&M,qr,&nq,tau,A,&lda,
                   work,&lwork,&info FCONE FCONE);
  tprs_reverse(A,r,c,lda,left);
  FREE(work);
  return info;
}

static void tprs_setup(double *x,double *knt,int m,int d,int n,int k,double *X,
                       double *S,double *UZ,double *Xu,int *nXu,int n_knots)
/* Construct a rank k thin plate regression spline in d covariates, with a
   wiggliness penalty on derivatives of order m. The full TPS has the form

     f(x) = sum_i delta[i] eta(m,d,||x-Xu[i,]||) + sum_j alpha[j] phi_j(x),

   where Xu contains nu distinct knot locations. The M=choose(m+d-1,d)
   polynomials phi_j span the penalty null space. Writing T[i,j]=phi_j(Xu[i,])
   and E[i,j]=eta(m,d,||Xu[i,]-Xu[j,]||), the side constraints are T'delta=0
   and the wiggliness penalty is delta'E delta.

   Inputs:
   x       n by d matrix of covariates, with one observation per row.
   knt     n_knots by d matrix of supplied knot locations. If n_knots<k,
           use the data locations x as knots instead; knt is then unused.
   m       penalty order. If 2*m<=d, use the smallest order with 2*m>d+1.
   d,n,k   covariate dimension, observation count and required basis dimension.
           k must exceed M so that at least one penalized term is present.
   Neither x nor knt is changed. Any desired covariate centering must already
   have been applied to both matrices using the same shifts.

   Outputs:
   X       n by k design matrix, in the original observation order.
   S       k by k penalty matrix, with its last M rows and columns zero.
   UZ      (nu+M) by k matrix mapping reduced coefficients p_k to the full
           coefficients p=[delta',alpha']'=UZ*p_k. Polynomial coefficients
           occupy the last M rows, and the polynomial basis terms are the
           last M columns of X, UZ and S.
   Xu      nu by d matrix of sorted distinct knot locations.
   nXu     returns nu. Xu and UZ are packed using their returned row counts
           as leading dimensions, even if their allocated buffers are larger.
   The caller supplies all output arrays: X needs n*k entries and S k*k;
   Xu and UZ need space for nk*d and (nk+M)*k entries before duplicates are
   removed, where nk is the number of selected data or knot locations.

   Retain the k eigenvectors U of E having largest magnitude eigenvalues v,
   including negative eigenvalues. In this space the constraints become
   (T'U) delta_k=0. An orthonormal basis Z for their null space gives

        X_unique = [U diag(v) Z, T],    delta = U Z beta,
        p_k = [beta',alpha']',         S = blockdiag(Z' diag(v) Z,0).

   When nu=k, no spectral truncation is needed: use U=I and E in place of
   diag(v). Supplied-knot bases are evaluated at the data locations using UZ.
   Finally let W have diagonal entries equal to the inverse column RMS of X.
   Replacing X by XW, UZ by UZW and S by WSW improves numerical scaling while
   preserving both fitted spline values and their wiggliness penalties.

   Working arrays belong to this routine and are freed on return, or before
   reporting a LAPACK error. The caller retains ownership of the outputs. */
{ int i,j,M,nu,nk,nuz,one=1,minus=-1,kk,info,lwork=-1,*yxindex,*pin;
  int pure_knot,use_data=n_knots<k;
  double *E,*T,*U=NULL,*v=NULL,*qr,*tau,*work=NULL,*X1=NULL,*b=NULL,*xc=NULL;
  double alpha=1.0,beta=0.0,work1,w,tol=pow(DBL_EPSILON,.7);
  const char trans='T',notrans='N',*lapack="dgeqrf";

  /* Determine the penalty null space before allocating any working arrays.
     k cannot be raised here, since the caller has already sized the outputs. */
  if (2*m<=d) { m=0;while (2*m<d+2) m++; }
  M=null_space_dimension(d,m);
  if (k<M+1) error(_("basis dimension is too small for the penalty null space"));

  /* Strip repeated knot locations and retain the map back to data rows.
     When using supplied knots, their ordering need not match the data. */
  nk=use_data ? n:n_knots;
  memcpy(Xu,use_data ? x:knt,(size_t)nk*d*sizeof(double));
  yxindex=(int *)CALLOC((size_t)nk,sizeof(int));
  nu=Xd_strip(Xu,yxindex,nk,d);*nXu=nu;
  if (nu<k) {
    FREE(yxindex);
    error(_("A term has fewer unique covariate combinations than specified maximum degrees of freedom"));
  }
  pure_knot=nu==k;nuz=nu+M;

  /* Form the full TPS kernel E and polynomial side constraints T. */
  E=(double *)CALLOC((size_t)nu*nu,sizeof(double));
  T=(double *)CALLOC((size_t)nu*M,sizeof(double));
  pin=(int *)CALLOC((size_t)M*d,sizeof(int));
  gen_tps_poly_powers(pin,&M,&m,&d);
  tpsE(E,Xu,nu,m,d);tpsT(T,Xu,nu,d,M,pin);
  qr=(double *)CALLOC((size_t)k*M,sizeof(double));
  tau=(double *)CALLOC((size_t)M,sizeof(double));
  memset(UZ,0,(size_t)nuz*k*sizeof(double));
  memset(S,0,(size_t)k*k*sizeof(double));

  if (pure_knot) {
    /* Use the full radial basis, so the constraint matrix is simply T'. */
    for (j=0;j<M;j++) for (i=0;i<k;i++) qr[i + (ptrdiff_t)k*j]=T[i + (ptrdiff_t)nu*j];
    for (i=0;i<k;i++) UZ[i + (ptrdiff_t)nuz*i]=1.0;
    memcpy(S,E,(size_t)k*k*sizeof(double));
  } else {
    /* Truncate E to its k largest magnitude eigenpairs. Rlanczos accumulates
       eigenvectors into U, so U must initially be zero, as supplied by CALLOC. */
    U=(double *)CALLOC((size_t)nu*k,sizeof(double));
    v=(double *)CALLOC((size_t)k,sizeof(double));
    kk=k;
    nk=nu; /* Rlanczos returns the iteration count in its n argument. */
    Rlanczos(E,U,v,&nk,&kk,&minus,&tol,&one);
    /* Store the transpose of A=T'U, the constraints in truncated coordinates. */
    F77_CALL(dgemm)(&trans,&notrans,&k,&M,&nu,&alpha,U,&nu,T,&nu,
                    &beta,qr,&k FCONE FCONE);
    for (j=0;j<k;j++) {
      memcpy(UZ + (ptrdiff_t)nuz*j,U + (ptrdiff_t)nu*j,(size_t)nu*sizeof(double));
      S[j + (ptrdiff_t)k*j]=v[j];
    }
  }
  FREE(E);E=NULL; /* The radial penalty is now stored in S. */

  /* To obtain A Q=[0,B], factor J A'=Qr R, where J reverses k coordinates.
     Then Q=J Qr J, since A J Qr J=R'J has its first k-M columns zero.
     Consequently Z is formed by the first k-M columns of Q. qr and tau
     retain its reflectors for constructing UZ, X and S without storing Q. */
  tprs_reverse(qr,k,M,k,1);
  F77_CALL(dgeqrf)(&k,&M,qr,&k,tau,&work1,&lwork,&info);
  if (info) goto cleanup;
  lwork=(int)work1;work=(double *)CALLOC((size_t)lwork,sizeof(double));
  F77_CALL(dgeqrf)(&k,&M,qr,&k,tau,work,&lwork,&info);
  if (info) goto cleanup;
  FREE(work);work=NULL;
  lapack="dormqr";

  /* Construct the full coefficient map: radial block U Z and a separate
     identity block for the M unpenalized polynomial coefficients. The top
     block has nu rows but leading dimension nuz, allowing the appended rows. */
  info=tprs_qmult(UZ,nu,k,nuz,qr,k,M,tau,0,0);
  if (info) goto cleanup;
  for (j=k-M;j<k;j++) memset(UZ + (ptrdiff_t)nuz*j,0,(size_t)nu*sizeof(double));
  for (i=0;i<M;i++) UZ[nu+i + (ptrdiff_t)nuz*(k-M+i)]=1.0;

  if (use_data && !pure_knot) {
    /* At data-derived knots, E U=U diag(v) supplies the radial design block
       directly. Append T, then undo duplicate removal and restore data order. */
    X1=(double *)CALLOC((size_t)nu*k,sizeof(double));
    for (j=0;j<k;j++) for (i=0;i<nu;i++) X1[i + (ptrdiff_t)nu*j]=U[i + (ptrdiff_t)nu*j]*v[j];
    info=tprs_qmult(X1,nu,k,nu,qr,k,M,tau,0,0);
    if (info) goto cleanup;
    memcpy(X1 + (ptrdiff_t)nu*(k-M),T,(size_t)nu*M*sizeof(double));
    for (j=0;j<k;j++) for (i=0;i<n;i++) X[i + (ptrdiff_t)n*j]=X1[yxindex[i] + (ptrdiff_t)nu*j];
  } else {
    /* For supplied knots, or a full basis without an eigendecomposition,
       evaluate the full TPS at each datum and map its basis values through
       UZ. Write the row b'UZ directly into X using stride n between columns. */
    b=(double *)CALLOC((size_t)nuz,sizeof(double));
    xc=(double *)CALLOC((size_t)d,sizeof(double));
    w=eta_const(m,d);
    for (i=0;i<n;i++) {
      for (j=0;j<d;j++) xc[j]=x[i + (ptrdiff_t)n*j];
      tps_basis(b,Xu,nu,xc,d,m,M,pin,w);
      F77_CALL(dgemv)(&trans,&nuz,&k,&alpha,UZ,&nuz,b,&one,&beta,X+i,&n FCONE);
    }
  }

  /* Transform the radial penalty by Q'SQ. Only the leading k-M directions
     are fitted as radial terms; polynomial terms have exactly zero penalty. */
  info=tprs_qmult(S,k,k,k,qr,k,M,tau,0,0);
  if (info) goto cleanup;
  info=tprs_qmult(S,k,k,k,qr,k,M,tau,1,1);
  if (info) goto cleanup;
  for (j=k-M;j<k;j++) for (i=0;i<k;i++) S[i + (ptrdiff_t)k*j]=S[j + (ptrdiff_t)k*i]=0.0;

  /* Normalize the columns of X to unit RMS, applying the same coefficient
     transformation to UZ and to both rows and columns of S: XW, UZW, WSW. */
  for (i=0;i<k;i++) {
    w=sqrt((double)n)/F77_CALL(dnrm2)(&n,X + (ptrdiff_t)n*i,&one);
    F77_CALL(dscal)(&n,&w,X + (ptrdiff_t)n*i,&one);
    F77_CALL(dscal)(&nuz,&w,UZ + (ptrdiff_t)nuz*i,&one);
    F77_CALL(dscal)(&k,&w,S + (ptrdiff_t)k*i,&one);
    F77_CALL(dscal)(&k,&w,S+i,&k);
  }

cleanup:
  /* Both successful completion and LAPACK failures release the working
     arrays here. Optional arrays are allocated only on their relevant path. */
  FREE(yxindex);FREE(pin);FREE(T);FREE(qr);FREE(tau);
  if (E) FREE(E);
  if (U) FREE(U);
  if (v) FREE(v);
  if (work) FREE(work);
  if (X1) FREE(X1);
  if (b) FREE(b);
  if (xc) FREE(xc);
  if (info) error(_("LAPACK routine %s failed: error code %d"),lapack,info);
}

void construct_tprs(double *x,int *d,int *n,double *knt,int *nk,int *m,int *k,double *X,double *S,
                    double *UZ,double *Xu,int *nXu,double *C)
/* R interface for constructing the TPS regression problem

                   ||X p_k - y||^2 + lambda p_k'S p_k.

   Inputs x and knt contain n by d observation covariates and nk by d knot
   locations, each stored one column after another. Use data locations when
   nk<k. m is the derivative order of the penalty, using the smallest order
   with 2*m>d+1 when 2*m<=d; M=choose(m+d-1,d) is the polynomial null-space
   dimension. The requested basis size k must exceed M. Covariates and knots
   must already be centered using the same shifts if centering is required.

   The caller supplies X (n by k), S (k by k), UZ (at least (nXu+M) by k),
   Xu (at least nXu by d) and C (length k). On return nXu gives the number of
   distinct selected knots, Xu contains their sorted coordinates, and
   p=UZ*p_k gives the full radial and polynomial TPS coefficients. UZ and Xu
   are packed with leading dimensions nXu+M and nXu, respectively. Before
   nXu is known, size their buffers using the selected knot count as an upper
   bound. C contains the column sums of X, so C*p_k=0 imposes a sum-to-zero
   constraint on fitted spline values. X, S and UZ include the column scaling
   that gives each column of X unit RMS. Inputs and their dimensions are
   unchanged, except for the output nXu. */
{ int i,j;
  tprs_setup(x,knt,*m,*d,*n,*k,X,S,UZ,Xu,nXu,*nk);
  /* Form the identifiability constraint in the scaled regression basis. */
  for (j=0;j<*k;j++) {
    C[j]=0.0;
    for (i=0;i<*n;i++) C[j]+=X[i + (ptrdiff_t)*n*j];
  }
}

void predict_tprs(double *x, int *d,int *n,int *m,int *k,int *M,double *Xu,int *nXu,
                  double *UZ,double *by,int *by_exists,double *X)
/* Construct the prediction matrix for a fitted TPS regression basis.
   x is an n by d matrix of prediction covariates, centered with the same
   shifts used during construction. m is the penalty order and M is the
   dimension of its full polynomial null space, including the constant.
   If 2*m<=d, m is reset in place to the smallest order with 2*m>d+1.

   Xu is the nXu by d matrix of distinct knots, and UZ is the (nXu+M) by k
   coefficient map from construction. Their leading dimensions must be nXu
   and nXu+M. The k reduced coefficients give full TPS coefficients UZ*p_k,
   so a row of the prediction matrix is b(x)'UZ, where b(x) contains the
   nXu radial basis values followed by the M polynomial basis values.

   The caller supplies the n by k output X. If by_exists!=0, also supply n
   observation-specific multipliers in by: row i of X is multiplied by by[i].
   Otherwise by is unused. A zero multiplier gives an exactly zero row and
   avoids evaluating the full basis. All matrices use column-major storage.
   Apart from the optional reset of m, only X is modified; local working
   arrays and polynomial powers are allocated and freed within this routine.
*/
{ double *b,by_mult,*xx,*a,*xp,*xxp,*xxp1,*xp1,*Xp,alpha=1.0,beta=0.0,*Xup,*Xup1,r,z,*pb,
         eta0;
  int i,j,l,kk,one=1,nobsM,*pin; 
  const char trans='T'; 

  if (2 * *m <= *d && *d > 0) { *m = 0;while ( 2 * *m < *d+2) (*m)++;} 
  /* get null space polynomial powers */
  pin=(int *)CALLOC((size_t) (*M * *d),sizeof(int)); 
  gen_tps_poly_powers(pin, M, m, d);
  eta0 = eta_const(*m,*d);

  nobsM = *nXu + *M;
  b=(double *)CALLOC((size_t)nobsM,sizeof(double));
  a=(double *)CALLOC((size_t)*k,sizeof(double));
  xx=(double*)CALLOC((size_t) *d,sizeof(double));
  for (Xp=X,xp=x,i=0;i< *n;i++,xp++,Xp++) 
  { if (*by_exists) by_mult=by[i]; else by_mult=1.0;
    if (by_mult==0.0) {         /* then don't waste flops on calculating stuff that will only be zeroed */
      for (xxp=Xp,j=0;j < *k;j++,xxp+= *n) *xxp = 0.0; 
    } else {                   /* proceed as normal */
      for (xxp=xx,xxp1=xx + *d,xp1=xp;xxp < xxp1;xxp++,xp1 += *n) *xxp = *xp1; /*xx[j]=x[j * *n + i];*/
      /* evaluate radial basis */    
      for (Xup=Xu,Xup1=Xu+*nXu,pb=b;Xup<Xup1;Xup++,pb++) { /* work through unique original locations */
        r=0.0;
        for (xxp=xx,xxp1=xx + *d,xp1=Xup;xxp<xxp1;xxp++,xp1+= *nXu) { z = *xp1 - *xxp;r += z*z;}
        /* r = sqrt(r); */ /* eta set up to expect squared dist */ 
        *pb = fast_eta(*m,*d,r,eta0);
      } 
      /* now deal with null space */
      for (l=0;l< *M;l++,pb++) { /* work through null space */
        r=1.0;
        for (j=0;j<*d;j++) for (kk=0;kk<pin[l + *M * j];kk++)  r *= xx[j];
        *pb = r; 
      } 
      F77_CALL(dgemv)(&trans,&nobsM,k,&alpha,UZ,&nobsM, b, &one,&beta, a, &one FCONE); /* BLAS call for (UZ)'b */
      if (*by_exists)
      for (xp1=Xp,xxp=a,xxp1=a + *k;xxp<xxp1;xxp++,xp1+= *n) *xp1 = *xxp * by_mult; 
      else 
      for (xp1=Xp,xxp=a,xxp1=a + *k;xxp<xxp1;xxp++,xp1+= *n) *xp1 = *xxp;
      
    }
  }
  FREE(b);FREE(a);
  FREE(xx);FREE(pin);
}





/******************************************************************************************/
/* Update log                                                                             

25/8/2001 - tprs_setup modified for enhanced numerical stability.

31/10/2001 - tprs_setup modified - there are d+1 -ve eigenvalues of E not M!! 

2/11/2001 - default_null_space_dimension replaced with null_space_dimension, which allows user 
            to select m, but uses default dimension if 2m>d not satisfied.

11/2/2002 - tprs_setup now retains the largest magnitude eigen-vectors irrespective of sign
            this was not correctly handled previously: -ve's were always kept, due to an
            error in the original tprs optimality derivation.
2-3/2002  - tprs_setup modified to allow knot based tprs bases - pure knot based or knot
            and then eigen are both allowed.
6/5/2002  - bug fix: full spline bases failed - part of tprs_setup treated them as knot based
            and part as eigen-based - resulted in seg fault.
3/10/2002 - tps_g() has a fix so that if told to clear up before having anything to clear up,
            it doesn't write all sorts of things to un-allocated memory. Many thanks to Luke 
            Tierney for finding this. 
3/10/2002 - tprs_setup now tells tps_g() to clear up before returning
1/11/2005 - eta() constants `wrong' for odd d: fixed.
*/






