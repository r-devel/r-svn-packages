/* Source code for mgcv.dll/.so multiple smoothing parameter estimation code,
suitable for interfacing to R 

Copyright (C) 2000-2026 Simon N. Wood  simon.wood@r-project.org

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
USA. */

#include <R.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "tprs.h"
#include "mgcv.h"
#include "general.h"

static int getD(double *D,const double *h,int n,int nak)

/* Form the n by n matrix D mapping cubic spline values at the knots to
   first derivatives at the knots: if y contains the knot values, D*y gives
   their gradients. h contains the n-1 positive knot spacings. Both D and
   the underlying linear system use column-major storage with leading
   dimension n; the caller supplies D, which is overwritten in full.

   Continuity of the second derivative at each interior knot implies

      h[i] d[i-1] + 2(h[i-1]+h[i]) d[i] + h[i-1] d[i+1]
        = 3(h[i] (y[i]-y[i-1])/h[i-1]
            + h[i-1] (y[i+1]-y[i])/h[i]),

   where d[i] is the first derivative at knot i. Divide each interior
   equation by h[i-1]+h[i] to obtain a tridiagonal system T*d=B*y, with
   diagonal entries 2. Then D is the solution of T*D=B, with n right hand
   sides. Solving this system directly avoids forming an inverse of T.

   If nak==0, use natural boundary conditions (zero second derivative) at
   both ends. Otherwise impose a not-a-knot condition at the first interior
   knot and a natural condition at the final knot. For two knots use a
   straight line; for a single knot use a constant.

   Only D is modified. LAPACK dgtsv overwrites the three diagonals and the
   right hand sides, returning D in place of B. Its info code is returned
   to the caller, with zero indicating success. All working arrays are
   allocated with CALLOC and freed before returning, including on failure.
*/
{ int i,info;
  double *dl,*diag,*du;
  memset(D,0,(size_t)n*n*sizeof(double));
  if (n==1) return 0;
  if (n==2) {
    D[0]=D[1]=-1.0/h[0];D[2]=D[3]=1.0/h[0];
    return 0;
  }

  /* Store just the three non-zero diagonals of the continuity system T. */
  dl=(double *)CALLOC((size_t)(n-1),sizeof(double));
  diag=(double *)CALLOC((size_t)n,sizeof(double));
  du=(double *)CALLOC((size_t)(n-1),sizeof(double));
  for (i=0;i<n;i++) diag[i]=2.0;
  for (i=1;i<n-1;i++) {
    dl[i-1]=h[i]/(h[i-1]+h[i]);
    du[i]=1.0-dl[i-1];
    D[i + (ptrdiff_t)n*(i-1)]=-3.0*dl[i-1]/h[i-1];
    D[i + (ptrdiff_t)n*(i+1)]=3.0*du[i]/h[i];
    D[i + (ptrdiff_t)n*i]=-(D[i + (ptrdiff_t)n*(i+1)]+D[i + (ptrdiff_t)n*(i-1)]);
  }

  /* Complete the two endpoint equations. Natural conditions give
     2*d[0]+d[1]=3*(y[1]-y[0])/h[0], and its right-end counterpart. */
  if (!nak) {
    du[0]=1.0;D[0]=-3.0/h[0];D[n]=-D[0];
  } else {
    du[0]=2.0*(h[0]+h[1])/h[1];
    D[0]=-2.0*(3.0*h[0]+2.0*h[1])/(h[0]*(h[0]+h[1]));
    D[(ptrdiff_t)n*2]=2.0*h[0]*h[0]/(h[1]*h[1]*(h[0]+h[1]));
    D[n]=-D[0]-D[(ptrdiff_t)n*2];
  }
  dl[n-2]=1.0;
  D[n-1 + (ptrdiff_t)n*(n-2)]=-3.0/h[n-2];
  D[n-1 + (ptrdiff_t)n*(n-1)]=-D[n-1 + (ptrdiff_t)n*(n-2)];

  /* Solve T*D=B for all n columns together; D holds B on entry. */
  F77_CALL(dgtsv)(&n,&n,dl,diag,du,D,&n,&info);
  FREE(dl);FREE(diag);FREE(du);
  return info;
}

static int MonoCon(double *A,double *b,const double *x,int n,int control,
                   double lower,double upper)

/* Construct sufficient linear constraints A*y >= b for monotonicity of the
   natural cubic spline interpolating the n points (x[i],y[i]). x contains
   the strictly increasing knot locations; y will be the vector of spline
   coefficients when the constraints are used in a fit. n must be at least
   two. The optional lower and upper bounds apply to the whole spline on
   the knot interval, since a monotone spline attains its extrema at the
   endpoints.

   control = 4*up + 2*lo + hi, where each flag is zero or one:
   up  - one for an increasing spline, zero for a decreasing spline;
   lo  - one to impose the lower bound, zero to omit it;
   hi  - one to impose the upper bound, zero to omit it.
   lower and upper are referenced only when their corresponding flags are set.

   With ni=n-1 intervals, A has nr=4*ni+lo+hi rows and n columns, stored
   with leading dimension nr. b has length nr. Both output arrays belong
   to the caller and need not be initialized. x is unchanged.

   For an increasing spline, let g[i]=(y[i+1]-y[i])/h[i] be the interval
   secant slope and d=D*y the knot gradients. Four blocks of ni constraints
   enforce d[i]<=3*g[i], d[i+1]<=3*g[i], y[i+1]>=y[i] and d[i]>=0. The last
   knot gradient is non-negative as a consequence of the natural endpoint
   equation and the preceding inequalities. These are sufficient conditions
   for a non-negative derivative throughout each cubic segment. Reversing
   all four inequalities gives decreasing splines. Bounds add rows selecting
   the appropriate endpoint values after these four monotonicity blocks.

   The local knot spacings and gradient map use CALLOC/FREE. Return the
   LAPACK info code from getD, freeing local storage before any error can
   be reported by the calling interface routine.
*/
{ int i,j,ni=n-1,nr,up,lo,hi,info;
  double sign,c,*h,*D;
  up=control/4;lo=(control%4)/2;hi=control%2;
  sign=up ? -1.0:1.0;
  nr=4*ni+lo+hi;

  /* Map values at the knots to gradients under natural end conditions. */
  h=(double *)CALLOC((size_t)ni,sizeof(double));
  D=(double *)CALLOC((size_t)n*n,sizeof(double));
  for (i=0;i<ni;i++) h[i]=x[i+1]-x[i];
  info=getD(D,h,n,0);
  if (info) { FREE(D);FREE(h);return info; }

  /* Fill the four interval constraint blocks, converting each derivative
     or secant-slope condition to a row acting directly on the knot values. */
  memset(A,0,(size_t)nr*n*sizeof(double));
  memset(b,0,(size_t)nr*sizeof(double));
  for (j=0;j<n;j++) for (i=0;i<ni;i++) {
    c=(j==i) ? 3.0/h[i] : ((j==i+1) ? -3.0/h[i]:0.0);
    A[i + (ptrdiff_t)nr*j]=(D[i + (ptrdiff_t)n*j]+c)*sign;
    A[i+ni + (ptrdiff_t)nr*j]=(D[i+1 + (ptrdiff_t)n*j]+c)*sign;
    A[i+2*ni + (ptrdiff_t)nr*j]=(j==i) ? sign : ((j==i+1) ? -sign:0.0);
    A[i+3*ni + (ptrdiff_t)nr*j]=-D[i + (ptrdiff_t)n*j]*sign;
  }

  /* Monotonicity places the minimum and maximum at opposite endpoints.
     Keep the lower and upper bounds in separate rows when both are present. */
  if (lo) {
    A[4*ni + (ptrdiff_t)nr*(up ? 0:ni)]=1.0;
    b[4*ni]=lower;
  }
  if (hi) {
    A[4*ni+lo + (ptrdiff_t)nr*(up ? ni:0)]=-1.0;
    b[4*ni+lo]=-upper;
  }
  FREE(D);FREE(h);
  return 0;
}


void getFS(double *x,int n,double *S,double *F) {
/* x contains ascending knot sequence for a cubic regression spline
   Routine finds wigglness penalty S and F such that F' maps function 
   values at knots to second derivatives. See Wood 2006 section 4.1.2.
   F and S are n by n. F is F' in 4.1.2 notation.
*/
  double *D,*ldB,*sdB,*h,*Di,*Di1,*Di2,*Fp,*Sp,a,b,c;
  int i,j,n1,n2;
  /* create knot spacing vector h */
  h = (double *)CALLOC((size_t)(n-1),sizeof(double));
  for (i=1;i<n;i++) h[i-1] = x[i]-x[i-1];

  /* create n-2 by n matrix D: D[i,i] = 1/h[i], D[i,i+1] = -1/h[i]-1/h[i+1]
     D[i,i+2] = 1/h[i+1], for i=0..(n-3). D is n-2 by n. */
  D = (double *)CALLOC((size_t)(n*(n-2)),sizeof(double));
  n1 = n-1;n2=n-2;
  for (Di=D,Di1=D+n2,Di2=Di1+n2,i=0;i<n2;i++,Di+=n1,Di1+=n1,Di2+=n1) {
    *Di = 1/h[i];*Di2 = 1/h[i+1];*Di1 = - *Di - *Di2;
  }
  /* create leading diagonal of B*/
  ldB = (double *)CALLOC((size_t)(n2),sizeof(double));
  for (i=0;i<n2;i++) ldB[i] = (h[i]+h[i+1])/3;
  sdB = (double *)CALLOC((size_t)(n2-1),sizeof(double));
  for (i=1;i<n2;i++) sdB[i-1] = h[i]/6;
  /* Now find B^{-1}D using LAPACK routine DPTSV (result in D) */
  F77_CALL(dptsv)(&n2,&n,ldB,sdB,D,&n2,&i);

  /* copy B^{-1}D into appropriate part of F */
  Di=D;
  for (i=0;i<n;i++) {
    Fp = F+i; /* point to row i of F */
    *Fp=0.0;Fp+=n;
    /* col i of D copied to row i of F */
    for (j=0;j<n2;j++,Fp+=n,Di++) *Fp = *Di; 
    *Fp=0.0;
  }

  /* now create D'B^{-1}D efficiently */
  a = 1/h[0];  /* row 0 */
  for (Sp=S,Di=D,i=0;i<n;i++,Sp+=n,Di+=n2) *Sp = *Di * a;
  if (n>3) {
    a = -1/h[0] - 1/h[1];b = 1/h[1]; /* row 1 */
    for (Sp=S+1,Di1=D+1,Di=D,i=0;i<n;i++,Sp+=n,Di+=n2,Di1+=n2) *Sp = *Di * a + *Di1 * b;
    for (j=2;j<n2;j++) { /* rows 2 to n-3 */
      a = 1/h[j-1];c = 1/h[j];b = -a -c; 
      for (Sp=S+j,Di=D+j-2,Di1 = D +j-1,Di2=D + j,i=0;i<n;i++,Sp+=n,Di+=n2,Di1+=n2,Di2+=n2) 
        *Sp = *Di * a + *Di1 * b + *Di2 * c;
    }
    j = n2; /* n-2 */
    a = 1/h[j-1]; b = -1/h[j-1] - 1/h[j]; /* row n-2 */
    for (Sp=S+n2,Di1=D+n2-1,Di=D+n2-2,i=0;i<n;i++,Sp+=n,Di+=n2,Di1+=n2) *Sp = *Di * a + *Di1 * b;
  } else { /* D' has only one column */
    a = -1/h[0] - 1/h[1]; 
    for (Sp=S+1,Di=D,i=0;i<n;i++,Sp+=n,Di+=n2) *Sp = *Di * a;
  }
  j = n2;
  a = 1/h[j]; /* row n-1 */
  for (Sp=S+n1,Di=D+n2-1,i=0;i<n;i++,Sp+=n,Di+=n2) *Sp = *Di * a;

  FREE(ldB);FREE(sdB);FREE(h);FREE(D);
} /* end of getFS*/


void crspl(double *x,int *n,double *xk, int *nk,double *X,double *S, double *F,int *Fsupplied) {
/* Routine to compute model matrix and optionally penalty matrix for cubic regression spline.
   * nk knots are supplied in an increasing sequence in xk. 
   * n data are in x (arbitrary order).
   * If Fsupplied!=0 then F' is matrix mapping function values at knots to second derivs,
     otherwise F and the penalty matrix S are computed and returned, along with X.         
*/
  int i,j=0,k,extrapolate,jup,jmid;
  double xlast=0.0,h=0.0,xi,kmax,kmin,ajm,ajp,cjm,cjp,*Fp,*Fp1,*Xp,xj,xj1,xik;
  if (! *Fsupplied) getFS(xk,*nk,S,F);
  kmax = xk[*nk-1];kmin = xk[0];
  for (i=0;i<*n;i++) { /* loop through x */
    xi = x[i];extrapolate=0;
    /* find interval containing x[i] */
    if (xi < kmin||xi>kmax) {
      extrapolate=1;
    } else if (i>0 && fabs(xlast-xi) < 2*h) { /* use simple direct search */
      while (xi <= xk[j] && j > 0) j--;
      while (xi > xk[j+1] && j < *nk-2) j++;
      /* next line should not be needed, except under dodgy use of 
         fpu registers during optimization... */
      if (j<0) j=0;
      if (j > *nk-2) j = *nk - 2; 
      /* now xk[j] <= x[i] <= xk[j+1] */ 
    } else { /* bisection search required */ 
      j=0;jup=*nk-1;
      while (jup-j>1) {
        jmid = (jup+j) >> 1; /* a midpoint */
        if (xi > xk[jmid]) j = jmid; else jup = jmid;
      }
      /* now xk[j] <= x[i] <= xk[j+1] */ 
    } /* end of bisection */
    
    /* knot interval containing x[i] now known. Compute spline basis */ 
    if (extrapolate) { /* x[i] is outside knot range */
      if (xi<kmin) {
        j = 0;
        h = xk[1] - kmin;
        xik = xi - kmin;
        cjm = -xik*h/3;
        cjp = -xik*h/6;
        Xp = X + i; /* ith row of X */
        for (Fp = F,Fp1 = F + *nk,k=0;k < *nk;k++,Xp += *n,Fp++,Fp1++) *Xp = cjm * *Fp + cjp * *Fp1 ;
        X[i] += 1 - xik/h;
        X[i + *n] += xik/h;
      } else { /* xi>kmax */
        j = *nk-1;
        h = kmax - xk[j-1];
        xik = xi - kmax;
        cjm= xik*h/6;
        cjp = xik*h/3;
        Xp = X + i; /* ith row of X */
        for (Fp1 = F+ j * *nk,Fp = Fp1 - *nk,k=0;k < *nk;k++,Xp += *n,Fp++) 
             *Xp = cjm * *Fp + cjp * *Fp1  ;
        X[i + *n * (*nk-2)] += - xik/h;
        X[i + *n * (*nk-1)] += 1+ xik/h;
      }
    } else { /* routine evaluation */
      xj = xk[j];xj1=xk[j+1];
      h = xj1-xj; /* interval width */
      ajm = (xj1 - xi);ajp = (xi-xj);
      cjm = (ajm*(ajm*ajm/h - h))/6;
      cjp = (ajp*(ajp*ajp/h - h))/6;
      ajm /= h;ajp /= h;
      
      Xp = X + i; /* ith row of X */

      for (Fp = F+ j * *nk, Fp1 = F+(j+1)* *nk,k=0;k < *nk;k++,Xp += *n,Fp++,Fp1++) 
        *Xp = cjm * *Fp + cjp * *Fp1;

      Xp = X + i + j * *n;
      *Xp += ajm; Xp += *n; *Xp += ajp;
    } 
    /* basis computation complete */
    xlast=xi;
  }

} /* end crspl */



void MinimumSeparation(double *x,int *n, int *d,double *t,int *m,double *dist) {
/* For each of n ppoints point x[i,] calculates the minimum Euclidian distance 
   to a point in m by d matrix t. These distances are stored in dist. 
*/
  int one=1,*ni;
  kdtree_type kd;
  kd_tree(t,m,d,&kd); /* build kd tree for target points */
  ni = (int *)CALLOC((size_t)*n,sizeof(int));
  k_newn_work(x,kd,t,dist,ni,n,m,d,&one);
  FREE(ni);
  free_kdtree(kd);
}




void RuniqueCombs(double *X,int *ind,int *r, int *c)

/* Find the distinct rows of the r by c column-major matrix X, for example
   to count distinct covariate locations before constructing a spline basis.
   On return *r is the number of distinct rows, packed in increasing
   lexicographic order in the first *r*c entries of X with leading dimension
   *r. The caller supplies ind of length equal to the original row count:
   ind[i] is the zero-based output row corresponding to original row i.
   The column count *c is unchanged; trailing entries of X are unspecified. */

{ *r=Xd_strip(X,ind,*r,*c);
}


void RMonoCon(double *Ad,double *bd,double *xd,int *control,double *lower,double *upper,int *n)
/* R interface for natural cubic spline monotonicity and bound constraints.
   xd contains n strictly increasing knot locations; the spline coefficients
   are its function values at those locations. Return Ad and bd such that
   Ad*y >= bd is sufficient for the requested monotonicity and bounds.

   control = 4*up+2*lo+hi, where up selects increase (one) or decrease (zero),
   and lo and hi select the optional lower and upper bounds. Only bounds
   selected by their flags are used. With nr=4*(n-1)+lo+hi, the caller must
   supply nr*n doubles for Ad and nr doubles for bd. Ad is column-major with
   leading dimension nr; the first four blocks of n-1 rows constrain cubic
   segments and any bound rows follow them. Outputs are overwritten in full.

   Input arrays and scalar arguments are unchanged. MonoCon allocates and
   frees its own working arrays, so this interface can report a LAPACK error
   after that storage has been released. The same output buffers can be
   passed directly to a constrained least-squares solver.
*/
{ int info;
  if (*n<2) error(_("at least two knots are needed to construct monotonicity constraints"));
  info=MonoCon(Ad,bd,xd,*n,*control,*lower,*upper);
  if (info) error(_("LAPACK routine %s failed: error code %d"),"dgtsv",info);
}
