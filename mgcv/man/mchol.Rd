\name{mchol}
\alias{mchol}
%- Also NEED an `\alias' for EACH other topic documented here.
\title{Sparse \code{chol} function}
\description{A wrapper for the \code{Cholesky} function from the \code{Matrix} package that produces the sparse pivoted Cholesky factor of a positive definite matrix, and returns the pivot vector for this as an attribute. The \code{Matrix} package \code{chol} function no longer returns the pivots. 
}

\usage{
mchol(A,cache=NULL)
}
\arguments{
\item{A}{A sparse matrix suitable for passing to \code{Cholesky} function from the \code{Matrix} package.}
\item{cache}{if \code{"t"} or \code{"T"} returns the transpose of the returned matrix as \code{"t"} attribute, if \code{"full"} returns the underlying \code{Cholesky} factorization object as \code{"full"} attribute (no point having both!).}
}

\value{
If \code{A} is positive definite then the upper triangular Cholesky factor matrix, with \code{"pivot"} attribute and \code{"rank"} attribute which is the dimension of \code{A}. May have other attributes as specified by \code{cache} argument. Otherwise \code{-1} with \code{"rank"} attribute \code{-1}.
}

\details{The \code{Matrix} version of \code{chol} performs sparse Cholesky decomposition with sparsity maintaining pivoting, but no longer returns the pivot vector, rendering the returned factor useless for many purposes. This wrapper function simply fixes this. It also ensures that there are no numerical zeroes below the leading diagonal (not the default behaviour of \code{expand1}, which can put some numerical zeroes there, in place of structural ones, at least at version 1.6-5). Calls \code{chol(A,pivot=TRUE)} if \code{A} inherits from class \code{matrix}. For many, but not all, purposes it is better to use \code{Cholesky} directly.
}

%- maybe also `usage' for other objects documented here.

\author{ Simon N. Wood  \email{simon.wood@r-project.org}
}


\examples{
library(mgcv)
## A sparse +ve def matrix
u <- sample(1:100,10)*.001
x <- i <- j <- 1:10
ii <- sample(1:10,10,replace=TRUE);
jj <- sample(1:10,10,replace=TRUE)
x <- c(x,u,u);
i <- c(i,ii,jj)
j <- c(j,jj,ii)
A <- Matrix::sparseMatrix(i=i,j=j,x=x)
R <- mchol(A)
piv <- attr(R,"pivot")
range(crossprod(R)-A[piv,piv])
## Solve Ax=z...
z <- runif(10)
x0 <- solve(A,z) ## as built in
## using R...
x <- z; x[piv] <- solve(R,solve(Matrix::t(R),z[piv]))
range(x-x0)

i <- sample(1:5,10,replace=TRUE)
j <- sample(1:10,10,replace=TRUE)
u <- sample(1:100,10)*.001
A <- crossprod(Matrix::sparseMatrix(i=i,j=j,x=u))
mchol(A)
Matrix::diag(A) <- Matrix::diag(A) + .1 ## make +ve def
mchol(A)
}
\keyword{models} \keyword{regression}%-- one or more ..


