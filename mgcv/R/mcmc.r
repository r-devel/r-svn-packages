## Simple post fit mcmc for mgcv.
## (c) Simon N. Wood (2020)

## some useful densities (require mgcv::rmvn)...

rmvt <- function(n,mu,V,df) {
## simulate multivariate t variates  
  y <- rmvn(n,mu*0,V)
  if (!is.matrix(y)) y <- matrix(y,nrow=n,dimnames=list(NULL,colnames(V)))
  v <- rchisq(n,df=df)
  y <- sqrt(df/v)*y
  if (is.matrix(mu)) y + mu else t(mu + t(y))
}

r.mvt <- function(n,mu,V,df) rmvt(n,mu,V,df)

mvn.center <- function(x,mu,p) {
## Center row-wise multivariate observations, checking dimensions before recycling.
  if (!is.matrix(x)) x <- matrix(x,nrow=1)
  if (ncol(x)!=p) stop("x has wrong number of columns")
  if (is.matrix(mu)) {
    if (!identical(dim(mu),dim(x))) stop("mu dimensions wrong")
    x - mu
  } else {
    if (length(mu)!=p) stop("mu dimensions wrong")
    sweep(x,2,mu,"-")
  }
}

dmvt <- function(x,mu,V,df,R=NULL) {
## multivariate t log density, one observation per row...
  if (is.null(R)) R <- chol(V)
  p <- nrow(R)
  z <- forwardsolve(t(R),t(mvn.center(x,mu,p)))
  k <- - sum(log(diag(R))) - p*log(df*pi)/2 + lgamma((df+p)/2) - lgamma(df/2)
  k - if (is.matrix(z)) (df+p)*log1p(colSums(z^2)/df)/2 else (df+p)*log1p(sum(z^2)/df)/2
}

d.mvt <- function(x,mu,V,df,R=NULL) dmvt(x,mu,V,df,R)

dmvn <- function(x,mu,V,R=NULL) {
## multivariate normal density mgcv:::rmvn can be used for generation 
  if (is.null(R)) R <- chol(V)
  p <- nrow(R)
  z <- forwardsolve(t(R),t(mvn.center(x,mu,p)))
  -sum(log(diag(R))) - log(2*pi)*p/2 - colSums(z^2)/2
}

## some functions to extract important components of joint density from
## fitted gam...

bSb <- function(b,beta=coef(b)) {
## evaluate penalty for fitted gam, possibly with new beta
  bSb <- 0
  sp <- if (is.null(b$full.sp)) b$sp else b$full.sp ## handling linked sp's
  S <- b$paraPen$S; off <- b$paraPen$off
  for (sm in b$smooth) for (Sj in sm$S) {
    S <- c(S,list(Sj))
    off <- c(off,sm$first.para)
  }
  for (k in seq_along(S)) {
    ii <- off[k] + seq_len(ncol(S[[k]])) - 1
    bSb <- bSb + sp[k]*sum(beta[ii]*(S[[k]]%*%beta[ii]))
  }
  bSb
} ## bSb

devg <- function(b,beta=coef(b),X=model.matrix(b)) {
## evaluate the deviance of a fitted gam given possibly new coefs, beta
## for general families this is simply -2*log.lik
  if (inherits(b$family,"general.family")) {
    -2*b$family$ll(b$y,X,beta,b$prior.weights,b$family,offset=b$offset)$l
  } else { ## exp or extended family
    eta <- X%*%beta + b$offset
    if (!is.null(b$family$valideta) && !isTRUE(b$family$valideta(eta))) return(Inf)
    mu <- b$family$linkinv(eta)
    if (any(!is.finite(mu)) ||
        (!is.null(b$family$validmu) && !isTRUE(b$family$validmu(mu)))) return(Inf)
    sum(b$family$dev.resids(b$y,mu,b$prior.weights))
  }
} ## devg

lpl <- function(b,beta=coef(b),X=model.matrix(b)) {
## log joint density for beta, to within uninteresting constants
  -(devg(b,beta,X)/b$sig2+bSb(b,beta)/b$sig2)/2
}

gam.mh <- function(b,ns=10000,burn=1000,t.df=40,rw.scale=.25,thin=1) {
## generate posterior samples for fitted gam using Metroplois Hastings sampler
## alternating fixed proposal and random walk proposal, both based on Gaussian
## approximation to posterior...
  if (inherits(b,"bam")) stop("not usable with bam fits")
  if (!is.null(b$call$H) || !is.null(b$call$min.sp) || !is.null(b$call$G))
    stop("gam.mh does not support fits made with H, min.sp or G")
  beta <- coef(b);Vb <- vcov(b)
  X <- model.matrix(b); burn <- max(0,burn)
  prog <- interactive();iprog <- 0
  di <- max(1,floor((ns+burn)/100))
  if (prog) prg <- txtProgressBar(min = 0, max = ns+burn, initial = 0,
                   char = "=",width = NA, title="Progress", style = 3)
  bp <- rmvt(ns+burn,beta,Vb,df=t.df) ## beta proposals
  bp[1,] <- beta ## Don't change this after density step!!
  lfp <- dmvt(bp,beta,Vb,df=t.df) ## log proposal density

  rw <- is.finite(rw.scale)&&rw.scale>0
  if (rw) {
    R <- chol(Vb) 
    step <- matrix(rmvn(ns+burn,beta*0,Vb*rw.scale),nrow=ns+burn) ## random walk steps
  }
  u <- runif(ns+burn);us <- runif(ns+burn) ## for acceptance check
  bs <- bp;j <- 1;accept <- rw.accept <- 0
  lpl0 <- lpl(b,bs[1,],X)
  if (!is.finite(lpl0)) stop("initial coefficients have non-finite log density")
  for (i in seq_len(ns+burn)[-1]) { ## MH loop
    ## first a static proposal...
    lpl1 <- lpl(b,bs[i,],X)
    if (is.finite(lpl1) && u[i] < exp(lfp[j]-lfp[i]+lpl1-lpl0)) {
      lpl0 <- lpl1;accept <- accept + 1
      j <- i ## row of bs containing last accepted beta
    } else bs[i,] <- bs[i-1,]
    ## now a random walk proposal...
    if (rw) {
      lpl1 <- lpl(b,bs[i,]+step[i,],X)
      if (is.finite(lpl1) && us[i] < exp(lpl1-lpl0)) { ## accept random walk step
        lpl0 <- lpl1;j <- i
        bs[i,] <- bs[i,] + step[i,]
	rw.accept <- rw.accept+1 
        lfp[i] <- dmvt(bs[i,],beta,Vb,df=t.df,R=R) ## have to update static proposal density
      }
    }  
    if (i==burn) accept <- rw.accept <- 0
    if (prog&&i%%di==0) setTxtProgressBar(prg, i)
  } ## MH loop
  if (burn>0) bs <- bs[-(1:burn),,drop=FALSE]
  if (thin>1) bs <- bs[seq(1,ns,by=thin),,drop=FALSE]
  if (prog) {
    setTxtProgressBar(prg, ns+burn);cat("\n")
    cat("fixed acceptance = ",accept/ns,"  RW acceptance = ",rw.accept/ns,"\n")
  }  
  list(bs=bs,rw.accept = rw.accept/ns,accept=accept/ns)
} ## gam.mh

