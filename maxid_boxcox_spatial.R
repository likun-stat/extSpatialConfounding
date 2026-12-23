# Standalone spatial extension, 21 December 2026.
# Core MCEM followed by k-means design, predictive tuning, and optional DML.

# Latent Box-Cox extension for the expPS spatial regression construction.
# Base R; alpha=1/2. Gaussian observation noise matches Nathan's power-link DGP.
# y_it = x_it' beta + c * h_gamma(B_it) + e_it, e_it ~ N(0, sigma^2),
# B = W^(1/alpha) %*% Z, Z_kt ~ expPS(1/2, theta_k), independently.
# h_gamma(b) = (b^gamma - 1)/gamma; h_0(b) = log(b).
# This is an experimental standalone fitter, not a replacement for the
# original Laplace-noise fitter or a reproduction of Nathan's DML simulation.
# Neither y nor the exposure is transformed. No response Box-Cox Jacobian
# belongs in this likelihood. The log-Z sampling Jacobian IS included.
# Fits approximate the observed-data likelihood by MCEM. A fixed iteration
# budget and an increase in a sampled Q function do not establish convergence.

maxid_boxcox <- function(logB, gamma) {
  if (length(gamma)!=1L || !is.finite(gamma)) stop("gamma must be finite")
  if (gamma==0) return(logB)
  expm1(gamma*logB)/gamma
}

.mbc_problem <- function(y,W,X=NULL) {
  y <- as.matrix(y); W <- as.matrix(W)
  if (!is.numeric(y) || !is.numeric(W) || any(!is.finite(y)) ||
      any(!is.finite(W)) || any(W<0) || nrow(y)!=nrow(W) ||
      any(dim(y)<1) || any(dim(W)<1) || any(rowSums(W)<=0) ||
      any(colSums(W)<=0)) stop("Finite y and nonnegative, covered W are required")
  n <- nrow(y); nt <- ncol(y); N <- n*nt
  if (is.null(X)) X <- matrix(1,N,1,dimnames=list(NULL,"intercept"))
  X <- as.matrix(X)
  if (!is.numeric(X) || nrow(X)!=N || !ncol(X) || any(!is.finite(X)) ||
      qr(X)$rank<ncol(X)) stop("X must have n*T rows and full column rank")
  if (is.null(colnames(X))) colnames(X) <- paste0("beta",seq_len(ncol(X)))
  A <- W^2 # Do not normalize these powered weights again.
  if (any(!is.finite(A)) || any(rowSums(A)<=0)) stop("Powered weights are invalid")
  list(y=y,W=W,A=A,X=X,qrX=qr(X),n=n,nt=nt,N=N,K=ncol(W))
}

.mbc_logposterior <- function(q,dat,par) {
  out <- rep(-Inf,dat$nt); logs <- matrix(NA_real_,dat$n,dat$nt)
  valid <- colSums(!is.finite(q)|q>700|q< -700)==0L
  if (any(valid)) {
    tt <- which(valid); z <- exp(q[,tt,drop=FALSE]); B <- dat$A%*%z
    good <- colSums(!is.finite(B)|B<=0)==0L
    tt <- tt[good]
    if (length(tt)) {
      logs[,tt] <- log(B[,good,drop=FALSE])
      location <- matrix(as.numeric(dat$X%*%par$beta),dat$n,dat$nt)
      res <- dat$y[,tt,drop=FALSE]-location[,tt,drop=FALSE]-
        par$cscale*maxid_boxcox(logs[,tt,drop=FALSE],par$gamma)
      # Prior on q = log Z: log f_Z(exp(q)) + q, up to fixed constants.
      out[tt] <- -colSums(res^2)/(2*par$sigma^2)-
        .5*colSums(q[,tt,drop=FALSE])-.25*colSums(exp(-q[,tt,drop=FALSE]))-
        colSums(par$theta*exp(q[,tt,drop=FALSE]))
    }
  }
  out[!is.finite(out)] <- -Inf
  list(value=out,logs=logs)
}

.mbc_initial_q <- function(dat,par) {
  location <- matrix(as.numeric(dat$X%*%par$beta),dat$n,dat$nt)
  q <- matrix(0,dat$K,dat$nt)
  for (tt in seq_len(dat$nt)) {
    objective <- function(x,gradient=FALSE) {
      z <- exp(x); B <- as.numeric(dat$A%*%z); logB <- log(B)
      res <- location[,tt]+par$cscale*maxid_boxcox(logB,par$gamma)-dat$y[,tt]
      if (!gradient) return(sum(res^2)/(2*par$sigma^2)+
        .5*sum(x)+.25*sum(exp(-x))+sum(par$theta*z))
      D <- sweep(sweep(dat$A,2,z,"*"),1,B,"/")
      J <- D*(par$cscale*exp(par$gamma*logB))
      as.numeric(crossprod(J,res))/par$sigma^2+.5-.25*exp(-x)+par$theta*z
    }
    opt <- optim(rep(0,dat$K),objective,function(x)objective(x,TRUE),
                 method="L-BFGS-B",lower=rep(-30,dat$K),upper=rep(30,dat$K),
                 control=list(maxit=150))
    if (!is.finite(opt$value)) stop("Latent initialization failed")
    q[,tt] <- opt$par
  }
  q
}

.mbc_metric <- function(dat,par,q) {
  lapply(seq_len(dat$nt),function(tt) {
    z <- exp(q[,tt]); B <- as.numeric(dat$A%*%z)
    D <- sweep(sweep(dat$A,2,z,"*"),1,B,"/")
    J <- D*(par$cscale*exp(par$gamma*log(B)))
    H <- crossprod(J)/par$sigma^2+
      diag(.25*exp(-q[,tt])+par$theta*z+1e-6,dat$K)
    chol2inv(chol(H))
  })
}

# Joint Gaussian random-walk proposals plus coordinate moves. Adaptation is
# confined to discarded warmup; the retained kernel has a fixed covariance.
.mbc_estep <- function(dat,par,q,ndraw,burn,thin=1L) {
  K <- dat$K; nt <- dat$nt; n <- dat$n
  covs <- .mbc_metric(dat,par,q)
  chols <- lapply(covs,function(v)t(chol(v)))
  scales <- rep(2.38/sqrt(K),nt)
  current <- .mbc_logposterior(q,dat,par)
  if (any(!is.finite(current$value))) stop("Invalid E-step initial state")
  logs <- array(0,c(n,nt,ndraw)); qs <- array(0,c(K,nt,ndraw))
  acc <- kept <- numeric(nt); moves <- 0L; draw <- 0L
  for (it in seq_len(burn+ndraw*thin)) {
    proposed <- q
    for (tt in seq_len(nt)) proposed[,tt] <- q[,tt]+
      scales[tt]*as.numeric(chols[[tt]]%*%rnorm(K))
    cand <- .mbc_logposterior(proposed,dat,par)
    take <- log(runif(nt))<cand$value-current$value
    take[is.na(take)] <- FALSE
    q[,take] <- proposed[,take,drop=FALSE]
    current$value[take] <- cand$value[take]
    current$logs[,take] <- cand$logs[,take,drop=FALSE]
    if (it<=burn) acc <- acc+take else {kept<-kept+take;moves<-moves+1L}
    if (it%%5L==0L) for (k in seq_len(K)) {
      proposed <- q
      proposed[k,] <- q[k,]+rnorm(nt,sd=vapply(covs,function(v)sqrt(v[k,k]),0.0))
      cand <- .mbc_logposterior(proposed,dat,par)
      take <- log(runif(nt))<cand$value-current$value
      take[is.na(take)] <- FALSE
      q[,take] <- proposed[,take,drop=FALSE]
      current$value[take] <- cand$value[take]
      current$logs[,take] <- cand$logs[,take,drop=FALSE]
    }
    if (it<=burn && it%%50L==0L) {
      scales <- pmax(.03,pmin(10,scales*exp(acc/50-.234)))
      acc[] <- 0
    }
    if (it>burn && (it-burn)%%thin==0L) {
      draw <- draw+1L; logs[,,draw] <- current$logs; qs[,,draw] <- q
    }
  }
  list(q=q,logs=logs,qdraws=qs,
       meanZ=rowMeans(matrix(exp(qs),K,nt*ndraw)),acceptance=kept/moves)
}

# Exact regression/scale minimizer of the sampled Gaussian Q at fixed gamma.
# Use E[h(B)^2], not E[h(B)]^2: latent uncertainty belongs in the M-step.
.mbc_profile <- function(gamma,dat,logs,c_bounds) {
  H <- matrix(maxid_boxcox(logs,gamma),dat$N)
  if (any(!is.finite(H))) return(list(sse=Inf))
  hbar <- rowMeans(H); by <- qr.coef(dat$qrX,as.vector(dat$y))
  bh <- qr.coef(dat$qrX,hbar); xbh <- as.numeric(dat$X%*%bh)
  den <- sum(rowMeans((H-xbh)^2))
  if (!is.finite(den) || den<=0) return(list(sse=Inf))
  cscale <- sum((as.vector(dat$y)-as.numeric(dat$X%*%by))*hbar)/den
  cscale <- max(c_bounds[1],min(c_bounds[2],cscale))
  beta <- by-cscale*bh
  sse <- sum(rowMeans((as.vector(dat$y)-as.numeric(dat$X%*%beta)-cscale*H)^2))
  list(sse=sse,beta=beta,cscale=cscale,gamma=gamma)
}

.mbc_mstep <- function(dat,old,e,gamma_bounds,c_bounds,estimate_gamma,
                       estimate_theta,estimate_sigma,gamma_grid=13L) {
  objective <- function(g).mbc_profile(g,dat,e$logs,c_bounds)$sse
  if (estimate_gamma) {
    grid <- sort(unique(c(seq(gamma_bounds[1],gamma_bounds[2],length.out=gamma_grid),
                          old$gamma,if(0>=gamma_bounds[1]&&0<=gamma_bounds[2])0)))
    values <- vapply(grid,objective,0.0)
    candidates <- grid
    for (j in seq_along(grid)) {
      if ((j==1L||values[j]<=values[j-1L]) &&
          (j==length(grid)||values[j]<=values[j+1L])) {
        lo <- grid[max(1,j-1L)]; hi <- grid[min(length(grid),j+1L)]
        if (hi>lo) candidates <- c(candidates,optimize(objective,c(lo,hi),tol=1e-5)$minimum)
      }
    }
    best <- candidates[which.min(vapply(candidates,objective,0.0))]
  } else best <- old$gamma
  fit <- .mbc_profile(best,dat,e$logs,c_bounds)
  new <- old; new$beta <- fit$beta; new$cscale <- fit$cscale; new$gamma <- best
  if (estimate_sigma) new$sigma <- max(1e-8,sqrt(fit$sse/dat$N))
  if (estimate_theta) new$theta <- 1/(4*e$meanZ^2)
  loss <- function(p) {
    H <- matrix(maxid_boxcox(e$logs,p$gamma),dat$N)
    sse <- sum(rowMeans((as.vector(dat$y)-as.numeric(dat$X%*%p$beta)-p$cscale*H)^2))
    dat$N*log(p$sigma)+sse/(2*p$sigma^2)+
      dat$nt*sum(p$theta*e$meanZ-sqrt(p$theta))
  }
  before <- loss(old); after <- loss(new)
  if (!is.finite(after) || after>before+1e-8*(1+abs(before)))
    stop("Sampled Q failed to improve; check numerical scaling")
  list(par=new,Qgain=before-after)
}

# y: n sites by T replicates, on the original response scale.
# W: n by K basis weights, normalized upstream exactly as in simulation.
# X: n*T by p; rows ordered as as.vector(y), all sites of time 1 first.
# theta/initial values are never read from a simulated data object's truth.
# Set estimate_gamma=FALSE, gamma_init=0 for the log-link comparison.
# sigma_init is a standard deviation; it is independent of cscale.
fit_maxid_boxcox <- function(y,W,X=NULL,iterations=60L,draws_start=100L,
  draws_end=400L,burn_first=600L,burn=150L,thin=2L,
  gamma_init=0,gamma_bounds=c(-.25,.5),c_init=NULL,c_bounds=c(1e-5,1e3),
  sigma_init=NULL,theta_init=.002,start=NULL,estimate_gamma=TRUE,
  estimate_theta=TRUE,estimate_sigma=TRUE,final_draws=600L,
  seed=91L,verbose=TRUE) {
  dat <- .mbc_problem(y,W,X)
  ints <- c(iterations,draws_start,draws_end,thin,final_draws)
  if (any(!is.finite(ints)) || any(ints<1) || any(ints!=as.integer(ints)) ||
      any(!is.finite(c(burn_first,burn))) || min(burn_first,burn)<0 ||
      any(c(burn_first,burn)!=as.integer(c(burn_first,burn)))) stop("Invalid draw controls")
  for (flag in list(estimate_gamma,estimate_theta,estimate_sigma))
    if (!is.logical(flag)||length(flag)!=1L||is.na(flag)) stop("Invalid estimation flag")
  if (length(gamma_bounds)!=2L || any(!is.finite(gamma_bounds)) ||
      gamma_bounds[1]>=gamma_bounds[2] || length(c_bounds)!=2L ||
      any(!is.finite(c_bounds)) || c_bounds[1]<=0 || c_bounds[1]>=c_bounds[2])
    stop("Invalid gamma or c bounds")
  set.seed(seed)
  if (is.null(start)) {
    beta <- qr.coef(dat$qrX,as.vector(dat$y))
    rsd <- sd(as.vector(dat$y)-as.numeric(dat$X%*%beta))
    if (!is.finite(rsd)||rsd<=0) stop("Data need positive residual variation")
    if (is.null(c_init)) c_init <- max(c_bounds[1],min(c_bounds[2],rsd/2))
    if (is.null(sigma_init)) sigma_init <- rsd/3
    if (length(theta_init)==1L) theta_init <- rep(theta_init,dat$K)
    # Mild location correction for initialization only; not population centering.
    if (all(abs(dat$X[,1]-1)<1e-12)) beta[1] <- beta[1]-.5*c_init
    par <- list(beta=beta,cscale=c_init,gamma=gamma_init,sigma=sigma_init,theta=theta_init)
  } else {
    par <- if (!is.null(start$par)) start$par else start
  }
  scalar <- function(x) is.numeric(x)&&length(x)==1L&&is.finite(x)
  if (length(par$beta)!=ncol(dat$X) || any(!is.finite(par$beta)) ||
      length(par$theta)!=dat$K || any(!is.finite(par$theta)) || any(par$theta<0) ||
      !scalar(par$cscale)||par$cscale<c_bounds[1]||par$cscale>c_bounds[2]||
      !scalar(par$sigma)||par$sigma<=0||!scalar(par$gamma)||
      par$gamma<gamma_bounds[1]||par$gamma>gamma_bounds[2]) stop("Invalid initial parameters")
  q <- if (!is.null(start$q)) start$q else .mbc_initial_q(dat,par)
  if (!identical(dim(q),c(dat$K,dat$nt)) || any(!is.finite(q))) stop("Invalid initial q")
  history <- matrix(NA_real_,iterations,ncol(dat$X)+dat$K+7L,
    dimnames=list(NULL,c(colnames(dat$X),paste0("theta",seq_len(dat$K)),
                        "gamma","cscale","sigma","Qgain","joint_acceptance","ndraw","iteration")))
  for (it in seq_len(iterations)) {
    nd <- round(draws_start*(draws_end/draws_start)^((it-1)/max(1,iterations-1)))
    e <- .mbc_estep(dat,par,q,nd,if(it==1)burn_first else burn,thin)
    q <- e$q
    step <- .mbc_mstep(dat,par,e,gamma_bounds,c_bounds,estimate_gamma,
                      estimate_theta,estimate_sigma)
    par <- step$par
    history[it,] <- c(par$beta,par$theta,par$gamma,par$cscale,par$sigma,
                     step$Qgain,mean(e$acceptance),nd,it)
    beta_text <- paste(
      sprintf("%s=%.4f", colnames(dat$X), par$beta),
      collapse = ", "
    )
    
    
    if (verbose & (it %% 10 == 0)) cat(sprintf(
      "  Box-Cox MCEM %d/%d: {%s} gamma=%.4f c=%.4f sigma=%.4f\n",
      it, iterations, beta_text,
      par$gamma, par$cscale, par$sigma
    ))
  }
  # Refresh posterior predictions at the FINAL parameters, after the last M-step.
  final <- .mbc_estep(dat,par,q,final_draws,max(burn,200L),thin)
  field <- matrix(rowMeans(matrix(par$cscale*maxid_boxcox(final$logs,par$gamma),dat$N)),dat$n)
  fitted <- matrix(as.numeric(dat$X%*%par$beta),dat$n)+field
  flags <- character()
  if (min(abs(par$gamma-gamma_bounds))<1e-3) flags <- c(flags,"gamma near a search boundary")
  if (min(abs(log(par$cscale/c_bounds)))<1e-3) flags <- c(flags,"cscale near a search boundary")
  if (any(par$theta==0) && par$gamma>=.25)
    flags <- c(flags,"untilted alpha=1/2 components with gamma>=1/4 may give infinite field variance")
  structure(list(par=par,beta=par$beta,theta=par$theta,gamma=par$gamma,
    cscale=par$cscale,sigma=par$sigma,history=as.data.frame(history),q=final$q,
    qdraws=final$qdraws,fitted=fitted,field=field,data=dat,
    gamma_bounds=gamma_bounds,flags=flags,
    note="Experimental Gaussian-noise MCEM; check multiple starts, iteration stability and posterior mixing. Qgain is not observed log likelihood."),
    class="maxid_boxcox_fit")
}

# Predictions for held-out sites in the SAME temporal replicates. Wnew must
# have the same K columns and construction as the training weights.
# This integrates h_gamma(B) over Z draws; it does not use h_gamma(E[B]).
predict_maxid_boxcox <- function(fit,Wnew=fit$data$W,Xnew=fit$data$X) {
  Wnew <- as.matrix(Wnew); Xnew <- as.matrix(Xnew)
  n <- nrow(Wnew); nt <- fit$data$nt; K <- fit$data$K
  if (n<1 || ncol(Wnew)!=K || any(!is.finite(Wnew)) || any(Wnew<0) ||
      any(rowSums(Wnew)<=0) || nrow(Xnew)!=n*nt ||
      ncol(Xnew)!=length(fit$beta) || any(!is.finite(Xnew))) stop("Invalid prediction design")
  M <- dim(fit$qdraws)[3]; field <- matrix(0,n,nt)
  for (j in seq_len(M)) {
    B <- Wnew^2%*%exp(matrix(fit$qdraws[,,j],K,nt))
    field <- field+fit$cscale*maxid_boxcox(log(B),fit$gamma)/M
  }
  matrix(as.numeric(Xnew%*%fit$beta),n,nt)+field
}

.mbc_split_rhat <- function(draws) {
  # Conventional split R-hat, not rank-normalized R-hat. Each item is P x M.
  half <- floor(ncol(draws[[1]])/2)
  pieces <- unlist(lapply(draws,function(a)list(a[,seq_len(half),drop=FALSE],
    a[,ncol(a)-half+seq_len(half),drop=FALSE])),recursive=FALSE)
  means <- do.call(cbind,lapply(pieces,rowMeans))
  within <- rowMeans(do.call(cbind,lapply(pieces,function(a)apply(a,1,var))))
  between <- half*apply(means,1,var)
  sqrt(((half-1)/half*within+between/half)/within)
}

# Conditional posterior mixing at fitted parameters; this is NOT uncertainty
# in gamma, c or beta. For parameter uncertainty, refit bootstrap data sets.
check_maxid_boxcox <- function(fit,ndraw=1000L,burn=1000L,thin=2L,
                              seeds=c(101L,202L,303L,404L)) {
  ints <- c(ndraw,burn,thin)
  if (length(seeds)<2 || any(!is.finite(seeds)) || any(!is.finite(ints)) ||
      ndraw<8 || burn<1 || thin<1 || any(ints!=as.integer(ints))) stop("Invalid diagnostic controls")
  chains <- lapply(seeds,function(seed) {
    set.seed(seed)
    q <- fit$q+matrix(rnorm(length(fit$q),sd=.5),nrow(fit$q))
    e <- .mbc_estep(fit$data,fit$par,q,ndraw,burn,thin)
    list(q=matrix(e$qdraws,fit$data$K*fit$data$nt),
         field=matrix(fit$cscale*maxid_boxcox(e$logs,fit$gamma),fit$data$N),
         acceptance=e$acceptance)
  })
  qhat <- .mbc_split_rhat(lapply(chains,`[[`,"q"))
  fhat <- .mbc_split_rhat(lapply(chains,`[[`,"field"))
  list(max_split_rhat_q=max(qhat),max_split_rhat_field=max(fhat),
       median_split_rhat_q=median(qhat),median_split_rhat_field=median(fhat),
       q_rhat=matrix(qhat,fit$data$K),field_rhat=matrix(fhat,fit$data$n),
       mean_acceptance=vapply(chains,function(x)mean(x$acceptance),0.0),
       note="Conventional split R-hat at fixed fitted parameters; inspect histories and repeat fits too.")
}

# Spatial design, tuning, and cross-fitting for the Gaussian-noise Box-Cox MCEM.
# This file is appended to the unchanged core fitter in the standalone release.
# Coordinates must be Euclidean/projected and use a common distance unit.

.msp_coords <- function(coords) {
  coords <- as.matrix(coords)
  if (!is.numeric(coords) || ncol(coords)!=2L || nrow(coords)<2L ||
      any(!is.finite(coords))) stop("coords must be a finite n by 2 numeric matrix")
  coords
}

.msp_dist2 <- function(x, centers) {
  # Direct differences avoid cancellation for projected coordinates with large origins.
  out <- matrix(0,nrow(x),nrow(centers))
  for (j in seq_len(ncol(x))) out <- out+outer(x[,j],centers[,j],"-")^2
  out
}

maxid_basis_weights <- function(coords, basis) {
  coords <- as.matrix(coords)
  if (!is.numeric(coords)||ncol(coords)!=2L||!nrow(coords)||any(!is.finite(coords)))
    stop("Prediction coordinates must be a finite n by 2 matrix")
  logw <- -.msp_dist2(coords,basis$centers)/(2*basis$bandwidth^2)
  if (any(!is.finite(logw))) stop("Distances or bandwidth exceed numerical range")
  logw <- logw-apply(logw,1,max)
  W <- exp(logw)
  W/rowSums(W)  # Normalize W once. The core subsequently uses W^2.
}

make_maxid_kmeans_basis <- function(coords,K=16L,bandwidth=NULL,
    bandwidth_multiplier=1,nstart=50L,seed=17L) {
  coords <- .msp_coords(coords)
  uniq <- unique(coords)
  if (length(K)!=1L||!is.finite(K)||K<1||K!=as.integer(K)||K>nrow(uniq))
    stop("K must be an integer between 1 and the number of unique sites")
  if (length(nstart)!=1L||!is.finite(nstart)||nstart<1||nstart!=as.integer(nstart))
    stop("nstart must be a positive integer")
  if (length(bandwidth_multiplier)!=1L||!is.finite(bandwidth_multiplier)||
      bandwidth_multiplier<=0) stop("bandwidth_multiplier must be positive")
  set.seed(seed)
  if (K==1L) centers <- matrix(colMeans(coords),1L) else if (K==nrow(uniq)) {
    centers <- uniq
  } else {
    km <- stats::kmeans(coords,centers=K,nstart=nstart,iter.max=100L)
    if (!is.null(km$ifault) && km$ifault!=0L) stop("k-means did not converge; inspect coordinates")
    centers <- km$centers
  }
  centers <- centers[order(centers[,1],centers[,2]),,drop=FALSE]
  d2 <- .msp_dist2(coords,centers)
  cluster <- max.col(-d2,ties.method="first")
  if (is.null(bandwidth)) {
    if (K>1L) {
      dc <- sqrt(.msp_dist2(centers,centers)); diag(dc) <- Inf
      reference_width <- median(apply(dc,1,min))
    } else reference_width <- sqrt(mean(d2))
    if (!is.finite(reference_width)||reference_width<=0)
      stop("Cannot infer a bandwidth from degenerate coordinates; supply bandwidth")
    bandwidth <- bandwidth_multiplier*reference_width
  } else {
    reference_width <- NA_real_
    if (length(bandwidth)!=1L||!is.finite(bandwidth)||bandwidth<=0)
      stop("bandwidth must be a positive scalar in coordinate distance units")
  }
  basis <- list(centers=centers,bandwidth=bandwidth,K=as.integer(K),
    cluster=cluster,reference_width=reference_width,
    bandwidth_multiplier=bandwidth_multiplier,nstart=nstart,seed=seed,
    withinss=sum(d2[cbind(seq_len(nrow(coords)),cluster)]),
    coordinates=coords,kernel="row-normalized Gaussian radial basis")
  basis$W <- maxid_basis_weights(coords,basis)
  class(basis) <- "maxid_kmeans_basis"
  basis
}

.msp_control <- function(control) {
  if (!is.list(control)||(length(control)&&
      (is.null(names(control))||any(names(control)=="")||anyDuplicated(names(control)))))
    stop("mcem_control must be a named list")
  forbidden <- intersect(names(control),c("y","W","X","start"))
  if (length(forbidden)) stop("Do not supply y, W, X or start through mcem_control")
  unknown <- setdiff(names(control),names(formals(fit_maxid_boxcox)))
  if (length(unknown)) stop("Unknown MCEM controls: ",paste(unknown,collapse=", "))
  modifyList(list(gamma_bounds=c(-.5,.5)),control)
}

## A convenience wrapper that constructs the spatial basis before calling fit_maxid_boxcox().
fit_maxid_boxcox_spatial <- function(y,coords,X=NULL,K=16L,bandwidth=NULL,
    bandwidth_multiplier=1,kmeans_nstart=50L,knot_seed=17L,
    mcem_control=list()) {
  coords <- .msp_coords(coords); y <- as.matrix(y)
  if (nrow(y)!=nrow(coords)) stop("y and coords must have the same number of sites")
  control <- .msp_control(mcem_control)
  basis <- make_maxid_kmeans_basis(coords,K,bandwidth,bandwidth_multiplier,
                                    kmeans_nstart,knot_seed)
  fit <- do.call(fit_maxid_boxcox,c(list(y=y,W=basis$W,X=X),control))
  fit$basis <- basis
  fit$mcem_control <- control
  fit$spatial_note <- paste("The estimated Box-Cox link acts on the positive latent sum.",
    "It is not a transformation of observed y or X and does not guarantee Gaussian margins",
    "or unbiased regression coefficients under misspecification.")
  class(fit) <- c("maxid_boxcox_spatial_fit",class(fit))
  fit
}

predict_maxid_boxcox_spatial <- function(fit,coords_new,Xnew=NULL) {
  if (is.null(fit$basis)) stop("Fit has no saved spatial basis")
  Wnew <- maxid_basis_weights(coords_new,fit$basis)
  if (is.null(Xnew)) {
    if (ncol(fit$data$X)!=1L||any(fit$data$X[,1]!=1))
      stop("Supply Xnew with the same design columns as training X")
    Xnew <- matrix(1,nrow(Wnew)*fit$data$nt,1)
  }
  predict_maxid_boxcox(fit,Wnew,Xnew)
}

.msp_rows <- function(sites,n,nt) as.vector(outer(sites,(seq_len(nt)-1L)*n,"+"))

.msp_folds <- function(coords,folds=3L,fold_id=NULL,seed=91L) {
  n <- nrow(coords)
  # Identical sites stay together so a repeated coordinate cannot leak across folds.
  keys <- apply(coords,1,function(x)paste(sprintf("%.17g",x),collapse=":"))
  groups <- match(keys,unique(keys)); ng <- max(groups)
  if (is.null(fold_id)) {
    if (length(folds)!=1L||!is.finite(folds)||folds<2||folds!=as.integer(folds)||folds>ng)
      stop("folds must be between 2 and the number of unique sites")
    set.seed(seed)
    group_fold <- sample(rep(seq_len(folds),length.out=ng))
    fold_id <- group_fold[groups]
  } else {
    if (length(fold_id)!=n||anyNA(fold_id)) stop("fold_id must label every site")
    fold_id <- match(fold_id,unique(fold_id))
    if (length(unique(fold_id))<2) stop("Need at least two folds")
    if (any(vapply(split(fold_id,groups),function(x)length(unique(x))!=1L,TRUE)))
      stop("Identical coordinates must belong to the same fold")
  }
  fold_id
}

# A further wrapper for selecting the K and bandwidth automatically
fit_maxid_boxcox_auto <- function(y,coords,X=NULL,
    K_candidates=c(9L,16L),bandwidth_multipliers=c(.5,1),gamma_starts=0,
    folds=3L,fold_id=NULL,kmeans_nstart=50L,knot_seed=17L,seed=91L,
    tune_control=list(iterations=60L,draws_start=100L,draws_end=300L,
                      final_draws=400L,verbose=FALSE),
    final_control=list(iterations=200L,draws_start=300L,draws_end=1000L,
                       final_draws=1500L,verbose=TRUE),verbose=TRUE) {
  coords <- .msp_coords(coords); y <- as.matrix(y)
  if (nrow(y)!=nrow(coords)||!is.numeric(y)||any(!is.finite(y))) stop("Invalid y")
  n <- nrow(y); nt <- ncol(y)
  if (is.null(X)) X <- matrix(1,n*nt,1,dimnames=list(NULL,"intercept"))
  X <- as.matrix(X)
  if (nrow(X)!=n*nt||any(!is.finite(X))) stop("Invalid X")
  explicit_tune <- names(tune_control); explicit_final <- names(final_control)
  tune_control <- .msp_control(tune_control)
  final_control <- .msp_control(final_control)
  # Preserve the model/bounds across tuning and full-data refitting.
  model_keys <- c("gamma_bounds","c_bounds","estimate_gamma","estimate_theta","estimate_sigma")
  for (nm in model_keys) {
    in_tune <- nm %in% explicit_tune; in_final <- nm %in% explicit_final
    if (in_tune && in_final &&
        !isTRUE(all.equal(final_control[[nm]],tune_control[[nm]])))
      stop("Tuning and final model controls disagree for ",nm)
    if (in_tune && !in_final) final_control[[nm]] <- tune_control[[nm]]
    if (in_final && !in_tune) tune_control[[nm]] <- final_control[[nm]]
  }
  if (any(!is.finite(K_candidates))||any(K_candidates<1)||any(K_candidates!=as.integer(K_candidates))||
      any(!is.finite(bandwidth_multipliers))||any(bandwidth_multipliers<=0)||
      any(!is.finite(gamma_starts))) stop("Invalid candidate grid")
  grid <- expand.grid(K=unique(K_candidates),bandwidth_multiplier=unique(bandwidth_multipliers),
                       gamma_init=unique(gamma_starts),KEEP.OUT.ATTRS=FALSE)
  if (!nrow(grid)) stop("Candidate grid is empty")
  if (any(grid$gamma_init<tune_control$gamma_bounds[1])||
      any(grid$gamma_init>tune_control$gamma_bounds[2])) stop("A gamma start is outside the search bounds")
  fid <- .msp_folds(coords,folds,fold_id,seed)
  nf <- max(fid); rows <- vector("list",nrow(grid)*nf); at <- 0L
  cat("======== Knot and bandwidth selections via K-Means ========\n")
  for (j in seq_len(nrow(grid))) for (f in seq_len(nf)) {
    tr <- which(fid!=f); va <- which(fid==f)
    ctl <- modifyList(tune_control,list(gamma_init=grid$gamma_init[j],seed=as.integer(seed+1000L*f)))
    ans <- tryCatch({
      ff <- fit_maxid_boxcox_spatial(y[tr,,drop=FALSE],coords[tr,,drop=FALSE],
        X[.msp_rows(tr,n,nt),,drop=FALSE],K=grid$K[j],
        bandwidth_multiplier=grid$bandwidth_multiplier[j],kmeans_nstart=kmeans_nstart,
        knot_seed=as.integer(knot_seed+f),mcem_control=ctl)
      pp <- predict_maxid_boxcox_spatial(ff,coords[va,,drop=FALSE],
                                          X[.msp_rows(va,n,nt),,drop=FALSE])
      list(sse=sum((y[va,,drop=FALSE]-pp)^2),gamma=ff$gamma,
           boundary=any(grepl("gamma near",ff$flags)),error="")
    },error=function(e)list(sse=NA_real_,gamma=NA_real_,boundary=NA,error=conditionMessage(e)))
    at <- at+1L
    rows[[at]] <- data.frame(candidate=j,fold=f,n_validation=length(va)*nt,
      sse=ans$sse,mse=ans$sse/(length(va)*nt),gamma=ans$gamma,
      gamma_at_boundary=ans$boundary,error=ans$error)
    if (verbose) cat(sprintf("  Spatial CV candidate %d/%d, fold %d/%d: MSE=%s\n",
      j,nrow(grid),f,nf,format(rows[[at]]$mse,digits=4)))
  }
  scores <- do.call(rbind,rows)
  grid$cv_mse <- vapply(seq_len(nrow(grid)),function(j) {
    z <- scores[scores$candidate==j,]
    if (any(!is.finite(z$sse))) Inf else sum(z$sse)/sum(z$n_validation)
  },0.0)
  grid$failed_folds <- vapply(seq_len(nrow(grid)),function(j)
    sum(!is.finite(scores$sse[scores$candidate==j])),0L)
  if (all(!is.finite(grid$cv_mse))) stop("All candidate fits failed: ",paste(unique(scores$error),collapse="; "))
  best <- order(grid$cv_mse,grid$K,grid$bandwidth_multiplier)[1L]
  final_control <- modifyList(final_control,list(gamma_init=grid$gamma_init[best],seed=seed))
  cat("======== Apply box-cox transformation and estimate parameters via MCEM ========\n")
  cat("-- gamma is the current box-cox transformation param\n")
  cat("-- c scales the latent spatial contribution\n")
  cat("-- sigma is the current estimated noise std.dev\n")
  fit <- fit_maxid_boxcox_spatial(y,coords,X,K=grid$K[best],
    bandwidth_multiplier=grid$bandwidth_multiplier[best],kmeans_nstart=kmeans_nstart,
    knot_seed=knot_seed,mcem_control=final_control)
  fit$cv <- grid
  fit$cv_fold_scores <- scores
  fit$cv_fold_id <- fid
  fit$selection <- grid[best,,drop=FALSE]
  fit$cv_note <- paste("CV predicts held-out sites in the SAME temporal replicates.",
    "Knots and all parameter fitting use training sites only in each fold.",
    "Selected CV error is a tuning score, not an unbiased generalization estimate.",
    "Supply fold_id for spatial blocks; default folds are random by unique site.")
  fit
}

# Scalar-exposure partialling-out estimator for Nathan-style confounding.
# A and Y are n by T. X contains observed nuisance covariates (intercept by default),
# NOT the exposure. All observations at a site are held out together.
fit_maxid_boxcox_dml <- function(A,Y,coords,X=NULL,folds=5L,fold_id=NULL,
    K=16L,bandwidth_multiplier=1,kmeans_nstart=50L,knot_seed=17L,seed=91L,
    mcem_control=list(iterations=200L,draws_start=300L,draws_end=1000L,
                       final_draws=1500L,verbose=FALSE),
    tune=FALSE,auto_control=list(),keep_fits=FALSE,verbose=TRUE) {
  coords <- .msp_coords(coords); A <- as.matrix(A); Y <- as.matrix(Y)
  if (!identical(dim(A),dim(Y))||nrow(A)!=nrow(coords)||!is.numeric(A)||!is.numeric(Y)||
      any(!is.finite(A))||any(!is.finite(Y))) stop("A and Y must be finite n by T matrices")
  n <- nrow(A); nt <- ncol(A)
  if (is.null(X)) X <- matrix(1,n*nt,1,dimnames=list(NULL,"intercept"))
  X <- as.matrix(X)
  if (nrow(X)!=n*nt||any(!is.finite(X))) stop("Invalid nuisance X")
  if (length(tune)!=1L||!is.logical(tune)||is.na(tune)) stop("tune must be TRUE or FALSE")
  if (!is.list(auto_control)||any(names(auto_control)%in%c("y","coords","X","seed","knot_seed")))
    stop("auto_control cannot override y, coords, X, seed or knot_seed")
  fid <- .msp_folds(coords,folds,fold_id,seed); nf <- max(fid)
  mA <- mY <- matrix(NA_real_,n,nt); fits <- vector("list",nf)
  audit <- vector("list",2L*nf)
  for (f in seq_len(nf)) {
    tr <- which(fid!=f); va <- which(fid==f)
    trainX <- X[.msp_rows(tr,n,nt),,drop=FALSE]
    validX <- X[.msp_rows(va,n,nt),,drop=FALSE]
    nuisance_fit <- function(response,offset) {
      if (tune) {
        nested_control <- modifyList(list(final_control=mcem_control,
          kmeans_nstart=kmeans_nstart,verbose=FALSE),auto_control)
        do.call(fit_maxid_boxcox_auto,c(list(y=response[tr,,drop=FALSE],
          coords=coords[tr,,drop=FALSE],X=trainX,seed=as.integer(seed+100L*f+offset),
          knot_seed=as.integer(knot_seed+f)),nested_control))
      } else fit_maxid_boxcox_spatial(response[tr,,drop=FALSE],coords[tr,,drop=FALSE],
        trainX,K=K,bandwidth_multiplier=bandwidth_multiplier,kmeans_nstart=kmeans_nstart,
        knot_seed=as.integer(knot_seed+f),
        mcem_control=modifyList(mcem_control,list(seed=as.integer(seed+100L*f+offset))))
    }
    fa <- nuisance_fit(A,1L); fy <- nuisance_fit(Y,2L)
    mA[va,] <- predict_maxid_boxcox_spatial(fa,coords[va,,drop=FALSE],validX)
    mY[va,] <- predict_maxid_boxcox_spatial(fy,coords[va,,drop=FALSE],validX)
    for (j in 1:2) {
      ff <- if(j==1)fa else fy
      audit[[2L*f-2L+j]] <- data.frame(fold=f,response=if(j==1)"A" else "Y",
        K=ff$basis$K,bandwidth=ff$basis$bandwidth,gamma=ff$gamma,
        sigma=ff$sigma,gamma_at_boundary=any(grepl("gamma near",ff$flags)))
    }
    if (keep_fits) fits[[f]] <- list(A=fa,Y=fy)
    if (verbose) cat(sprintf("Completed spatial cross-fitting fold %d/%d\n",f,nf))
  }
  ra <- A-mA; ry <- Y-mY; denominator <- sum(ra^2)
  if (!is.finite(denominator)||denominator<=.Machine$double.eps*max(1,sum(A^2)))
    stop("Insufficient residual exposure variation")
  tau <- sum(ra*ry)/denominator
  score_t <- colSums(ra*(ry-tau*ra))
  se <- if(nt>1L)sqrt(nt/(nt-1)*sum(score_t^2))/denominator else NA_real_
  ci <- if(nt>1L)tau+c(-1,1)*qt(.975,nt-1L)*se else c(NA_real_,NA_real_)
  list(tau=tau,se_cluster_replicate=se,ci95=ci,mA=mA,mY=mY,
    residual_A=ra,residual_Y=ry,score_by_replicate=score_t,fold_id=fid,
    nuisance_audit=do.call(rbind,audit),fits=if(keep_fits)fits else NULL,
    note=paste("Exploratory partialling-out DML with site folds and same-replicate prediction.",
      "SE clusters by independent temporal replicate; it does not guarantee valid coverage",
      "with few replicates, misspecified nuisance fits, or unconverged MCEM.",
      "When tune=TRUE, candidate selection is nested within every outer training fold."))
}

plot_boxcox_history <- function(fit,last=NULL) {
  h <- fit$history
  if (is.null(h)) stop("Fit has no history")
  if (!is.null(last)) h <- tail(h,last)
  params <- setdiff(names(h),c("iteration","Qgain","joint_acceptance","ndraw"))
  old <- par(mfrow=c(3,3),mar=c(4.5,4,2,1),mgp=c(2.5,.7,0)); on.exit(par(old))
  for(nm in params) graphics::plot.default(h$iteration,h[[nm]],type="l",col="steelblue",
    xlab="MCEM iteration",ylab="",main=nm)
  invisible(NULL)
}

plot_maxid_knots <- function(fit) {
  b <- if(inherits(fit,"maxid_kmeans_basis"))fit else fit$basis
  if(is.null(b)) stop("No spatial basis found")
  plot(b$coordinates,pch=16,cex=.5,col="grey60",asp=1,
       xlab="Coordinate 1",ylab="Coordinate 2",main=paste(b$K,"k-means knots"))
  points(b$centers,pch=4,col="firebrick",cex=1.5,lwd=2)
  invisible(NULL)
}

# Small illustrative Matérn generator. Range is the length scale in
# r=sqrt(2*nu)*distance/range, NOT an estimated match to Nathan's roughness cells.
simulate_matern_regression <- function(n=100L,nt=12L,range=.3,nu=2.5,
    field_variance=3.6,beta=c(1,.3),noise_sd=1,seed=702L,coords=NULL,
    confounded=FALSE,tau=1,lambda_y=1) {
  set.seed(seed)
  if(is.null(coords))coords <- cbind(runif(n),runif(n))
  coords <- .msp_coords(coords); n <- nrow(coords)
  if(length(range)!=1L||!is.finite(range)||range<=0||length(nu)!=1L||!is.finite(nu)||nu<=0||
     length(field_variance)!=1L||!is.finite(field_variance)||field_variance<=0||
     length(noise_sd)!=1L||!is.finite(noise_sd)||noise_sd<=0||
     length(nt)!=1L||!is.finite(nt)||nt<1||nt!=as.integer(nt)) stop("Invalid simulation settings")
  d <- sqrt(.msp_dist2(coords,coords)); r <- sqrt(2*nu)*d/range
  C <- matrix(1,n,n); positive <- r>0
  C[positive] <- 2^(1-nu)/gamma(nu)*r[positive]^nu*besselK(r[positive],nu)
  U <- t(chol(field_variance*C+diag(1e-10,n)))%*%matrix(rnorm(n*nt),n,nt)
  if(confounded) {
    A <- U+matrix(rnorm(n*nt),n,nt)
    Y <- tau*A+lambda_y*U+matrix(rnorm(n*nt,sd=noise_sd),n,nt)
    return(list(A=A,Y=Y,coords=coords,U=U,tau=tau,lambda_y=lambda_y,
      range=range,nu=nu,field_variance=field_variance))
  }
  if(length(beta)!=2L||any(!is.finite(beta)))stop("beta must be intercept and one coefficient")
  x <- matrix(rnorm(n*nt),n,nt)
  X <- cbind(intercept=1,x=as.vector(x))
  mu <- matrix(as.numeric(X%*%beta),n,nt)+U
  y <- mu+matrix(rnorm(n*nt,sd=noise_sd),n,nt)
  list(y=y,coords=coords,X=X,U=U,mean=mu,beta=beta,
       range=range,nu=nu,field_variance=field_variance)
}
