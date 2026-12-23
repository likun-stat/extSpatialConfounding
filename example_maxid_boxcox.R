# Run from the folder containing this file and maxid_boxcox_mcem.R.
# Small controlled Gaussian-noise experiment, not Nathan's full DML benchmark.
source('maxid_boxcox_mcem.R')


set.seed(20261210)
n <- 100L; nt <- 20L; K <- 4L
xy <- cbind(runif(n),runif(n))
knots <- as.matrix(expand.grid(c(.2,.8),c(.2,.8)))
W <- vapply(seq_len(K),function(k)exp(-rowSums(sweep(xy,2,knots[k,],'-')^2)/(.32^2*2)),numeric(n))
W <- W/rowSums(W)
theta_true <- c(.002,.005,.003,.001)
# expPS(1/2, theta) sampler, matching the original code's density.
rexpPS <- function(n,theta) {
  out <- numeric()
  while(length(out)<n) {
    z <- 1/(2*rnorm(max(32,ceiling(1.2*(n-length(out))*exp(sqrt(theta)))))^2)
    out <- c(out,z[log(runif(length(z)))< -theta*z])
  }
  out[seq_len(n)]
}
Z <- t(vapply(theta_true,function(th) rexpPS(nt,th), numeric(nt)))
B <- W^2%*%Z
x <- as.numeric(scale(xy[,1]))
X <- cbind(intercept=1,x=rep(x,nt))
beta_true <- c(1,.3); gamma_true <- .2; c_true <- 1; sigma_true <- 1
mu <- matrix(X%*%beta_true,n,nt)
true_field <- c_true*maxid_boxcox(log(B),gamma_true)
y <- mu+true_field+matrix(rnorm(n*nt,sd=sigma_true),n,nt)


box <- fit_maxid_boxcox(y,W,X,iterations=1000,draws_start=400,draws_end=800,
         gamma_init=0,seed=501,final_draws=600)
plot_boxcox_history(box, last=100)

