source("maxid_boxcox_spatial.R")


# This is a true Gaussian Matérn field, not a transformed max-id simulation.
n <- 120L; nt <- 20L
coords <- cbind(runif(n),runif(n))
## y <- X%*%beta + GP(0, matern) + Noise
sim <- simulate_matern_regression(
  n=n, nt=nt, range=.3, nu=2.5, field_variance=3.6,
  beta=c(1,.3), noise_sd=1, seed=702,
  coords=coords)

set.seed(710)
train <- sort(sample(seq_len(n),80)); test <- setdiff(seq_len(n),train)
Xtrain <- sim$X[.msp_rows(train, n, nt), , drop=FALSE]
Xtest <- sim$X[.msp_rows(test, n, nt), , drop=FALSE]
tuning <- list(iterations=20L,draws_start=40L,draws_end=80L,
  final_draws=200L,burn_first=150L,burn=50L,thin=1L,verbose=FALSE)
final <- list(iterations=500L,draws_start=500L,draws_end=500L,
    estimate_gamma=TRUE, # If TRUE, the box-cox param is estimate. If FALSE, it is fixed at gamma_init.
    final_draws=500L,burn_first=250L,burn=80L,thin=1L,verbose=TRUE)

# ----------- Automatic K-means knot selection & box-cox transformation -----------
auto <- fit_maxid_boxcox_auto(
  sim$y[train,], sim$coords[train,], Xtrain,
  K_candidates=c(4, 9, 12, 16), bandwidth_multipliers=c(.6, 1), gamma_starts=0, 
  folds=2,  #two folds are for cross-validation, used to select the knot count and bandwidth
  tune_control=tuning, final_control=final, seed=811, verbose=TRUE)

# ----------- Visualize selected knots and parameter estimates -----------
plot_maxid_knots(auto)
points(sim$coords[test,],pch=1,col="dodgerblue3")
legend("topright",c("Training sites","Test sites","Knots"),
       pch=c(16,1,4),col=c("grey60","dodgerblue3","firebrick"),bty="n")
plot_boxcox_history(auto)


# --------- Check the out-of-sample prediction performance ---------
pp <- predict_maxid_boxcox_spatial(auto,sim$coords[test,],Xtest)
plot(as.vector(sim$mean[test,]),as.vector(pp),pch=16,col=adjustcolor("steelblue",.5),
     xlab="True held-out conditional mean",ylab="Predicted conditional mean",main="Estimated Box-Cox")
abline(0,1,lty=2)

cat("Held-out RMSE = ", sqrt(mean((pp-sim$mean[test,])^2)))



# ---------- Short conditional-posterior check ------------
mix <- check_maxid_boxcox(auto,ndraw=500L,burn=500L,thin=2L)
print(mix[c("max_split_rhat_q","max_split_rhat_field",
            "median_split_rhat_q","median_split_rhat_field","mean_acceptance")])
