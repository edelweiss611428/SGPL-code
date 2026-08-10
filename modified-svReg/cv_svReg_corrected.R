# NOTE: this file only patches the cv.svReg standardization bug. It does NOT
# patch the separate rank-deficiency bug in svReg1()'s group-wise `solve()`
# call (see svreg_group_solve_patch.R for that fix). The two are independent
# and must both be applied for datasets with large/rank-deficient predictor
# groups (e.g. chromosome-based groups in the ACC data).
#
# Corrected version of cv.svReg from the svreg package (Kim, Muller, Garcia 2021)
#
# BUG in original cv.svReg (svreg.R): each held-out test fold is standardized
# using its OWN mean/SD:
#     SXYZtest <- standardizeXYZ(xtest, ztest, ytest)
# but beta_mat/theta_mat/beta0_vec/theta0_vec were fit on the TRAINING fold's
# standardized scale. Applying train-scale coefficients to test-scale-standardized
# data is a scale mismatch, not classic leakage -- but it is inconsistent with
# proper out-of-sample evaluation (test data should be transformed with training
# moments, matching how sgpl_cv() and standard practice handle this).
#
# This fix stores standardizeXYZ(xtrain, ztrain, ytrain) per fold and manually
# applies the TRAIN moments (Xmeans, Xweights, Zmeans, Zweights, Ymean) to the
# test fold, instead of recomputing moments on the test fold itself.
#
# Requires: svReg(), standardizeXYZ() from the original svreg package files
# (svreg.R, basic_functions.R) to already be sourced.

cv.svReg_corrected <- function(X, Z = NULL, Y, df_X, df_Z, kfold = 10, lambda_seq = NULL,
                                alpha = 0.5, tt = 0.1, zlinear = TRUE, tol = 1e-7,
                                iter = 500, cvseed = NULL){

  p <- ncol(X)
  K <- ncol(Z)
  N <- nrow(X)

  # Fit on full data (unchanged from original)
  c2plassofit <- svReg(X, Z, Y, df_X, df_Z, lambda_seq = lambda_seq, alpha = alpha,
                        tt = tt, zlinear = zlinear, tol = tol, iter = iter)

  if (!is.null(cvseed)) set.seed(cvseed)
  RNGkind(sample.kind = "Rejection")
  idfold <- sample(1:N) %% kfold + 1

  n_lambda <- length(c2plassofit$lambda_seq)
  sqerror <- matrix(NA, N, n_lambda)
  cvfold  <- matrix(NA, kfold, n_lambda)

  for (fold in 1:kfold){
    print(c("fold: ", fold))

    xtrain <- X[idfold != fold, , drop = FALSE]
    ztrain <- Z[idfold != fold, , drop = FALSE]
    ytrain <- Y[idfold != fold]

    xtest <- X[idfold == fold, , drop = FALSE]
    ztest <- Z[idfold == fold, , drop = FALSE]
    ytest <- Y[idfold == fold]

    # --- FIX: standardize the test fold using TRAINING-fold moments ---
    SXYZtrain <- standardizeXYZ(xtrain, ztrain, ytrain)
    n_test <- nrow(xtest)

    Xcentered_test <- xtest - matrix(SXYZtrain$Xmeans, n_test, p, byrow = TRUE)
    xtest_std <- as.matrix(Xcentered_test) %*% diag(1 / SXYZtrain$Xweights, nrow = p, ncol = p)
    xtest_std[is.nan(xtest_std)] <- 0

    Zcentered_test <- ztest - matrix(SXYZtrain$Zmeans, n_test, K, byrow = TRUE)
    if (K > 1){
      ztest_std <- as.matrix(Zcentered_test) %*% diag(1 / SXYZtrain$Zweights)
    } else {
      ztest_std <- as.matrix(Zcentered_test) * (1 / SXYZtrain$Zweights)
    }
    ztest_std[is.nan(ztest_std)] <- 0

    ytest_std <- ytest - SXYZtrain$Ymean
    # --- end fix (original used standardizeXYZ(xtest, ztest, ytest) instead) ---

    cvfit <- svReg(xtrain, ztrain, ytrain, df_X, df_Z, lambda_seq, alpha = alpha,
                    tt = tt, zlinear = zlinear, tol = tol, iter = iter)

    testfitted <- matrix(rep(cvfit$beta0_vec, length(ytest_std)), nrow = length(ytest_std), byrow = TRUE) +
      ztest_std %*% cvfit$theta0_vec + xtest_std %*% cvfit$beta_mat
    for (j in 1:p){
      testfitted <- testfitted + (xtest_std[, j] * ztest_std) %*% cvfit$theta_mat[j, , ]
    }

    cvfold[fold, ] <- colMeans((ytest_std - testfitted)^2)
    sqerror[idfold == fold, ] <- (ytest_std - testfitted)^2
  }

  cvm  <- colMeans(sqerror)
  cvse <- apply(cvfold, 2, stats::sd) / sqrt(kfold)

  lambda_min <- c2plassofit$lambda_seq[which.min(cvm)]
  lambda_1se <- c2plassofit$lambda_seq[cvm <= (min(cvm) + cvse[which.min(cvm)])][1]

  return(list(
    lambda_seq = c2plassofit$lambda_seq,
    beta_mat = c2plassofit$beta_mat, beta0_vec = c2plassofit$beta0_vec,
    theta_mat = c2plassofit$theta_mat, theta0_vec = c2plassofit$theta0_vec,
    beta_raw_mat = c2plassofit$beta_raw_mat, beta0_raw_vec = c2plassofit$beta0_raw_vec,
    theta_raw_mat = c2plassofit$theta_raw_mat, theta0_raw_vec = c2plassofit$theta0_raw_vec,
    lambda_min = lambda_min, lambda_1se = lambda_1se,
    cvm = cvm, cvse = cvse, cvfold = cvfold, sqerror = sqerror
  ))
}
