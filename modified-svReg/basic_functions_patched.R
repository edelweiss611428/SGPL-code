# Center the response variable, scale and center the main predictors and modifying variables
standardizeXYZ <- function(X, Z, Y){

    n = length(Y)
    p = ncol(X)
    K = ncol(Z)

    # Center Y
    Ymean <- mean(Y)
    Ytilde <- Y - Ymean

    # Center and scale X and Z
    Xmeans <- colMeans(X)
    Xcentered <- X - matrix(Xmeans, n, p, byrow = TRUE)
    Xweights <- sqrt(colSums(Xcentered^2)/n)
    Xweights[Xweights==0] <- 1
    Xtilde <- as.matrix(Xcentered) %*% diag(1/Xweights, nrow = p, ncol = p)
    #Xtilde <- scale(X)*sqrt(n/(n-1))

    # Data values for all participants may be zero
    Xtilde[Xtilde=="NaN"] <- 0

    Zmeans <- colMeans(Z)
    Zcentered <- Z - matrix(Zmeans, n, K, byrow = TRUE)
    Zweights <- sqrt(colSums(Zcentered^2)/n)
    Zweights[Zweights==0] <- 1
    if (ncol(Zcentered)>1){
        Ztilde <- as.matrix(Zcentered) %*% diag(1/Zweights)
    } else{
        Ztilde <- as.matrix(Zcentered) * 1/Zweights
    }
    #Ztilde <- scale(Z)*sqrt(n/(n-1))
    Ztilde[Ztilde=="NaN"] <- 0

    # Return the mean of Y and means of columns of X, as well as weights to be used in back-scaling (that is sqrt(X_j'X_j/n))
    return(list(Ytilde = Ytilde, Xtilde = Xtilde, Ztilde = Ztilde, Ymean = Ymean, Xmeans = Xmeans, Zmeans = Zmeans, Xweights = Xweights, Zweights = Zweights))

}

# Vector soft-thresholding operator
soft_thresh <- function(a, lambda){
    return(as.numeric(sign(a)*pmax(0,abs(a) - lambda)))
}

# Compute plasso objective function value
object_plasso <- function(bt, th, bt0, th0, Xtilde, Ytilde, Ztilde, W, alpha, lambda){

    p <- ncol(Xtilde)
    N <- nrow(Xtilde)

    diff <- Ytilde - Xtilde %*% bt - bt0 - Ztilde %*% th0
    for (i in 1:p){
        diff <- diff - W[[i]] %*% th[,i]
    }
    obj <- (1/(2*N))*sum((diff)**2)
    for (i in 1:p){
        obj <- obj + (1-alpha)*lambda*(sqrt(bt[i]^2+sum(th[,i]^2)) + sqrt(sum(th[,i]^2)))
    }
    obj <- obj + alpha*lambda*sum(abs(th))
    return(obj)
}

# Compute c2plasso objective function value
object_c2plasso <- function(bt, th, bt0, th0, Xtilde, Ytilde, Ztilde, W, group_partition, G, alpha, lambda){

    p <- ncol(Xtilde)
    N <- nrow(Xtilde)
    K <- ncol(Ztilde)

    diff <- Ytilde - Xtilde %*% bt - bt0 - Ztilde %*% th0
    for (i in 1:p){
        diff <- diff - W[[i]] %*% th[,i]
    }
    obj <- (1/(2*N))*sum((diff)**2)
    for (i in 1:p){
        obj <- obj + (1-alpha)*lambda*(sqrt(bt[i]^2+sum(th[,i]^2)))
        for (kk in 1:G){
            obj <- obj + (1-alpha)*lambda*sqrt(length(group_partition[[kk]])/(1+K))*sqrt(sum(th[,i][group_partition[[kk]]]^2))
        }
    }
    obj <- obj + alpha*lambda*sum(abs(th))
    return(obj)
}

# Compute svReg objective function value
object_svReg <- function(bt, th, bt0, th0, Xtilde, Ytilde, Ztilde, W, main_partition, L, group_partition, G, alpha, lambda){

    p <- ncol(Xtilde)
    N <- nrow(Xtilde)
    K <- ncol(Ztilde)

    diff <- Ytilde - Xtilde %*% bt - bt0 - Ztilde %*% th0
    for (i in 1:p){
        diff <- diff - W[[i]] %*% th[,i]
    }
    obj <- (1/(2*N))*sum((diff)**2)
    for (l in 1:L){
        main_group <- main_partition[[l]]
        i <- main_group
        #obj <- obj + (1-alpha)*lambda*(sqrt(bt[i]^2+sum(th[,i]^2)))
        obj <- obj + (1-alpha)*lambda*sqrt(length(main_partition[[l]]))*(sqrt(sum(bt[i]^2)+sum(th[,i]^2)))
        for (kk in 1:G){
            obj <- obj + (1-alpha)*lambda*sqrt(length(main_partition[[l]]))*sqrt(length(group_partition[[kk]])/(1+K))*sqrt(sum(th[,i][group_partition[[kk]]]^2))
        }
    }
    obj <- obj + alpha*lambda*sum(abs(th))
    return(obj)
}


# make empty lists for storage
get_empty_list <- function(names){
    out <-  vector("list",length(names))
    names(out) <- names
    return(out)
}

# Report an error if x <=0
error_positive_value <- function(x){
    return(invisible(if(any(x <=0)){
        stop("The number of elements of each modifying variable group must be >0.")
    }
    ))
}

# Check the sum of the degrees of freedom of modifying variables
error_modifying_variable_df <- function(x,y){
    return(invisible((
        if(x != y){
            stop("The sum of the degrees of freedom of Z should be equal to the numbers of columns of Z")
        })))
}

# --- PATCH: robust warm-start solve for svReg1's grouped-predictor branch ---
# See svreg_group_solve_patch.R for full explanation. Used by svreg_patched.R
# in place of the original `solve(t(x)%*%x)%*%t(x)%*%y`, which fails whenever
# a predictor group's size exceeds the fold's training sample size or the
# group has collinear columns.
safe_group_solve <- function(x, y, ridge_eps = 1e-6){
  gram <- t(x) %*% x
  pp <- ncol(x)

  betain <- tryCatch(solve(gram) %*% t(x) %*% y, error = function(e) NULL)

  if (is.null(betain)){
    betain <- tryCatch(
      solve(gram + diag(ridge_eps * mean(diag(gram)), pp)) %*% t(x) %*% y,
      error = function(e) NULL
    )
  }

  if (is.null(betain)){
    betain <- MASS::ginv(gram) %*% t(x) %*% y
  }

  betain
}

# --- FIX (replaces both safe_group_solve AND the slow optimize()-loop) ---
# The df_X[l]>1 branch in svReg1 solves:
#     minimize_beta (1/(2N))||y - x %*% beta||^2 + threshold * ||beta||_2
# (see object_onedim in svreg.R -- this is EXACTLY the objective being
# minimized). This is a standard weighted group-lasso subproblem with a known
# closed-form proximal operator (group soft-thresholding). The original code
# solves it via a slow, serial coordinate-wise stats::optimize() loop
# (Friedman et al. 2010's suggested fallback for correlated groups), which
# is correct but becomes impractically slow as group size grows (e.g. 350
# genes) since it does p_l separate golden-section searches per outer sweep.
#
# FISTA (accelerated proximal gradient) solves the IDENTICAL convex problem
# -- same guaranteed global minimum, by convexity -- using vectorized
# O(N*p_l) matrix operations per iteration instead of p_l serial 1-D
# searches. It also has no rank/invertibility requirement (uses only
# matrix-vector products and a power-iteration Lipschitz estimate), so it
# ALSO resolves the earlier rank-deficiency crash as a side effect -- one fix
# for both problems, with no change to the model or the group definitions.
# --- FIX v2 (incorporates corrections after external review) ---
# Solves the identical convex group-lasso subproblem as v1, but:
#   - uses the EXACT largest singular value (via svd(), cheap since N<=75)
#     instead of a finite power-iteration estimate, which is not guaranteed
#     to be >= the true Lipschitz constant and could let FISTA take an
#     unsafe step size
#   - uses relative coefficient change as the primary convergence check
#     (FISTA is not monotone, so objective-value-only stopping is less
#     reliable), combined with an objective check
#   - checks for non-finite iterates and reports failure via an attribute
#     (rather than a hard stop(), which would abort a multi-hour run over
#     a single bad group/lambda/fold) -- the CALLER decides how to recover
#   - supports a warm start (beta_init), since svReg1 already warm-starts
#     across the outer lambda path
#   - uses adaptive restart (O'Donoghue & Candes 2015) for stability
#
# NOTE on exactness: this targets the same UNCONSTRAINED convex objective
# object_onedim() minimizes. The original solver constrains each coordinate
# to stats::optimize()'s search interval [-100, 100]; this replacement does
# not. For standardized regression problems the optimum essentially never
# reaches that bound, so this is not expected to matter in practice, but the
# two procedures are not literally identical optimizers -- convergence to
# the same point is expected assuming the original's bound is inactive.
fast_group_lasso_solve <- function(x, y, threshold, beta_init = NULL,
                                    tol = 1e-8, max_iter = 2000L, restart = TRUE){

  x <- as.matrix(x)
  y <- as.numeric(y)
  N <- nrow(x)
  pp <- ncol(x)

  if (pp == 0L) return(matrix(numeric(0), ncol = 1L))

  beta_prev <- if (is.null(beta_init)) numeric(pp) else as.numeric(beta_init)
  if (length(beta_prev) != pp) beta_prev <- numeric(pp)  # fall back if mismatched

  # Exact Lipschitz constant via largest singular value -- cheap here (N<=75),
  # and unlike a finite power iteration, not at risk of underestimating L.
  sv <- tryCatch(svd(x, nu = 0L, nv = 0L)$d, error = function(e) numeric(0))
  if (length(sv) == 0L || !is.finite(sv[1]) || sv[1] <= .Machine$double.eps){
    attr(beta_prev, "failed") <- TRUE
    return(matrix(beta_prev, ncol = 1L))
  }
  L <- sv[1]^2 / N
  step <- 0.99 / L

  objective <- function(beta){
    r <- y - as.numeric(x %*% beta)
    sum(r^2) / (2 * N) + threshold * sqrt(sum(beta^2))
  }

  z <- beta_prev
  t_k <- 1
  obj_prev <- objective(beta_prev)
  failed <- FALSE
  converged <- FALSE

  for (it in 1:max_iter){
    grad <- as.numeric(crossprod(x, as.numeric(x %*% z) - y)) / N
    u <- z - step * grad
    u_norm <- sqrt(sum(u^2))

    beta_new <- if (u_norm <= step * threshold) numeric(pp) else (1 - step * threshold / u_norm) * u

    # SAFETY CLIP: the original coordinate-wise solver implicitly bounds each
    # coefficient to [-100, 100] via stats::optimize()'s search interval. This
    # is not just an incidental detail -- on real, highly ill-conditioned data
    # (large collinear groups, p >> N), removing that bound allows a
    # self-reinforcing blowup across outer block-coordinate sweeps: an
    # overshoot in one group inflates the partial residual fed into the next
    # group's subproblem, which overshoots further, compounding each sweep.
    # This clip restores the same effective safeguard. In every well-posed
    # case validated so far the true solution stays far inside this range, so
    # the clip is inactive there and only engages in the pathological regime.
    beta_new <- pmin(pmax(beta_new, -100), 100)

    if (any(!is.finite(beta_new))){
      failed <- TRUE
      break
    }
    obj_new <- objective(beta_new)
    if (!is.finite(obj_new)){
      failed <- TRUE
      break
    }

    rel_change <- sqrt(sum((beta_new - beta_prev)^2)) / max(1, sqrt(sum(beta_prev^2)))

    t_new <- (1 + sqrt(1 + 4 * t_k^2)) / 2
    z_new <- beta_new + ((t_k - 1) / t_new) * (beta_new - beta_prev)

    if (restart && obj_new > obj_prev){
      z_new <- beta_new
      t_new <- 1
    }

    beta_prev <- beta_new
    z <- z_new
    t_k <- t_new
    obj_prev <- obj_new

    if (rel_change <= tol){
      converged <- TRUE
      break
    }
  }

  result <- matrix(beta_prev, ncol = 1L)
  attr(result, "converged") <- converged
  attr(result, "failed") <- failed
  attr(result, "iterations") <- it
  result
}
