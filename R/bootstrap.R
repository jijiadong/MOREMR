omr_update_EM_JAB <- function(ny, nx, num_per, l.j, Z, numCore, two_study) {
  num_snp <- length(l.j)
  num_x <- length(nx)

  B <- 500L
  seq_bootstrap <- matrix(0, nrow = B, ncol = num_snp)
  for (i in seq_len(B)) {
    seq_bootstrap[i, ] <- sample(seq_len(num_snp), num_snp, replace = TRUE)
  }

  cluster <- NULL
  if (numCore > 1L) {
    cluster <- parallel::makePSOCKcluster(numCore)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, .libPaths, .libPaths())
  }

  batch_size <- max(1, ceiling(B / (numCore * 4)))
  batches <- split(seq_len(B), ceiling(seq_len(B) / batch_size))
  batch_results <- moremr_lapply(cluster, batches, bootstrap_batch, seq_bootstrap,
                                ny, nx, num_per, l.j, Z, two_study)
  tmp_update <- do.call(rbind, batch_results)
  colnames(tmp_update) <- c(paste0("alpha_", seq_len(num_x)),
                            paste0("sigma_beta_", seq_len(num_x)),
                            "sigma_gamma", "LogL_new")

  valid_rows <- complete.cases(tmp_update)
  successful_iterations <- sum(valid_rows)
  if (successful_iterations < B * 0.8) {
    warning(sprintf("Only %d of %d bootstrap fits succeeded. Estimates may be unreliable.",
                    successful_iterations, B), call. = FALSE)
  }
  tmp_update_clean <- tmp_update[valid_rows, , drop = FALSE]
  if (nrow(tmp_update_clean) < 10L) {
    stop("Fewer than 10 bootstrap fits succeeded.", call. = FALSE)
  }

  alpha_update <- sapply(seq_len(num_x), function(i) {
    median(tmp_update[, i], na.rm = TRUE)
  })
  sigma_beta_update <- sapply(seq_len(num_x), function(i) {
    num_snp * mean(tmp_update[, i + num_x], na.rm = TRUE)
  })
  sigma_gamma_update <- num_snp * mean(tmp_update[, 2 * num_x + 1], na.rm = TRUE)

  tmp_alpha <- tmp_update_clean[, seq_len(num_x), drop = FALSE]
  successful_indices <- which(valid_rows)
  snp_in_bootstrap <- vector("list", num_snp)
  for (i in seq_along(successful_indices)) {
    unique_snps <- unique(seq_bootstrap[successful_indices[i], ])
    for (snp in unique_snps) {
      snp_in_bootstrap[[snp]] <- c(snp_in_bootstrap[[snp]], i)
    }
  }

  jackknife_results <- moremr_lapply(cluster, snp_in_bootstrap, jackknife_sd, tmp_alpha)
  se_jack <- do.call(rbind, jackknife_results)
  se <- sapply(seq_len(num_x), function(i) {
    jackknife_samples <- se_jack[, i]
    sqrt(sum((jackknife_samples - mean(jackknife_samples, na.rm = TRUE))^2,
             na.rm = TRUE) * ((num_snp - 1) / num_snp))
  })
  z_stat <- ifelse(is.na(se) | se == 0, NA, alpha_update / se)
  p_value <- ifelse(is.na(z_stat), NA, 2 * pnorm(abs(z_stat), lower.tail = FALSE))

  list(alpha = alpha_update, sigma_beta = sigma_beta_update,
       sigma_gamma = sigma_gamma_update, se = se, z_stat = z_stat,
       pvalue = p_value)
}

moremr_lapply <- function(cluster, x, fun, ...) {
  if (is.null(cluster)) {
    return(lapply(x, fun, ...))
  }
  parallel::parLapply(cluster, x, fun, ...)
}

bootstrap_batch <- function(batch, seq_bootstrap, ny, nx, num_per, l.j, Z, two_study) {
  num_x <- length(nx)
  batch_results <- matrix(NA, nrow = length(batch), ncol = 2 * num_x + 2)
  for (idx in seq_along(batch)) {
    batch_results[idx, ] <- tryCatch({
      rows <- seq_bootstrap[batch[idx], ]
      iter <- Iteration_update_EM_JAB(ny, nx, num_per, as.numeric(l.j[rows]),
                                      as.matrix(Z[rows, , drop = FALSE]), two_study)
      sigma_inverse_size <- (num_x + 1)^2
      c(iter[seq_len(2 * num_x + 1)], iter[2 * num_x + 2 + sigma_inverse_size])
    }, error = function(e) {
      rep(NA, 2 * num_x + 2)
    })
  }
  batch_results
}

jackknife_sd <- function(exclude_indices, tmp_alpha) {
  tryCatch({
    seq_keep <- setdiff(seq_len(nrow(tmp_alpha)), exclude_indices)
    if (length(seq_keep) > 1) {
      return(apply(tmp_alpha[seq_keep, , drop = FALSE], 2, sd, na.rm = TRUE))
    }
    rep(NA, ncol(tmp_alpha))
  }, error = function(e) {
    rep(NA, ncol(tmp_alpha))
  })
}
