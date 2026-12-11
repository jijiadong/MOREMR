Iteration_update_EM_JAB <- function(ny, nx, num_per, l.j, Z, two_study = TRUE) {

  num_snp <- length(l.j)
  num_x <- length(nx)
  z_1j <- Z[, 1]^2
  z_2j <- matrix(0, nrow = num_snp, ncol = num_x)
  for (i in 2 : (num_x + 1)) {
    z_2j[, i - 1] <- Z[, i]^2
  }
  z_12 <- matrix(0, nrow = num_snp, ncol = num_x)
  for (i in 2 : (num_x + 1)) {
    z_12[, i - 1] <- Z[, 1] * Z[, i]
  }
  x1 <- matrix(0, nrow = num_snp, ncol = num_x)
  for (i in 1:num_x) {
    x1[, i] <- l.j * nx[i]
  }

  # 初始参数估计
  sigma_beta_loop <- c()
  for (i in 1:num_x) {
    lmod_1 <- lm(z_2j[, i] ~ x1[, i])
    sigma_beta_loop[i] <- coef(lmod_1)[2]
  }
  x2 <- matrix(0, nrow = num_snp, ncol = num_x)
  for (i in 1:num_x) {
    x2[, i] <- l.j * sqrt(ny) * sqrt(nx[i])
  }
  rho_0 <- c()
  for (i in 1:num_x) {
    lmod_2 <- lm(z_12[, i] ~ x2[, i])
    rho_0[i] <- coef(lmod_2)[1]
  }
  sigma_inverse_loop <- diag(num_x + 1)
  alpha_loop <- c()
  for (i in 1:num_x) {
    alpha_loop[i] <- mean(z_12[, i]) / (mean(l.j) * sqrt(ny) * sqrt(nx[i]) + num_snp) / sigma_beta_loop[i]
  }
  x3 <- l.j * ny + num_snp
  lmod_3 <- lm(z_1j ~ x3)
  alpha_sigma_beta_loop <- c()
  for (i in 1:num_x) {
    alpha_sigma_beta_loop[i] <- coef(lmod_3)[2] -(alpha_loop[i]^2) * sigma_beta_loop[i]
  }
  sigma_gamma_loop <- mean(alpha_sigma_beta_loop)

  iter <- 100

  # EM迭代开始

  ###第一次迭代
  num_iter <- 1
  out <- EM_update(ny, nx, num_snp, num_per, sigma_inverse_loop, alpha_loop,
                   sigma_beta_loop, sigma_gamma_loop, l.j, Z)
  alpha_loop <- out[1 : num_x]
  sigma_beta_loop <- out[(num_x + 1) : (num_x + num_x)]
  if (out[2 * num_x + 1] < 0) {
    sigma_gamma_loop <- 0
  }else {
    sigma_gamma_loop <- out[2 * num_x + 1]
  }
  LogL_new <- out[2 * num_x + 2]

  ###第二次迭代
  num_iter <- num_iter + 1
  out <- EM_update(ny, nx, num_snp, num_per, sigma_inverse_loop, alpha_loop,
                   sigma_beta_loop, sigma_gamma_loop, l.j, Z)
  alpha_loop <- out[1 : num_x]
  sigma_beta_loop <- out[(num_x + 1) : (num_x + num_x)]
  if (out[2 * num_x + 1] < 0) {
    sigma_gamma_loop <- 0
  }else {
    sigma_gamma_loop <- out[2 * num_x + 1]
  }
  LogL_new <- out[2 * num_x + 2]

  ###第三次及以后迭代
  num_iter <- num_iter + 1
  LogL_old <- LogL_new
  while (num_iter <= iter) {
    out <- EM_update(ny, nx, num_snp, num_per, sigma_inverse_loop, alpha_loop,
                     sigma_beta_loop, sigma_gamma_loop, l.j, Z)
    alpha_loop <- out[1 : num_x]
    sigma_beta_loop <- out[(num_x + 1) : (num_x + num_x)]
    if (out[2 * num_x + 1] < 0) {
      sigma_gamma_loop <- 0
    }else {
      sigma_gamma_loop <- out[2 * num_x + 1]
    }
    LogL_new <- out[2 * num_x + 2]
    flag <- LogL_new-LogL_old
    if(flag <1e-03| is.na(flag)){
      break
    }
    LogL_old <- LogL_new
    num_iter <- num_iter + 1
  }


  return(c(alpha_loop, sigma_beta_loop, sigma_gamma_loop,
           sigma_inverse_loop, LogL_new, flag))
}
