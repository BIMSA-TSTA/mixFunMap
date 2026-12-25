test_that("strict null retry and repeated blocks retain the original tests", {
  n <- 16L
  ids <- paste0("p", seq_len(n))
  tt <- seq_len(10L)
  pheno <- sapply(seq_len(n), function(i)
    logistic_mu(c(1 + .05*cos(i), .65, 5 + sin(i)), tt) + .07*cos(i*tt))
  colnames(pheno) <- ids
  geno <- rbind(m1=seq_len(n) %% 2, m2=as.numeric(seq_len(n) > 8), m3=seq_len(n) %% 2)
  colnames(geno) <- ids
  s <- list(pheno=pheno, index=tt, K=diag(n) + .1, geno=geno,
            marker_map=data.frame(marker=rownames(geno), chr=1, pos=1:3),
            truth=list(has_Q=FALSE, has_K=TRUE, tau2_fit=c(.026,.052,.629)))
  cfg <- list(min_valid_fraction=.95, mixfunmap=list(
    max_outer=2L, max_resid_optim=40L, retry_max_outer=4L, retry_max_resid_optim=100L,
    tol_theta=1e-9, damp_alpha=.2, solver="henderson", reml_engine="henderson",
    association_test="wald", refresh_p3d_tests=TRUE, max_outer_snp=3L, retry_max_outer_snp=6L))
  fit <- fit_fixed_tau_retry(s,cfg)
  audit <- attr(fit,"fixed_tau_diagnostics")
  expect_true(audit$retried)
  expect_true(audit$computed_outer + audit$reused_outer == 6L)
  cfg$mixfunmap$max_outer <- 4L
  cfg$mixfunmap$max_resid_optim <- 100L
  direct <- fit_fixed_tau_retry(s,cfg)
  fields <- c("theta","b_hat","u_hat","Vbeta","ml_nll","phi","gamma","tau2")
  expect_true(identical(fit[fields], direct[fields],num.eq=FALSE))
  for (test in c("wald","p3d_lrt")) {
    scanner <- prepare_p3d_scan(fit,test)
    expect_equal(attr(scanner,"null_refreshes"),as.integer(test=="p3d_lrt"))
    for(limit in c(3L,6L)) {
      block <- function(i) scanner(geno[i,,drop=FALSE],limit,.05)$beta
      observed <- rbind(block(1:2),block(3))
      ref <- function(i) qkfunmap_scan(fit,geno[i,,drop=FALSE],
                           max_outer_snp=limit,tol_theta=.05,test=test)$beta
      expect_true(identical(observed,rbind(ref(1:2),ref(3)),num.eq=FALSE))
      expect_true(identical(block(1:3),ref(1:3),num.eq=FALSE))
      if (test == "p3d_lrt") expect_true(identical(observed,ref(1:3),num.eq=FALSE))
    }
    expect_error(scanner(geno[,n:1]),"order")
  }
  free <- fit_mixfunmap(pheno,tt,K=structure(s$K,dimnames=list(ids,ids)),
                        max_outer=2L,max_reml_optim=4L,verbose=FALSE)
  scanner <- prepare_p3d_scan(free,"p3d_lrt")
  base <- scan_mixfunmap(free,geno,test="p3d_lrt",max_outer_snp=3L)
  expect_true(identical(scanner(geno[,n:1],3L)$beta,base$beta,num.eq=FALSE))
})
