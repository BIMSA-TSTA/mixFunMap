genetic_test_data <- function(n=18L) {
  ids <- paste0("s",seq_len(n))
  tt <- c(0,1,3,4,6,8,11,12)
  i <- seq_len(n)
  Q <- cbind(x=sin(i*.37))
  K <- .7^abs(outer(i,i,"-")) + diag(.2,n)
  y <- vapply(i,function(a) (1+.18*sin(a)) * plogis((tt-5-cos(a))*(.48+.03*a/n)) +
              .015*sin(a*tt+.1*a), numeric(length(tt)))
  g <- outer(1:10,i,function(b,a) as.numeric((a^2 + b*a + 2*b) %% (b+2L) > b/2))
  colnames(K) <- rownames(K) <- colnames(y) <- rownames(Q) <- colnames(g) <- ids
  rownames(g) <- paste0("m",1:10)
  list(pheno=y,index=tt,Q=Q,K=K,geno=g,verbose=FALSE)
}

test_that("unstructured genetic covariance preserves marginal variances and spans all pairs", {
  for (p in 2:7) {
    spec <- full_genetic_spec(p)
    nfree <- choose(p,2)
    expect_equal(random_cov_n_rho(spec), nfree)
    v <- seq_len(p)^2
    expect_identical(make_random_param_cov(v,spec),diag(v))
    z <- seq(-.35,.55,length.out=nfree)
    G <- make_random_param_cov(v,spec,z)
    expect_identical(diag(G), v)
    expect_true(isSymmetric(G))
    expect_gt(min(eigen(G,symmetric=TRUE)$values),0)
    pos <- 0L
    for (i in 2:p) for (j in seq_len(i-1L)) {
      pos <- pos+1L
      ij <- c(i,j)
      prev <- seq_len(j-1L)
      A <- G[ij,ij]
      if(length(prev)) A <- A - G[ij,prev,drop=FALSE] %*%
        solve(G[prev,prev,drop=FALSE],G[prev,ij,drop=FALSE])
      expect_equal(stats::cov2cor(A)[1,2],z[pos],tolerance=1e-10)
    }
    vv <- c(stats::qlogis(.65),log(.2),log(v),atanh(z))
    got <- parse_var_vec(vv,p,random_cov=spec)
    expect_equal(got$Gpar,G,tolerance=1e-12)
    expect_equal(got$next_index,length(vv)+1L)
  }
  expect_error(full_genetic_matrix(1:3,full_genetic_spec(3),1:3),"partial")
  expect_error(full_genetic_matrix(1:3,full_genetic_spec(3),c(0,.2)),"partial")
  expect_error(full_genetic_matrix(1:3,full_genetic_spec(4),NULL),"dimension")
  expect_error(genetic_structure("compound"),"kinship_cov")
})

test_that("fixed covariance and P3D solve match direct marginal calculations", {
  d <- genetic_test_data()
  args <- c(d,list(var_method="fixed",max_outer=3L,
    var_init=list(phi=.6,gamma=.08,tau2=c(.05,.002,.2),random_rho=c(.32,-.2,.4))))
  a <- do.call(fit_mixfunmap,c(args,list(kinship_cov="unstructured")))
  b <- do.call(fit_mixfunmap,c(args,list(kinship_cov="full",engine="R_dense")))
  expect_true(a$usable && b$usable)
  expect_equal(a$theta,b$theta,tolerance=1e-7)
  expect_equal(unname(a$Vbeta),chol2inv(chol(b$XtVinvX)),tolerance=1e-7)
  expect_equal(a$ml_nll,b$ml_nll,tolerance=1e-7)
  expect_equal(unname(diag(a$genetic_covariance)),a$tau2)
  expect_identical(rownames(a$genetic_covariance),a$mean$par_names)
  expect_equal(a$genetic_correlation[2,1],.32)
  expect_equal(a$genetic_diagnostics$n_genetic_parameters,6)
  expect_identical(marker_var_init(a)$random_rho,a$random_rho)
  args$var_init$random_rho <- NULL
  d0 <- do.call(fit_mixfunmap,args)
  d1 <- do.call(fit_mixfunmap,c(args,list(kinship_cov="diagonal")))
  expect_identical(d0$theta,d1$theta)
  z <- do.call(fit_mixfunmap,c(args,list(kinship_cov="unstructured")))
  expect_equal(d0$theta,z$theta,tolerance=1e-9)
  expect_gt(max(abs(a$theta-z$theta)),1e-6)
  for(test in c("wald","p3d_lrt")){
    x <- scan_mixfunmap(a,test=test,max_outer_snp=3,optimization="auto")
    y <- scan_mixfunmap(a,test=test,max_outer_snp=3,optimization="legacy")
    expect_true(any(is.finite(x$beta[,"pval"])))
    expect_equal(x$beta,y$beta,tolerance=2e-7)
  }
})

test_that("Legendre batched BLUPs and a joint P3D variance carry full covariance", {
  d <- genetic_test_data(24L)
  a <- do.call(fit_mixfunmap,c(d,list(mean=mean_lop(4L),kinship_cov="unstructured",
    var_method="fixed",max_outer=3L,var_init=list(phi=.4,gamma=.1,tau2=rep(.01,5),
                       random_rho=seq(-.25,.34,length.out=10)))))
  u <- scan_mixfunmap(a,test="wald",max_outer_snp=4L)
  v <- scan_mixfunmap(a,test="wald",max_outer_snp=4L,optimization="legacy")
  expect_equal(u$beta,v$beta,tolerance=2e-7)
  expect_equal(a$genetic_diagnostics$n_genetic_parameters,15L)
  rho <- seq(-.25,.2,length.out=15)
  f <- list(tau2=1:6,phi=1,gamma=c(.1,.2),resid_rho=.5,random_rho=rho)
  expect_identical(joint_p3d_var_init(f)$random_rho,rho)
  spec <- list(kind="sad1_shared_phi_separate_gamma_correlated",fixed_phi=1,phi_upper=1)
  pars <- c(log(f$gamma),log(f$tau2),atanh(f$resid_rho),atanh(rho))
  p <- parse_var_vec(pars,6L,spec,full_genetic_spec(6L))
  expect_equal(p$random_rho,rho,tolerance=1e-12)
  expect_equal(p$resid_rho,.5)
  expect_equal(p$next_index,25L)
  expect_true(all(p$Gpar[1:3,4:6]!=0))
})

test_that("the free REML fit estimates correlations and rejects conflicting specifications", {
  d <- genetic_test_data(20L)
  fit <- do.call(fit_mixfunmap,c(d,list(kinship_cov="unstructured",
                    max_outer=2L,max_reml_optim=24L)))
  expect_true(fit$usable)
  expect_length(fit$random_rho,3L)
  expect_gt(max(abs(fit$random_rho)),1e-6)
  expect_true(all(is.finite(chol(fit$genetic_covariance))))
  expect_identical(fit$kinship_cov,"unstructured")
  expect_error(do.call(fit_mixfunmap,c(d,list(kinship_cov="full",
                   random_cov=list(kind="diagonal")))),"either kinship_cov")
  expect_error(do.call(fit_mixfunmap,c(d,list(kinship_cov="full",
                   residual=residual_auto(c("sad1","ar1"))))),"free diagonal")
  expect_error(do.call(fit_mixfunmap,c(d,list(kinship_cov="full",
                   var_method="fixed",var_init=list(phi=.5,gamma=.1,tau2=rep(.2,3),
                   random_rho=c(.2,.4))))),"partial correlations")
})

test_that("only a clearly inactive joint stopping boundary can skip a replay", {
  guard <- mixFunMap:::joint_stopping_ambiguous
  kind <- "logistic_joint"
  x <- c(-1e-3,-1e-5,-1e-6,-1e-4,-1e-5,1e-10)
  expect_true(guard(x,kind,TRUE))
  x[1] <- 5e-9
  expect_true(guard(x,kind,TRUE))
  x[1] <- 1e-5
  expect_false(guard(x,kind,TRUE))
  expect_true(guard(x,kind,FALSE))
  expect_true(guard(x,"logistic",TRUE))
  x[6] <- -1e-5
  expect_false(guard(x,kind,TRUE))
  expect_false(guard(x,kind,FALSE))
})

test_that("non-centred REML score agrees with the independent marginal formula", {
  d <- genetic_test_data(16L)
  K <- stabilize_kinship(d$K)
  ctx <- prepare_henderson_kinship(K)
  X <- cbind(1,d$Q)
  for (joint in c(FALSE,TRUE)) {
    p <- if(joint)6L else 5L
    s <- full_genetic_spec(p)
    if (joint) {
      tt <- rep(d$index,2)
      y <- rbind(d$pheno,.83*d$pheno)
      th <- c(1,.4,5,.83,.4,6)
      mf <- make_logistic_joint_mean(th)
      r <- list(kind="sad1_shared_phi_separate_gamma_correlated",fixed_phi=1,
                phi_upper=1,rho_upper=.95,n_time_env=length(d$index))
      v <- c(log(c(.07,.09)),log(rep(.03,p)),atanh(.36),.33*sin(1:15))
    } else {
      tt <- d$index
      y <- d$pheno
      mf <- mean_lop(4L)
      th <- c(.3,.1,.2,.1,.01)
      r <- list(kind="sad1")
      v <- c(stats::qlogis(.6),log(.07),log(rep(.03,p)),.33*sin(1:10))
    }
    theta <- matrix(rep(th,each=ncol(y)),nrow=ncol(y))
    lin <- build_linearized_mats(y,tt,theta,X,mf)
    n <- ncol(y)
    nt <- nrow(y)
    fn <- make_full_score(lin$ytil,lin$Xstar,lin$Zstar,n,nt,p,r,s,ctx)
    ref <- function(u)reml_nll(u,lin$ytil,lin$Xstar,lin$Zstar,K,n,nt,p,r,s,"dense",NULL)
    grad <- vapply(seq_along(v),function(i){
      h <- numeric(length(v)); h[i] <- 1e-5
      (ref(v+h)-ref(v-h))/(2e-5)
    },0)
    expect_equal(fn(v)$value,ref(v),tolerance=1e-9)
    expect_lt(max(abs(grad-fn(v)$gradient)/pmax(1,abs(grad))),3e-5)
    if (joint) {
      sp <- s
      sp$logdet_penalty <- 1
      pen <- make_full_score(lin$ytil,lin$Xstar,lin$Zstar,n,nt,p,r,sp,ctx)
      G <- parse_var_vec(v,p,r,s)$Gpar
      expect_equal(pen(v)$value - fn(v)$value,-log(det(stats::cov2cor(G))),tolerance=1e-8)
      expect_equal(pen(v)$gradient-fn(v)$gradient,c(numeric(9),2*tanh(v[10:24])),
                   tolerance=1e-10)
    }
  }
})

test_that("nearly singular full genetic correlations keep the correct physical units", {
  d <- genetic_test_data(17L)
  z <- c(.1,-.88,.999,-.14,-.98,.999,.14,-.99,.998,.999)
  expect_true(needs_genetic_factor(full_genetic_spec(5L),z))
  expect_false(needs_genetic_factor(NULL,NULL))
  arg <- c(d,list(mean=mean_lop(4L),kinship_cov="full",var_method="fixed",
    max_outer=4L,var_init=list(phi=.4,gamma=.1,tau2=seq(.01,.05,.01),random_rho=z)))
  a <- do.call(fit_mixfunmap,arg)
  b <- do.call(fit_mixfunmap,c(arg,list(engine="R_dense")))
  expect_true(a$usable && b$usable && a$genetic_diagnostics$partial_boundary)
  expect_equal(a$theta,b$theta,tolerance=1e-7)
  expect_equal(as.numeric(a$u_hat),as.numeric(b$u_hat),tolerance=1e-7)
  expect_equal(a$ml_nll,b$ml_nll,tolerance=1e-7)
  z1 <- scan_mixfunmap(a,test="wald",max_outer_snp=3L)
  z2 <- scan_mixfunmap(a,test="wald",max_outer_snp=3L,optimization="legacy")
  expect_equal(z1$beta,z2$beta,tolerance=5e-7)
})

test_that("a joint penalty is explicit and leaves boundary protection in force", {
  d <- genetic_test_data(18L)
  arg <- list(pheno_env1=d$pheno,pheno_env2=d$pheno*.79,index=d$index,
              Q=d$Q,K=d$K,verbose=FALSE,phi_mode="fixed_one",
              max_outer=2L,max_reml_optim=4L)
  expect_error(do.call(fit_mixfunmap_joint,c(arg,list(genetic_logdet_penalty=1))),
               "genetic_logdet_penalty")
  arg$kinship_cov <- "full"
  expect_error(do.call(fit_mixfunmap_joint,c(arg,list(genetic_logdet_penalty=-.1))),
               "genetic_logdet_penalty")
  a <- do.call(fit_mixfunmap_joint,c(arg,list(genetic_logdet_penalty=1)))
  expect_true(isTRUE(a$usable))
  expect_equal(a$genetic_logdet_penalty,1)
  expect_length(a$random_rho,15L)
  expect_equal(a$random_cov$logdet_penalty,1)
  a$random_rho[1] <- .999
  expect_true(joint_variance_boundary(a))
})
