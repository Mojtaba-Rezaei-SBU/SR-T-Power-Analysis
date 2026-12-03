# SR-T confirmatory power simulation | version 1.0.0
# Open in RStudio Desktop and click Source (not Run). See README_FA.md.
# This file is self-contained; no input data files are required.
# ======================== USER SETTINGS ========================
RUN_MODE <- "pilot"        # "pilot", "main", "extended", or "all"
USE_PARALLEL <- TRUE       # FALSE = sequential execution
MAX_WORKERS <- 2L          # upper limit; at least one core is left free if possible
RUN_KR <- TRUE             # optional Kenward-Roger on a fixed subset
OUTPUT_ROOT <- file.path(path.expand("~"), "SR_T_confirmatory_results")
# Scientific settings: do NOT change unless documenting a new analysis.
CFG <- list(
  version = "1.0.0", seed_final = 20261206L, seed_pilot = 20261207L,
  alpha = 0.05, target_power = 0.80, alternative = "two-sided",
  endpoint = "SR-T", independent_unit = "dyad",
  model_formula = "SR_T_dyad ~ Condition + Period + Topic + ConditionOrder + TopicOrder + (1 | Dyad)",
  pilot_reps = 30L,
  main_reps = 5000L, comparison_reps = 2000L, sensitivity_reps = 1500L,
  kr_reps = 500L, block_size = 50L,
  sizes = c(62L, 58L, 64L), dz = c(0, .35, .41), dropout = c(0, .10, .15),
  dyad_sd = .40, person_sd = .25, residual_sd = 1,
  period = .20, topic = .15, condition_order = .10, topic_order = .10,
  carryover = 0, central_w = 0, central_b = 0,
  sensitivity_w = .25, sensitivity_b = .30,
  allocations = list(`58` = matrix(c(8,7,7,7, 7,7,7,8), 2, byrow=TRUE),
                     `62` = matrix(c(8,8,7,8, 8,7,8,8), 2, byrow=TRUE),
                     `64` = matrix(8L, 2, 4)),
  optimizers = c("bobyqa", "nloptwrap"), maxeval = 20000L,
  singular_tol = 1e-4, boundary_variance = 1e-8, estimate_tol = 1e-7,
  type1_abs_max = .01, type1_upper_max = .065,
  cran = "https://cloud.r-project.org"
)
# ====================== END USER SETTINGS =======================
# No need to edit anything below this line.
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
           VECLIB_MAXIMUM_THREADS="1", BLIS_NUM_THREADS="1")
options(timeout=max(600, getOption("timeout")))

stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")
log_line <- function(path, ...) {
  x <- paste0("[", stamp(), "] ", paste(..., collapse=" "))
  cat(x, "\n", sep=""); flush.console()
  cat(x, "\n", file=path, append=TRUE, sep="")
}
clean_text <- function(x) {
  x <- as.character(x); x <- x[!is.na(x) & nzchar(x)]
  gsub("[\r\n\t]+", " ", paste(x, collapse=" | "))
}
# Checkpoints are immutable. Derived files can be rebuilt after interruption.
commit <- function(tmp, dest, replace=FALSE) {
  if (file.exists(dest)) {
    if (!replace) stop("Refusing to overwrite checkpoint: ", dest)
    if (!file.remove(dest)) stop("Cannot replace output (close Excel/viewer): ", dest)
  }
  if (!file.rename(tmp, dest)) stop("Cannot commit file: ", dest)
  invisible(dest)
}
atomic_rds <- function(x, dest) {
  tmp <- tempfile(".tmp_", tmpdir=dirname(dest)); on.exit(unlink(tmp), add=TRUE)
  saveRDS(x, tmp); commit(tmp, dest)
}
write_csv <- function(x, dest, gzip=FALSE) {
  tmp <- tempfile(".tmp_", tmpdir=dirname(dest)); on.exit(unlink(tmp), add=TRUE)
  if (gzip) {
    con <- gzfile(tmp, "wt", encoding="UTF-8")
    tryCatch(utils::write.csv(x, con, row.names=FALSE, na=""), finally=close(con))
  } else utils::write.csv(x, tmp, row.names=FALSE, na="", fileEncoding="UTF-8")
  commit(tmp, dest, replace=TRUE)
}
write_text <- function(x, dest) {
  tmp <- tempfile(".tmp_", tmpdir=dirname(dest)); on.exit(unlink(tmp), add=TRUE)
  writeLines(x, tmp, useBytes=TRUE); commit(tmp, dest, replace=TRUE)
}
setup_packages <- function(cfg, log) {
  options(repos=c(CRAN=cfg$cran))
  # Use a writable R library; a user library does not require admin privileges.
  if (file.access(.libPaths()[1], 2) != 0) {
    lib <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed=TRUE)[[1]][1]
    if (is.na(lib) || !nzchar(lib)) lib <- file.path(path.expand("~"), "R", paste0("library-", getRversion()))
    lib <- path.expand(lib); dir.create(lib, recursive=TRUE, showWarnings=FALSE)
    .libPaths(c(lib, .libPaths()))
  }
  required <- c("lme4", "lmerTest", "jsonlite")
  want <- unique(c(required, if (RUN_KR) "pbkrtest"))
  for (p in want) if (!requireNamespace(p, quietly=TRUE)) {
    log_line(log, "Installing package:", p, "from", cfg$cran)
    tryCatch(utils::install.packages(p, dependencies=NA, Ncpus=1L),
             error=function(e) log_line(log, "Installation error:", conditionMessage(e)))
  }
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Required packages unavailable: ", paste(missing, collapse=", "), ". See Console / README.")
  kr_available <- RUN_KR && requireNamespace("pbkrtest", quietly=TRUE)
  if (RUN_KR && !kr_available) log_line(log, "KR unavailable; no KR results will be fabricated.")
  # Record the numerical dependency versions, not unrelated IDE packages.
  db <- installed.packages()
  roots <- unique(c(required, if (kr_available) "pbkrtest"))
  deps <- tools::package_dependencies(roots, db=db, which=c("Depends","Imports","LinkingTo"), recursive=TRUE)
  pkgs <- sort(unique(c(roots, unlist(deps)))); pkgs <- setdiff(pkgs, "R")
  versions <- setNames(vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1)), pkgs)
  list(kr=kr_available, versions=versions)
}

make_scenarios <- function(cfg, pilot, kr) {
  # Stable scenario IDs across modes and worker counts.
  rows <- list(); sid <- 0L
  add <- function(n, q, dz, w, b, label, stage, reps) {
    sid <<- sid+1L
    key <- stage=="main" && q==.15
    rows[[sid]] <<- data.frame(id=sprintf("S%02d", sid), stream=sid, n=n, q=q, dz=dz,
      beta=dz*sqrt(cfg$residual_sd^2+cfg$period^2+cfg$topic^2), w=w, b=b,
      scenario=label, stage=stage, planned_reps=as.integer(reps),
      kr_planned=as.integer(if (key && kr) min(cfg$kr_reps, reps) else 0L), stringsAsFactors=FALSE)
  }
  for (q in cfg$dropout) for (dz in c(0,.41))
    add(62L,q,dz,cfg$central_w,cfg$central_b,"central","main",cfg$main_reps)
  for (n in cfg$sizes) for (q in cfg$dropout) for (dz in cfg$dz) {
    if (n==62 && dz %in% c(0,.41)) next
    add(n,q,dz,cfg$central_w,cfg$central_b,"central","extended",cfg$comparison_reps)
  }
  for (dz in c(0,.41)) {
    add(62L,.15,dz,cfg$sensitivity_w,0,"dyad_period_025","extended",cfg$sensitivity_reps)
    add(62L,.15,dz,0,cfg$sensitivity_b,"slope_030","extended",cfg$sensitivity_reps)
  }
  sc <- do.call(rbind,rows)
  if (pilot) {
    sc <- sc[sc$stage=="main" | sc$scenario!="central",,drop=FALSE]
    sc$planned_reps <- cfg$pilot_reps
    sc$kr_planned <- ifelse(sc$kr_planned>0, cfg$pilot_reps, 0L)
  }
  # Exact marginal moments for the allocated four-cell design. The nominal dz
  # remains the prior balanced-design calibration, even in sensitivity cases.
  sc$realized_marginal_dz <- vapply(seq_len(nrow(sc)), function(i) {
    s <- sc[i,]; ct <- colSums(cfg$allocations[[as.character(s$n)]])
    offs <- rep(c(-cfg$period-cfg$topic,-cfg$period+cfg$topic,
                  cfg$period+cfg$topic,cfg$period-cfg$topic), ct)
    (s$beta+mean(offs))/sqrt(cfg$residual_sd^2+2*s$w^2+s$b^2+mean((offs-mean(offs))^2))
  }, numeric(1))
  sc$adjusted_effect <- sc$beta/sqrt(cfg$residual_sd^2+2*sc$w^2+sc$b^2)
  sc
}

# Data generation matches prior confirmatory Python model, not its RNG bytes.
# Individual data are generated before averaging; only whole dyads drop out.
generate_data <- function(s, seed, cfg) {
  assign(".Random.seed", seed, envir=.GlobalEnv)
  n <- s$n; counts <- cfg$allocations[[as.character(n)]]
  cells <- unlist(lapply(1:2, function(g) sample(rep(0:3, counts[g,]))), use.names=FALSE)
  co <- cells %/% 2L; to <- cells %% 2L
  d <- expand.grid(Person=1:2, Period=0:1, Dyad=seq_len(n), KEEP.OUT.ATTRS=FALSE)
  d$Gender <- rep(rep(c("WW","MM"), each=n/2), each=4)
  d$ConditionOrder <- co[d$Dyad]; d$TopicOrder <- to[d$Dyad]
  d$Condition <- as.integer(d$Period==d$ConditionOrder) # COG=1, IEG=0
  d$Topic <- as.integer(d$Period!=d$TopicOrder)         # B=1, A=0
  u <- rnorm(n,0,cfg$dyad_sd); v <- matrix(rnorm(2*n,0,cfg$person_sd),n,2)
  e <- rnorm(nrow(d),0,cfg$residual_sd)
  w <- matrix(rnorm(2*n,0,s$w),n,2); b <- rnorm(n,0,s$b)
  d$SR_T_individual <- s$beta*d$Condition + cfg$period*d$Period + cfg$topic*d$Topic +
    cfg$condition_order*d$ConditionOrder + cfg$topic_order*d$TopicOrder +
    u[d$Dyad] + v[cbind(d$Dyad,d$Person)] + e +
    w[cbind(d$Dyad,d$Period+1L)] + b[d$Dyad]*d$Condition
  keep <- runif(n)>=s$q
  # expand.grid orders Person fastest, then Period, then Dyad.
  a <- d[d$Person==1L,c("Dyad","Period","Condition","Topic","ConditionOrder","TopicOrder","Gender")]
  a$SR_T_dyad <- colMeans(matrix(d$SR_T_individual, nrow=2L))
  a <- a[keep[a$Dyad],,drop=FALSE]; a$Dyad <- factor(a$Dyad)
  list(data=a, counts=counts, cells=cells, retained=sum(keep), individual=d, keep=keep)
}

blank_row <- function(method, retained, nobs) {
  data.frame(method=method, retained=retained, nobs=nobs, success=FALSE,
    fit_attempted=FALSE, fit_success=FALSE, converged=NA, singular=NA, boundary=NA,
    estimate=NA_real_, se=NA_real_, df=NA_real_, p=NA_real_, lo=NA_real_, hi=NA_real_,
    re_variance=NA_real_, residual_variance=NA_real_, optimizer="", attempts=0L,
    warning_count=0L, warnings="", messages="", errors="", stringsAsFactors=FALSE)
}
# Capture every warning, message and exception, including recovered attempts.
capture_call <- function(expr) {
  w <- m <- character(); e <- ""
  value <- tryCatch(withCallingHandlers(expr,
    warning=function(c) {w <<- c(w,conditionMessage(c)); invokeRestart("muffleWarning")},
    message=function(c) {m <<- c(m,conditionMessage(c)); invokeRestart("muffleMessage")}),
    error=function(c) {e <<- conditionMessage(c); NULL})
  list(value=value,w=w,m=m,e=e)
}
fit_adjusted <- function(d, retained, cfg) {
  r <- blank_row("Adjusted_t",retained,nrow(d))
  z <- capture_call({
    a <- d[d$Condition==1L,,drop=FALSE]; b <- d[d$Condition==0L,,drop=FALSE]
    b <- b[match(a$Dyad,b$Dyad),,drop=FALSE]
    dd <- data.frame(D=a$SR_T_dyad-b$SR_T_dyad, dP=a$Period-b$Period, dT=a$Topic-b$Topic)
    if (nrow(dd)<=3 || qr(model.matrix(~dP+dT,dd))$rank!=3) stop("Contrast rank/df failure")
    lm(D~dP+dT, data=dd)
  })
  r$fit_attempted <- TRUE; r$attempts <- 1L
  r$warning_count <- length(z$w); r$warnings <- clean_text(z$w); r$messages <- clean_text(z$m); r$errors <- clean_text(z$e)
  if (is.null(z$value)) return(r)
  r$fit_success <- TRUE
  tt <- capture_call(coef(summary(z$value))["(Intercept)",])
  r$warning_count <- r$warning_count+length(tt$w); r$warnings <- clean_text(c(r$warnings,tt$w)); r$messages <- clean_text(c(r$messages,tt$m)); r$errors <- clean_text(c(r$errors,tt$e))
  if (is.null(tt$value)) return(r)
  x <- tt$value; r$estimate <- unname(x[1]); r$se <- unname(x[2]); r$df <- df.residual(z$value); r$p <- unname(x[4])
  finish_inference(r,cfg)
}
finish_inference <- function(r,cfg) {
  r$success <- all(is.finite(c(r$estimate,r$se,r$df,r$p))) && r$se>0 && r$df>0 && r$p>=0 && r$p<=1
  if (r$success) {
    crit <- qt(1-cfg$alpha/2,r$df); r$lo <- r$estimate-crit*r$se; r$hi <- r$estimate+crit*r$se
    r$success <- all(is.finite(c(r$lo,r$hi)))
  }
  if (!r$success) r$errors <- clean_text(c(r$errors,"Invalid coefficient inference"))
  r
}
fit_lmm <- function(d, retained, do_kr, cfg) {
  methods <- c("Satterthwaite", if (do_kr) "Kenward-Roger")
  r <- blank_row(methods[1],retained,nrow(d))
  fm <- stats::as.formula(cfg$model_formula)
  if (nrow(d)<=6 || qr(model.matrix(~Condition+Period+Topic+ConditionOrder+TopicOrder,d))$rank!=6) {
    r$errors <- "Fixed-effect design rank/df failure"
    return(do.call(rbind,lapply(methods,function(m) {r$method<-m;r})))
  }
  r$fit_attempted <- TRUE; f <- NULL; ww <- mm <- ee <- character()
  for (opt in cfg$optimizers) {
    r$attempts <- r$attempts+1L; r$optimizer <- opt
    ctrl <- lme4::lmerControl(optimizer=opt, check.rankX="stop.deficient",
      optCtrl=if (opt=="bobyqa") list(maxfun=cfg$maxeval) else list(maxeval=cfg$maxeval))
    z <- capture_call(lmerTest::lmer(fm, data=d, REML=TRUE, control=ctrl))
    ww <- c(ww, if(length(z$w)) paste0(opt,": ",z$w)); mm <- c(mm, if(length(z$m)) paste0(opt,": ",z$m))
    if (nzchar(z$e)) ee <- c(ee,paste0(opt,": ",z$e))
    f <- z$value; r$converged <- FALSE; r$singular <- NA; r$boundary <- NA
    r$re_variance <- NA_real_; r$residual_variance <- NA_real_
    if (is.null(f)) next
    if (!inherits(f,"lmerModLmerTest")) {ee <- c(ee,paste0(opt,": lmerTest object unavailable")); next}
    oi <- f@optinfo; cv <- oi$conv; msgs <- unlist(cv$lme4$messages)
    if (length(msgs)) mm <- c(mm,paste0(opt,": ",msgs))
    # Singular boundary alone is not a convergence failure.
    bad <- msgs[!grepl("boundary.*singular",msgs,ignore.case=TRUE)]
    r$converged <- (is.null(cv$opt)||all(cv$opt==0)) && (is.null(cv$lme4$code)||all(cv$lme4$code==0)) && !length(bad)
    r$singular <- lme4::isSingular(f,tol=cfg$singular_tol)
    r$re_variance <- as.numeric(lme4::VarCorr(f)[["Dyad"]][1,1]); r$residual_variance <- sigma(f)^2
    r$boundary <- is.finite(r$re_variance) && r$re_variance<=cfg$boundary_variance
    r$fit_success <- isTRUE(r$converged) && all(is.finite(lme4::fixef(f))) &&
      is.finite(r$re_variance) && r$re_variance>=0 && is.finite(r$residual_variance) && r$residual_variance>0
    if (r$fit_success) break
    ee <- c(ee,paste0(opt,": nonconvergence or invalid fitted model"))
  }
  r$warning_count <- length(ww); r$warnings <- clean_text(ww); r$messages <- clean_text(mm); r$errors <- clean_text(ee)
  do.call(rbind,lapply(methods,function(m) {
    a <- r; a$method <- m
    if (!a$fit_success) return(a)
    # Actual package-based denominator df; no normal or contrast substitution.
    z <- capture_call(coef(summary(f,ddf=m))["Condition",])
    a$warning_count <- a$warning_count+length(z$w); a$warnings <- clean_text(c(a$warnings,z$w)); a$messages <- clean_text(c(a$messages,z$m)); a$errors <- clean_text(c(a$errors,z$e))
    if (is.null(z$value)) return(a)
    x <- z$value
    a$estimate <- unname(x["Estimate"]); a$se <- unname(x["Std. Error"])
    a$df <- unname(x["df"]); a$p <- unname(x["Pr(>|t|)"])
    finish_inference(a,cfg)
  }))
}
one_rep <- function(task,s,cfg) {
  i <- task$i; do_kr <- i<=s$kr_planned
  # Programming/data generation failures are not swallowed; rerun the block.
  g <- generate_data(s,task$seed,cfg); d <- g$data
  # Unexpected infrastructure/programming errors propagate; expected fit and
  # inference errors are captured by each estimator's capture_call.
  a <- fit_adjusted(d,g$retained,cfg)
  b <- fit_lmm(d,g$retained,do_kr,cfg)
  r <- rbind(a,b)
  r$id <- s$id; r$rep <- i; r$n <- s$n; r$q <- s$q; r$dz <- s$dz; r$beta <- s$beta
  r$scenario <- s$scenario; r$stage <- s$stage; r$w <- s$w; r$b <- s$b
  r$reject <- r$success & !is.na(r$p) & r$p<cfg$alpha
  r$cover <- ifelse(r$success,r$lo<=s$beta & r$hi>=s$beta,NA)
  r
}

# ------------------------- Reproducibility -----------------------
scenario_seeds <- function(sc, seed) {
  RNGkind("L'Ecuyer-CMRG", normal.kind="Inversion", sample.kind="Rejection"); set.seed(seed)
  root <- .Random.seed; ans <- list()
  for (k in seq_len(max(sc$stream))) {
    j <- which(sc$stream==k)
    if (length(j)) {
      st <- root; ss <- vector("list",sc$planned_reps[j])
      for (i in seq_along(ss)) {ss[[i]] <- st; st <- parallel::nextRNGSubStream(st)}
      ans[[sc$id[j]]] <- ss
    }
    root <- parallel::nextRNGStream(root)
  }
  ans
}
preflight <- function(sc,seeds,cfg,log) {
  s <- sc[sc$n==62 & sc$q==0 & sc$dz==.41 & sc$scenario=="central",,drop=FALSE][1,]
  seed <- seeds[[s$id]][[1]]; g <- generate_data(s,seed,cfg); g2 <- generate_data(s,seed,cfg)
  stopifnot(identical(g,g2),g$retained==62L,nrow(g$data)==124L,
            all(rowSums(g$counts)==31), identical(as.integer(colSums(g$counts)),c(16L,15L,15L,16L)))
  for (n in cfg$sizes) {
    ct <- cfg$allocations[[as.character(n)]]
    stopifnot(all(rowSums(ct)==n/2),sum(ct)==n,max(colSums(ct))-min(colSums(ct))<=1)
    stopifnot(sum(ct[,1:2])==n/2,sum(ct[,c(1,3)])==n/2)
  }
  stopifnot(all(table(g$data$Dyad,g$data$Condition)==1),all(table(g$data$Dyad,g$data$Topic)==1),
            all(table(g$data$Dyad,g$data$Period)==1), all(sc$beta[sc$dz==0]==0),
            isTRUE(all.equal(g$data$SR_T_dyad,colMeans(matrix(g$individual$SR_T_individual,2L)))))
  # A separate fixed substream for the smoke test (not counted as a replicate).
  check_seed <- parallel::nextRNGSubStream(seeds[[s$id]][[length(seeds[[s$id]])]])
  s$kr_planned <- if (any(sc$kr_planned>0)) 1L else 0L
  check <- one_rep(list(i=1L,seed=check_seed),s,cfg)
  a <- check[check$method=="Adjusted_t",]; b <- check[check$method=="Satterthwaite",]
  write_csv(check,file.path(dirname(log),"preflight_fit.csv"))
  if (!a$success || !b$success || a$df!=a$retained-3L ||
      abs(a$p-2*pt(-abs(a$estimate/a$se),a$df))>1e-10 ||
      abs(b$p-2*pt(-abs(b$estimate/b$se),b$df))>1e-10 ||
      abs(a$estimate-b$estimate)>cfg$estimate_tol)
    stop("Preflight failed. See preflight_fit.csv and execution_log.txt. No simulation started.")
  if (any(check$method=="Kenward-Roger" & !check$success))
    log_line(log,"Optional KR smoke test failed; planned KR attempts will be logged, not replaced.")
  log_line(log,"Preflight PASS: reproducible data, allocations, aggregation, rank and actual lmerTest fit; condition estimates agree.")
  check
}
block_path <- function(dir,s,i,j) file.path(dir,sprintf("%s_%06d_%06d.rds",s$id,i,j))
check_block <- function(obj,s,i,j) {
  if (!is.data.frame(obj) || !all(c("id","rep","method","success","reject","beta") %in% names(obj))) stop("Invalid checkpoint schema")
  expected <- unlist(lapply(seq.int(i,j),function(k) paste(k,c("Adjusted_t","Satterthwaite",if(k<=s$kr_planned) "Kenward-Roger"),sep=":")))
  actual <- paste(obj$rep,obj$method,sep=":")
  if (!all(obj$id==s$id) || anyDuplicated(actual) || !setequal(expected,actual) ||
      !all(obj$beta==s$beta) || anyNA(obj$success) || anyNA(obj$reject)) stop("Invalid checkpoint: ",s$id," ",i,"-",j)
  invisible(TRUE)
}
read_blocks <- function(dir,sc,cfg) {
  rows <- list(); k <- 0L
  for (i in seq_len(nrow(sc))) {
    s <- sc[i,]
    for (a in seq.int(1L,s$planned_reps,by=cfg$block_size)) {
      b <- min(a+cfg$block_size-1L,s$planned_reps); p <- block_path(dir,s,a,b)
      if (file.exists(p)) {obj<-readRDS(p);check_block(obj,s,a,b);k<-k+1L;rows[[k]]<-obj}
    }
  }
  if (k) do.call(rbind,rows) else NULL
}

# ------------------------- Summaries -----------------------------
wilson <- function(k,n,alpha=.05) {
  if(n==0) return(c(NA_real_,NA_real_))
  p <- k/n; z <- qnorm(1-alpha/2); den <- 1+z^2/n
  ctr <- (p+z^2/(2*n))/den; hw <- z*sqrt(p*(1-p)/n+z^2/(4*n^2))/den
  c(max(0,ctr-hw),min(1,ctr+hw))
}
mean_safe <- function(x) if (length(x) && any(!is.na(x))) mean(x,na.rm=TRUE) else NA_real_
max_safe <- function(x) if (length(x) && any(!is.na(x))) max(x,na.rm=TRUE) else NA_real_
summarize <- function(r,sc,cfg) {
  rows <- lapply(split(r,interaction(r$id,r$method,drop=TRUE)),function(a) {
    s <- sc[match(a$id[1],sc$id),]; n <- nrow(a); k <- sum(a$reject); valid <- a$success; nv <- sum(valid)
    p <- k/n; cc <- wilson(k,n); ck <- sum(a$reject[valid]); cp <- if(nv) ck/nv else NA_real_; cci <- wilson(ck,nv)
    err <- a$estimate[valid]-s$beta; planned <- if(a$method[1]=="Kenward-Roger") s$kr_planned else s$planned_reps
    done <- n==planned; lmm <- a$method[1]!="Adjusted_t"
    data.frame(id=s$id,stage=s$stage,scenario=s$scenario,n=s$n,q=s$q,dz=s$dz,beta=s$beta,w=s$w,b=s$b,
      adjusted_effect=s$adjusted_effect,realized_marginal_dz=s$realized_marginal_dz,
      method=a$method[1],planned=planned,reps=n,complete=done,valid=nv,failed=n-nv,success_rate=nv/n,
      rejects=k,rate=p,low=cc[1],high=cc[2],mcse=sqrt(p*(1-p)/n),
      conditional_rate=cp,conditional_low=cci[1],conditional_high=cci[2],conditional_mcse=if(nv) sqrt(cp*(1-cp)/nv) else NA_real_,
      mean_retained=mean(a$retained),bias=mean_safe(err),empirical_sd=if(nv>1) sd(a$estimate[valid]) else NA_real_,
      mean_se=mean_safe(a$se[valid]),rmse=sqrt(mean_safe(err^2)),coverage=mean_safe(a$cover[valid]),
      coverage_unconditional=sum(a$cover %in% TRUE)/n,mean_ci_width=mean_safe(a$hi[valid]-a$lo[valid]),
      mean_df=mean_safe(a$df[valid]),fit_attempts=sum(a$fit_attempted),optimizer_attempts=sum(a$attempts),
      fit_successes=sum(a$fit_success),converged_count=if(lmm) sum(a$converged %in% TRUE) else NA_integer_,
      convergence_rate=if(lmm) sum(a$converged %in% TRUE)/n else NA_real_,
      nonconverged=if(lmm) sum(a$fit_attempted & !(a$converged %in% TRUE)) else NA_integer_,
      singular_evaluable=if(lmm) sum(!is.na(a$singular)) else NA_integer_,
      singular_count=if(lmm) sum(a$singular %in% TRUE) else NA_integer_,singular_rate=if(lmm) mean_safe(a$singular) else NA_real_,
      boundary_evaluable=if(lmm) sum(!is.na(a$boundary)) else NA_integer_,boundary_count=if(lmm) sum(a$boundary %in% TRUE) else NA_integer_,
      boundary_rate=if(lmm) mean_safe(a$boundary) else NA_real_,
      warning_reps=sum(a$warning_count>0),warnings=sum(a$warning_count),
      error_text_reps=sum(nzchar(gsub("[ |]","",a$errors))),
      type1_pass=if(s$dz==0 && done) abs(p-cfg$alpha)<=cfg$type1_abs_max && cc[2]<=cfg$type1_upper_max else NA,
      power_point_pass=if(s$dz!=0 && done) p>=cfg$target_power else NA,
      power_lower_pass=if(s$dz!=0 && done) cc[1]>=cfg$target_power else NA,
      stringsAsFactors=FALSE)
  })
  x <- do.call(rbind,rows); x[order(x$id,x$method),,drop=FALSE]
}
compare_methods <- function(r,sc) {
  rows <- list(); i <- 0L
  for (id in unique(r$id)) for (method in c("Satterthwaite","Kenward-Roger")) {
    a <- r[r$id==id & r$method==method,]; b <- r[r$id==id & r$method=="Adjusted_t",]
    if (!nrow(a)) next
    m <- merge(a,b,by=c("id","rep"),suffixes=c("_lmm","_contrast")); good <- m$success_lmm & m$success_contrast
    stopifnot(nrow(m)==nrow(a),all(m$retained_lmm==m$retained_contrast),all(m$nobs_lmm==m$nobs_contrast))
    delta <- as.numeric(m$reject_lmm)-as.numeric(m$reject_contrast); s <- sc[match(id,sc$id),]
    i<-i+1L; rows[[i]]<-data.frame(id=id,n=s$n,q=s$q,dz=s$dz,beta=s$beta,scenario=s$scenario,method=method,
      planned=if(method=="Kenward-Roger") s$kr_planned else s$planned_reps,
      complete=nrow(m)==(if(method=="Kenward-Roger") s$kr_planned else s$planned_reps),
      matched=nrow(m),both_valid=sum(good),lmm_rate=mean(m$reject_lmm),contrast_rate=mean(m$reject_contrast),
      paired_rate_difference=mean(delta),paired_mcse=if(length(delta)>1) sd(delta)/sqrt(length(delta)) else NA_real_,
      both_valid_agreement=mean_safe(m$reject_lmm[good]==m$reject_contrast[good]),
      lmm_only_reject=sum(m$reject_lmm & !m$reject_contrast),contrast_only_reject=sum(!m$reject_lmm & m$reject_contrast),
      max_abs_estimate_diff=max_safe(abs(m$estimate_lmm[good]-m$estimate_contrast[good])),
      mean_se_diff=mean_safe(m$se_lmm[good]-m$se_contrast[good]),max_abs_se_diff=max_safe(abs(m$se_lmm[good]-m$se_contrast[good])),
      mean_df_diff=mean_safe(m$df_lmm[good]-m$df_contrast[good]),max_abs_p_diff=max_safe(abs(m$p_lmm[good]-m$p_contrast[good])),
      stringsAsFactors=FALSE)
  }
  if(length(rows)) do.call(rbind,rows) else data.frame()
}
plot_results <- function(x,out,cfg,pilot) {
  # Real computed points only, with Wilson intervals; incomplete points are open.
  for (kind in c("power","type1_error")) {
    effect <- if(kind=="power") .41 else 0
    h <- x[x$n==62 & x$scenario=="central" & x$dz==effect,,drop=FALSE]
    if(!nrow(h)) next
    target <- if(kind=="power") cfg$target_power else cfg$alpha
    methods <- c("Satterthwaite","Adjusted_t","Kenward-Roger"); cols <- c("#2166AC","#238B45","#B35806")
    tmp <- tempfile(".tmp_",tmpdir=out,fileext=".png")
    grDevices::png(tmp,width=1500,height=950,res=150)
    tryCatch({
      par(mar=c(5,5,4,2)+.1)
      ylim <- if(kind=="power") c(max(0,min(c(h$low,target),na.rm=TRUE)-.08),1) else c(0,max(.08,h$high,na.rm=TRUE)+.015)
      plot(NA,xlim=c(-.012,.162),ylim=ylim,xaxt="n",xlab="Whole-dyad dropout",ylab=if(kind=="power") "Rejection probability (power)" else "Type I error",
           main=paste(if(pilot) "PILOT -" else "", "62 recruited dyads -",if(kind=="power") "dz = 0.41" else "fixed condition effect = 0"))
      axis(1,at=cfg$dropout,labels=paste0(100*cfg$dropout,"%")); abline(h=target,lty=2,col="gray35")
      for (j in seq_along(methods)) {
        a <- h[h$method==methods[j],]; if(!nrow(a)) next
        xx <- a$q+(j-2)*.003
        arrows(xx,a$low,xx,a$high,angle=90,code=3,length=.045,col=cols[j]); points(xx,a$rate,pch=ifelse(a$complete,19,1),col=cols[j],cex=1.2)
      }
      legend("bottomleft",legend=c(methods,paste0("Target ",100*target,"%"),"Open = partial"),col=c(cols,"gray35","black"),pch=c(19,19,19,NA,1),lty=c(NA,NA,NA,2,NA),bty="n",cex=.8)
    },finally=grDevices::dev.off())
    commit(tmp,file.path(out,paste0(kind,"_62.png")),replace=TRUE)
  }
  h <- x[x$scenario=="central" & x$method=="Satterthwaite" & x$dz>0,,drop=FALSE]
  if(nrow(h)) {
    tmp <- tempfile(".tmp_",tmpdir=out,fileext=".png");grDevices::png(tmp,width=1650,height=900,res=150)
    tryCatch({
      par(mfrow=c(1,3),mar=c(5,4,4,1)+.1)
      for(q in cfg$dropout) {
        a <- h[h$q==q,]; plot(NA,xlim=c(57,65),ylim=c(0,1),xaxt="n",xlab="Recruited dyads",ylab="Power",main=paste0(if(pilot) "PILOT - " else "",100*q,"% dropout"))
        axis(1,at=c(58,62,64)); abline(h=cfg$target_power,lty=2); abline(v=62,lty=3,col="gray50")
        for(j in 1:2) {
          dz <- c(.35,.41)[j]; b <- a[a$dz==dz,]; if(!nrow(b)) next
          xx <- b$n+(j-1.5)*.24; cl <- c("#B35806","#2166AC")[j]
          arrows(xx,b$low,xx,b$high,angle=90,code=3,length=.04,col=cl); points(xx,b$rate,pch=ifelse(b$complete,19,1),col=cl)
        }
        legend("bottomright",legend=c("dz = .35","dz = .41","Open = partial"),col=c("#B35806","#2166AC","black"),pch=c(19,19,1),bty="n",cex=.72)
      }
    },finally=grDevices::dev.off());commit(tmp,file.path(out,"power_by_sample_size.png"),replace=TRUE)
  }
}
write_outputs <- function(r,sc,out,cfg,pilot,log) {
  if(is.null(r)) return(invisible(NULL))
  if(anyDuplicated(paste(r$id,r$rep,r$method))) stop("Duplicate replicate-method keys")
  stopifnot(all(r$reject== (r$success & !is.na(r$p) & r$p<cfg$alpha)),
            all(r$nobs==2L*r$retained),all(r$retained<=r$n),all(r$retained>=0))
  ok <- r$success; a <- r[r$method=="Adjusted_t" & ok,]
  stopifnot(all(a$df==a$retained-3L),
            all(abs(r$p[ok]-2*pt(-abs(r$estimate[ok]/r$se[ok]),r$df[ok]))<=1e-8),
            all(r$cover[ok]==(r$lo[ok]<=r$beta[ok] & r$hi[ok]>=r$beta[ok])))
  x <- summarize(r,sc,cfg); cmp <- compare_methods(r,sc)
  write_csv(r,file.path(out,"raw_results.csv.gz"),gzip=TRUE)
  write_csv(x[x$dz!=0,],file.path(out,"power_summary.csv"))
  write_csv(x[x$dz==0,],file.path(out,"type1_error_summary.csv"))
  write_csv(cmp,file.path(out,"model_comparison.csv"))
  write_csv(x[x$scenario!="central" | x$dz==.35,],file.path(out,"sensitivity_summary.csv"))
  base <- c("id","stage","scenario","n","q","dz","method","planned","reps","complete")
  write_csv(x[,c(base,"valid","failed","success_rate","fit_attempts","optimizer_attempts","fit_successes","converged_count","convergence_rate","nonconverged","singular_evaluable","singular_count","singular_rate","boundary_evaluable","boundary_count","boundary_rate","warning_reps","warnings","error_text_reps")],file.path(out,"convergence_diagnostics.csv"))
  write_csv(x[,c(base,"beta","valid","bias","empirical_sd","mean_se","rmse","coverage","coverage_unconditional","mean_ci_width","mean_df")],file.path(out,"bias_coverage_summary.csv"))
  status <- sc
  status$completed_reps <- vapply(sc$id,function(id) sum(r$id==id & r$method=="Satterthwaite"),integer(1))
  status$completed_kr <- vapply(sc$id,function(id) sum(r$id==id & r$method=="Kenward-Roger"),integer(1))
  status$complete <- status$completed_reps==status$planned_reps & status$completed_kr==status$kr_planned
  write_csv(status,file.path(out,"scenario_status.csv"))
  plot_results(x,out,cfg,pilot)
  core <- x[x$stage=="main" & x$method=="Satterthwaite",]
  core_complete <- nrow(core)==6 && all(core$complete)
  h0 <- core[core$dz==0,]; h1 <- core[core$dz==.41 & core$q==.15,]
  decision <- if(pilot) "PILOT ONLY: no sample-size decision." else if(!core_complete) "MAIN INCOMPLETE: no confirmatory decision." else if(!all(h0$type1_pass %in% TRUE)) "At least one main Type I error criterion failed; do not endorse power without investigation." else if(!all(core$success_rate>=.99)) "Main fit/inference success below 99%; inspect failures before any decision." else if(nrow(h1)==1 && isTRUE(h1$power_lower_pass)) "Central 62-dyad scenario meets prespecified power and Type I criteria, conditional on assumptions." else if(nrow(h1)==1 && isTRUE(h1$power_point_pass)) "Point power meets target but lower Monte Carlo bound does not; evidence is inconclusive under the stricter criterion." else "Central 62-dyad scenario does not meet the power criterion."
  check_est <- nrow(cmp)>0 && all(cmp$both_valid>0) && all(cmp$max_abs_estimate_diff<=cfg$estimate_tol)
  if(!check_est && !pilot) decision <- paste(decision,"WARNING: paired coefficient check failed; independent review needed.")
  write_text(c("# Runtime validation report",paste("Generated:",stamp()),
    paste("Mode:",if(pilot) "PILOT - demonstration only" else "FINAL (may be partial)"),
    paste("Data sets completed:",sum(status$completed_reps),"/",sum(status$planned_reps)),
    paste("Method rows:",nrow(r)),paste("Scenarios fully completed:",sum(status$complete),"/",nrow(status)),
    "- Startup package and lmerTest smoke check: passed (see preflight_fit.csv).",
    "- Checkpoint keys, same retained sample, rejection rule, adjusted-t df, t-tail p-values and CI coverage arithmetic: validated.",
    paste("- Paired maximum condition coefficient differences within",cfg$estimate_tol,":",check_est),
    "- Singular fits are retained if converged with valid inference; failures count as non-rejections. Conditional rates also reported.",
    "- Wilson intervals and MCSE quantify simulation uncertainty, not uncertainty in the assumed effect or dropout.",
    "- Main criteria: absolute Type I deviation <= .01; Wilson upper <= .065; power target .80; lower Wilson bound preferred; success rate >= .99 is a diagnostic gate.",
    "- Sensitivity H0 with random slopes tests the population mean effect of zero, not zero effect for every dyad.",
    paste("Decision:",decision),"- No claim is made about linguistic/neural endpoints or empirical validity of dz=.41.",
    "- Compare sensitivity results separately; this is not independent human statistical review."),file.path(out,"validation_report.md"))
  log_line(log,"Outputs refreshed:",sum(status$completed_reps),"datasets;",sum(status$complete),"complete scenarios.")
  invisible(status)
}

# Fingerprint numerical code (mode/worker edits do not change it).
code_fingerprint <- function() {
  funcs <- c("make_scenarios","generate_data","scenario_seeds","blank_row","capture_call",
    "fit_adjusted","finish_inference","fit_lmm","one_rep","check_block","wilson","summarize","compare_methods")
  txt <- unlist(lapply(funcs,function(n) c(n,deparse(body(get(n,mode="function")),width.cutoff=500L))))
  p <- tempfile(); on.exit(unlink(p),add=TRUE);writeLines(txt,p,useBytes=TRUE)
  unname(as.character(tools::md5sum(p)))
}

# ------------------------- Main driver ---------------------------
main <- function() {
  stopifnot(RUN_MODE %in% c("pilot","main","extended","all"),MAX_WORKERS>=1,
    CFG$pilot_reps>=20,CFG$pilot_reps<=50,CFG$main_reps>=1,CFG$block_size>=1,CFG$carryover==0)
  pilot <- RUN_MODE=="pilot"; out <- file.path(OUTPUT_ROOT,if(pilot) "pilot" else "final")
  dir.create(out,recursive=TRUE,showWarnings=FALSE); out <- normalizePath(out,mustWork=TRUE)
  log <- file.path(out,"execution_log.txt"); cp <- file.path(out,"checkpoints"); dir.create(cp,showWarnings=FALSE)
  lock <- file.path(out,"RUNNING.lock")
  if(!dir.create(lock,showWarnings=FALSE)) stop("Run lock exists: ",lock,". See README before removing a stale lock.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  writeLines(c(paste("PID:",Sys.getpid()),stamp()),file.path(lock,"owner.txt"))
  log_line(log,"START mode=",RUN_MODE," output=",out)
  pkg <- setup_packages(CFG,log); sc <- make_scenarios(CFG,pilot,pkg$kr)
  seed <- if(pilot) CFG$seed_pilot else CFG$seed_final
  # Fingerprint includes scientific config, dependency versions and numerical environment.
  # Worker count and mode do not change final-stage identity.
  manifest <- list(cfg=CFG,seed=seed,scenarios=sc,kr_requested=RUN_KR,kr_available=pkg$kr,
    R_version=R.version.string,platform=R.version$platform,versions=as.list(pkg$versions),
    code_fingerprint=code_fingerprint(), BLAS=unname(extSoftVersion()["BLAS"]),lapack=as.character(La_library()))
  mf <- file.path(out,"manifest.rds")
  if(file.exists(mf)) {
    if(!identical(readRDS(mf),manifest)) stop("Existing results use different settings/R/package versions. Do not mix. Rename the output folder and restart.")
  } else {
    if(length(list.files(cp,pattern="\\.rds$"))) stop("Checkpoints without manifest; do not overwrite.")
    atomic_rds(manifest,mf)
  }
  tmp <- tempfile(".tmp_",tmpdir=out); jsonlite::write_json(manifest,tmp,pretty=TRUE,auto_unbox=TRUE,na="null"); commit(tmp,file.path(out,"simulation_config.json"),replace=TRUE)
  write_csv(sc,file.path(out,"scenario_definitions.csv"))
  write_text(c(capture.output(sessionInfo()),"",paste(names(pkg$versions),pkg$versions,sep=" = "),paste("Seed:",seed),"RNG: L'Ecuyer-CMRG / Inversion / Rejection"),file.path(out,"sessionInfo.txt"))
  seeds <- scenario_seeds(sc,seed); preflight(sc,seeds,CFG,log)
  if(!pilot) {
    pp <- file.path(OUTPUT_ROOT,"pilot","scenario_status.csv")
    if(!file.exists(pp)) stop("Run pilot first and review its results (README).")
    pstat <- read.csv(pp,stringsAsFactors=FALSE)
    if(nrow(pstat)!=10 || !all(pstat$complete)) stop("Pilot incomplete. Finish it first.")
    pm <- file.path(OUTPUT_ROOT,"pilot","manifest.rds")
    if(!file.exists(pm)) stop("Pilot manifest absent. Run pilot again.")
    common <- setdiff(names(manifest),c("seed","scenarios"))
    if(!identical(readRDS(pm)[common],manifest[common])) stop("Pilot settings/R environment differ from final. Archive pilot and rerun it with current settings.")
  }
  existing <- read_blocks(cp,sc,CFG)
  if(!is.null(existing)) write_outputs(existing,sc,out,CFG,pilot,log)
  if(RUN_MODE=="extended") {
    mc <- sc[sc$stage=="main",]
    if(is.null(existing) || any(vapply(mc$id,function(id) sum(existing$id==id & existing$method=="Satterthwaite"),integer(1))!=mc$planned_reps) ||
       any(vapply(mc$id,function(id) sum(existing$id==id & existing$method=="Kenward-Roger"),integer(1))!=mc$kr_planned)) stop("Finish main mode first, or use all.")
  }
  selected <- if(pilot || RUN_MODE=="all") sc else sc[sc$stage==RUN_MODE,]
  cores <- suppressWarnings(parallel::detectCores(logical=FALSE)); if(is.na(cores)||cores<1) cores<-1L
  workers <- if(USE_PARALLEL) max(1L,min(as.integer(MAX_WORKERS),as.integer(cores)-1L)) else 1L
  cl <- NULL
  if(workers>1) {
    # PSOCK works on Windows, macOS and Linux; no fork inside RStudio.
    cl <- tryCatch(parallel::makePSOCKcluster(workers),error=function(e) {log_line(log,"Parallel startup failed; using serial:",conditionMessage(e));NULL})
    if(!is.null(cl)) {
      on.exit(try(parallel::stopCluster(cl),silent=TRUE),add=TRUE,after=FALSE)
      tryCatch({
        parallel::clusterCall(cl,function(paths){.libPaths(paths);stopifnot(requireNamespace("lme4",quietly=TRUE),requireNamespace("lmerTest",quietly=TRUE));TRUE},.libPaths())
        parallel::clusterExport(cl,c("generate_data","blank_row","capture_call","fit_adjusted","finish_inference","fit_lmm","one_rep","clean_text"),envir=environment(one_rep))
      },error=function(e) {try(parallel::stopCluster(cl),silent=TRUE);cl<<-NULL;log_line(log,"Parallel initialization failed; serial:",conditionMessage(e))})
    }
  }
  log_line(log,"Physical cores:",cores," workers:",if(is.null(cl)) 1L else workers," seed:",seed," KR available:",pkg$kr)
  # Restore counts from disk; display actual checkpointed progress only.
  total <- sum(selected$planned_reps); done <- if(is.null(existing)) 0L else sum(existing$id %in% selected$id & existing$method=="Satterthwaite")
  rm(existing); gc(verbose=FALSE)
  log_line(log,"Progress restored:",done,"/",total,"datasets in selected stage.")
  for (k in seq_len(nrow(selected))) {
    s <- selected[k,]; log_line(log,"Scenario",s$id,"N=",s$n,"dz=",s$dz,"dropout=",s$q,s$scenario)
    for (a in seq.int(1L,s$planned_reps,by=CFG$block_size)) {
      b <- min(a+CFG$block_size-1L,s$planned_reps); p <- block_path(cp,s,a,b)
      if(file.exists(p)) {check_block(readRDS(p),s,a,b);next}
      tasks <- lapply(seq.int(a,b),function(i) list(i=i,seed=seeds[[s$id]][[i]]))
      ans <- if(is.null(cl)) lapply(tasks,one_rep,s=s,cfg=CFG) else parallel::parLapply(cl,tasks,one_rep,s=s,cfg=CFG)
      rr <- do.call(rbind,ans);check_block(rr,s,a,b);atomic_rds(rr,p)
      done <- done+(b-a+1L)
      log_line(log,s$id,"saved",a,"-",b,"/",s$planned_reps," | stage",done,"/",total,sprintf("(%.1f%%)",100*done/total)," | failed method rows in block:",sum(!rr$success))
    }
    # Rebuild all exports immediately after every completed scenario.
    write_outputs(read_blocks(cp,sc,CFG),sc,out,CFG,pilot,log)
  }
  status <- write_outputs(read_blocks(cp,sc,CFG),sc,out,CFG,pilot,log)
  stopifnot(all(status$complete[status$id %in% selected$id]))
  log_line(log,"FINISHED selected stage. Results:",out)
  invisible(out)
}

# RStudio Source or Rscript both invoke the driver. If interrupted, saved
# checkpoints survive. Unexpected errors are not converted into fake results.
tryCatch(main(), error=function(e) {
  out <- file.path(OUTPUT_ROOT,if(identical(RUN_MODE,"pilot")) "pilot" else "final")
  if(dir.exists(out)) try(log_line(file.path(out,"execution_log.txt"),"STOP:",conditionMessage(e)),silent=TRUE)
  stop(conditionMessage(e),call.=FALSE)
})
