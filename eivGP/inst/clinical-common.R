# Shared by the ADNI and OAI applications. Each loader supplies its own storage path resolver.

# Prepared participant folds, calibration masks, and protocol validation.

clinical_input_basename <- function(path) {
    name <- basename(path)
    if (name %in% c('train.csv','test.csv','PROTOCOL.json')) {
        normalized <- gsub('\\', '/', path, fixed=TRUE)
        hit <- regmatches(normalized, regexec('(fold[0-9]+)/(O[0-9]+)/(private/)?(train[.]csv|test[.]csv|PROTOCOL[.]json)$', normalized))[[1]]
        if (length(hit)) name <- paste(hit[2], hit[3], hit[5], sep='_')
    }
    name
}

clinical_input_files <- function(root,fold,cell) {
    prefix <- sprintf('fold%02d_%s_',fold,cell)
    flat <- file.path(root,paste0(prefix,c('PROTOCOL.json','train.csv','test.csv')))
    if (any(file.exists(flat))) return(flat)
    file.path(root,sprintf('fold%02d',fold),cell,c('PROTOCOL.json','private/train.csv','private/test.csv'))
}

clinical_plan_input_root <- function(path) {
    path <- path.expand(path)
    if (!file.exists(file.path(path,'fold01_O0_PROTOCOL.json'))) {
        if (dir.exists(file.path(path,'MC'))) path <- file.path(path,'MC')
        else if (dir.exists(file.path(path,'inputs','MC'))) path <- file.path(path,'inputs','MC')
    }
    normalizePath(path, mustWork = TRUE)
}

clinical_seed <- function(seed,label) {
  h<-digest::digest(paste(seed,label,sep='/'),algo='sha256',serialize=FALSE)
  as.integer(strtoi(substr(h,1,7),16L)%%(2^30-1)+1)
}

clinical_nested_masks <- function(d,strata='C1',seed,fractions=c(.2,.5)) {
  key<-do.call(paste,c(d[,strata,drop=FALSE],sep='/'));groups<-split(seq_len(nrow(d)),key)
  ranked<-lapply(names(groups),function(g){set.seed(clinical_seed(seed,g));v<-groups[[g]];v[sample.int(length(v))]})
  names(ranked)<-names(groups);counts<-lengths(groups);previous<-integer(length(groups));out<-list()
  for(fraction in fractions) {
    n<-as.integer(floor(nrow(d)*fraction+.5));ideal<-n*counts/sum(counts)
    quota<-pmax(previous,pmin(counts,floor(ideal)))
    while(sum(quota)<n){candidates<-which(quota<counts);j<-candidates[which.max(ideal[candidates]-quota[candidates])];quota[j]<-quota[j]+1L}
    while(sum(quota)>n){candidates<-which(quota>previous);j<-candidates[which.max(quota[candidates]-ideal[candidates])];quota[j]<-quota[j]-1L}
    selected<-unlist(Map(function(v,k)head(v,k),ranked,quota),use.names=FALSE)
    out[[paste0('O',round(100*fraction))]]<-sort(d$RID[selected]);previous<-quota
  }
  stopifnot(all(out$O20%in%out$O50));out
}

clinical_balanced_folds <- function(d,C,X,seed) {
  n<-nrow(d);features<-list()
  for(c in C)for(level in sort(unique(d[[c]]))) {
    v<-as.numeric(d[[c]]==level);features[[length(features)+1L]]<-v/sqrt(max(1,sum(v)))
  }
  for(x in X) {
    v<-d[[x]];features[[length(features)+1L]]<-.15*(v-mean(v))/sd(v)
    edges<-unique(quantile(v,c(.2,.4,.6,.8)));bins<-findInterval(v,edges)
    for(level in unique(bins)){z<-as.numeric(bins==level);features[[length(features)+1L]]<-.5*z/sqrt(sum(z))}
  }
  features<-do.call(cbind,features);cap<-rep(n%/%5,5);if(n%%5)cap[seq_len(n%%5)]<-cap[seq_len(n%%5)]+1L
  target<-outer(cap/n,colSums(features));totals<-matrix(0,5,ncol(features));sizes<-integer(5);fold<-integer(n)
  rarity<-apply(sapply(C,function(c)as.integer(table(d[[c]])[as.character(d[[c]])])),1,min)
  set.seed(seed);tie<-runif(n);order<-order(rarity,tie)
  for(i in order) {
    available<-which(sizes<cap)
    cost<-vapply(available,function(k)sum(2*(totals[k,]-target[k,])*features[i,]+features[i,]^2),0)
    best<-available[which.min(cost)];fold[i]<-best;sizes[best]<-sizes[best]+1L;totals[best,]<-totals[best,]+features[i,]
  }
  fold
}

clinical_prepare_folds <- function(cohort_file, metadata_file, output_dir, resolve_path) {
  if(!requireNamespace('jsonlite',quietly=TRUE)||!requireNamespace('digest',quietly=TRUE))stop('Install jsonlite and digest')
  if(dir.exists(resolve_path(output_dir,'MC'))||
     (dir.exists(output_dir)&&any(grepl('^fold[0-9]+_',list.files(output_dir)))))
    stop('Prepared inputs already exist; never overwrite or reroll frozen folds')
  meta<-jsonlite::fromJSON(metadata_file);d<-read.csv(cohort_file,stringsAsFactors=FALSE)
  for(name in c('fold_seed','calibration_seed','test_seed','model_seed')) {
    v<-meta[[name]]
    if(length(v)!=1L||!is.finite(v)||v<0||v!=floor(v)||v>2^30-1)stop('Supply a fixed integer seed: ',name)
  }
  C<-paste0('C',seq_along(meta$C_order));X<-paste0('X',seq_along(meta$X_order));U<-paste0('U',seq_along(meta$U_order))
  fields<-c('RID','Y',X,U,C)
  if(!all(fields%in%names(d))||anyNA(d[,fields])||any(!is.finite(as.matrix(d[,setdiff(fields,'RID')]))))stop('Invalid prepared cohort columns')
  if(anyDuplicated(d$RID)||nrow(d)<10)stop('Expected unique participant IDs and sufficient rows')
  if(length(meta$m_vec)!=length(C)||length(U)<1||length(C)<length(U))stop('Invalid coordinate dimensions')
  for(j in seq_along(C))if(any(!d[[C[j]]]%in%seq_len(meta$m_vec[j])))stop('C must contain native integer grades')
  for(x in X)if(length(unique(d[[x]]))<=2||sd(d[[x]])<=0)stop('X must be continuous; fix categorical population attributes before preparing data')
  strata<-meta$stratification_columns;if(is.null(strata))strata<-'C1'
  if(any(!strata%in%C))stop('Stratification uses native C only')
  supplied_folds <- 'fold' %in% names(d)
  columns <- c(fields, if (supplied_folds) 'fold')
  d <- d[order(d$RID), columns]
  if (supplied_folds) {
    if(any(!d$fold%in%1:5)||!all(1:5%in%d$fold))stop('Invalid supplied folds')
  }else d$fold<-clinical_balanced_folds(d,C,X,meta$fold_seed)
  for(f in 1:5)for(j in seq_along(C))if(!all(seq_len(meta$m_vec[j])%in%d[d$fold!=f,C[j]]))
    stop('Every declared native grade must be represented in each training fold; do not silently merge levels or reroll')
  for(f in 1:5) {
    tr<-d[d$fold!=f,fields];te<-d[d$fold==f,fields];tr$calibration<-te$calibration<-0L
    cal<-clinical_nested_masks(tr,strata,clinical_seed(meta$calibration_seed,paste0('fold',f)))
    mask<-clinical_nested_masks(te,strata,clinical_seed(meta$test_seed,paste0('fold',f)))
    for(cell in c('O20','O50'))if(qr(cbind(1,as.matrix(tr[tr$RID%in%cal[[cell]],U,drop=FALSE])))$rank<length(U)+1L)
      stop('The frozen calibration vectors have insufficient affine rank; no outcome-guided mask reroll is performed')
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    for(cell in c('O0','O20','O50')) {
      paths<-file.path(output_dir,paste0(sprintf('fold%02d_%s_',f,cell),c('PROTOCOL.json','train.csv','test.csv')))
      train<-tr;train$calibration<-as.integer(train$RID%in%cal[[cell]])
      write.csv(train,paths[2],row.names=FALSE);write.csv(te,paths[3],row.names=FALSE)
      seed_names<-c('production','posterior','prediction','mixed_prediction','prospective_U','UC_GP','LVGP','EzGP','EzGP_draws')
      seeds<-setNames(lapply(seed_names,function(n)clinical_seed(meta$model_seed,paste(f,if(n%in%c('UC_GP','LVGP','EzGP','EzGP_draws'))'baseline'else cell,n,sep='/'))),seed_names)
      p<-list(author='Xinye Chen',plan_id=meta$dataset_id,fold=f,O=cell,N=nrow(d),training_N=nrow(tr),test_N=nrow(te),
        observed_training_U=sum(train$calibration),p=length(X),q=length(C),d=length(U),X_order=meta$X_order,U_order=meta$U_order,
        C_order=meta$C_order,m_vec=meta$m_vec,C_levels=lapply(meta$m_vec,seq_len),
        ident=if(cell=='O0')'lower_triangular'else'none',standardize_U=cell!='O0',test_U_available_RID=if(cell=='O0')integer()else mask[[cell]],
        seeds=seeds,stratification_columns=strata,calibration_design='Proportional stratified sampling; fixed seeded order within stratum; nested20/50',
        fold_design=if(supplied_folds)'Supplied frozen folds'else'C/X-only balanced folds; no Y or U used',
        train_md5=unname(tools::md5sum(paths[2])),test_md5=unname(tools::md5sum(paths[3])))
      jsonlite::write_json(p,paths[1],auto_unbox=TRUE,pretty=TRUE)
    }
  }
  jsonlite::write_json(meta,resolve_path(output_dir,'DATASET.json'),auto_unbox=TRUE,pretty=TRUE)
  invisible(d[,c('RID','fold')])
}

clinical_plan_inputs <- function(data_dir, resolve_path, application) {
    if (!requireNamespace("jsonlite", quietly = TRUE))
        stop("Install jsonlite to read ", application, " protocols.")
    root <- clinical_plan_input_root(data_dir)
    all <- list()
    audit <- list()
    files <- character()
    held <- list()
    reference <- NULL
    for (f in 1:5) {
        by_cell <- list()
        for (cell in c("O0", "O20", "O50")) {
            dir <- resolve_path(root, sprintf("fold%02d", f), cell)
            paths <- clinical_input_files(root,f,cell)
            if (!all(file.exists(paths)))
                stop("Missing private fold inputs: ", dir)
            p <- jsonlite::fromJSON(paths[1], simplifyVector = TRUE)
            tr <- read.csv(paths[2], stringsAsFactors = FALSE)
            te <- read.csv(paths[3], stringsAsFactors = FALSE)
            q <- as.integer(p$q)
            d <- as.integer(p$d)
            xc <- grep("^X[0-9]+$", names(tr), value = TRUE)
            xc <- xc[order(as.integer(sub("X", "", xc)))]
            cc <- paste0("C", seq_len(q))
            uc <- paste0("U", seq_len(d))
            needed <- c("RID", "Y", xc, cc, uc, "calibration")
            if (!length(xc) || !all(needed %in% names(tr)) || !all(needed %in% names(te)))
                stop("Invalid fold columns: ", dir)
            if(length(p$X_order)!=length(xc)||p$p!=length(xc))stop('Continuous-X labels/dimensions differ: ',dir)
            if(any(vapply(tr[,xc,drop=FALSE],function(v)length(unique(v))<=2L,TRUE)))
                stop('X must be continuous; fix binary/categorical population attributes before fitting: ',dir)
            if(any(te$calibration!=0L))stop('Test calibration must be zero: ',dir)
            if (anyNA(tr[, needed]) || anyNA(te[, needed]) || any(!is.finite(as.matrix(tr[, setdiff(needed, "RID")]))) ||
                any(!is.finite(as.matrix(te[, setdiff(needed, "RID")]))))
                stop("Non-finite private inputs: ", dir)
            if (anyDuplicated(tr$RID) || anyDuplicated(te$RID) || length(intersect(tr$RID, te$RID)))
                stop("Training/test ID overlap: ", dir)
            if (nrow(tr) != p$training_N || nrow(te) != p$test_N || p$fold != f || p$O != cell || nrow(tr) + nrow(te) !=
                p$N)
                stop("Protocol row counts do not match: ", dir)
            if (!all(tr$calibration %in% 0:1) || sum(tr$calibration) != p$observed_training_U)
                stop("Calibration mask differs: ", dir)
            if (!is.null(p$train_md5) && !identical(tolower(p$train_md5), unname(tools::md5sum(paths[2]))))
                stop("Training checksum differs: ", dir)
            if (!is.null(p$test_md5) && !identical(tolower(p$test_md5), unname(tools::md5sum(paths[3]))))
                stop("Test checksum differs: ", dir)
            if (length(p$U_order) != d || length(p$C_order) != q || length(p$m_vec) != q)
                stop("Protocol coordinate labels differ: ", dir)
            for (j in seq_len(q)) if (!all(tr[[cc[j]]] %in% seq_len(p$m_vec[j])) || !all(te[[cc[j]]] %in% seq_len(p$m_vec[j])) ||
                !all(seq_len(p$m_vec[j]) %in% tr[[cc[j]]]))
                stop("Invalid native ordinal levels: ", dir)
            observed <- tr$calibration == 1L
            available <- as.character(p$test_U_available_RID)
            if (cell == "O0") {
                if (any(observed) || length(available) || p$ident != "lower_triangular" || isTRUE(p$standardize_U))
                  stop("O0 must use unanchored model coordinates.")
            }
            else {
                if (!any(observed) || !isTRUE(p$standardize_U) || p$ident != "none")
                  stop("Calibrated U must use the stated raw-coordinate anchoring.")
                if (!all(available %in% as.character(te$RID)) || anyDuplicated(available))
                  stop("Invalid fixed test-U mask: ", dir)
                if (qr(cbind(1, as.matrix(tr[observed, uc, drop = FALSE])))$rank < d + 1L)
                  stop("Calibration vectors have insufficient affine rank.")
            }
            seed_names <- c("production", "posterior", "prediction", "mixed_prediction", "UC_GP", "LVGP", "EzGP",
                "EzGP_draws")
            if (!all(seed_names %in% names(p$seeds)))
                stop("Missing fixed protocol seeds: ", dir)
            for (n in seed_names) mixedgp_as_integer_strict(p$seeds[[n]], paste("seed", n), 0L, 1L)
            by_cell[[cell]] <- list(train = tr, test = te, protocol = p, x = xc, c = cc, u = uc, available = te$RID %in%
                available)
            files <- c(files, paths)
            audit[[length(audit) + 1L]] <- data.frame(fold = f, cell = cell, n_train = nrow(tr), n_test = nrow(te),
                n_calibration = sum(observed), n_test_U = sum(te$RID %in% available), q = q, d = d)
        }
        a <- by_cell$O0
        for (cell in c("O20", "O50")) {
            b <- by_cell[[cell]]
            if (!identical(a$train[, setdiff(names(a$train), "calibration")], b$train[, setdiff(names(b$train),
                "calibration")]) || !identical(a$test, b$test))
                stop("Cells must share the same frozen fold records.")
        }
        if (any(by_cell$O20$train$calibration > by_cell$O50$train$calibration) || any(by_cell$O20$available & !by_cell$O50$available))
            stop("Calibration/test-U masks must be nested.")
        ids <- sort(as.character(c(a$train$RID, a$test$RID)))
        if (is.null(reference))
            reference <- ids
        else if (!identical(reference, ids))
            stop("Fold populations differ.")
        held[[f]] <- as.character(a$test$RID)
        for (cell in names(by_cell)) all[[paste(f, cell, sep = "/")]] <- by_cell[[cell]]
    }
    if (anyDuplicated(unlist(held)) || !identical(sort(unlist(held)), reference))
        stop("Each person must be held out exactly once.")
    list(root = root, cells = all, audit = do.call(rbind, audit), files = files, N = length(reference))
}

clinical_plan_fit_args <- function(z, s) {
    p <- z$protocol
    u <- as.matrix(z$train[, z$u, drop = FALSE])
    colnames(u) <- p$U_order
    u[z$train$calibration == 0L, ] <- NA_real_
    cmat <- as.matrix(z$train[, z$c, drop = FALSE])
    colnames(cmat) <- p$C_order
    # The input contract encodes each native item as1:m; JSON may simplify nested arrays.
    levels <- lapply(as.integer(p$m_vec), function(m) as.numeric(seq_len(m)))
    list(X = as.matrix(z$train[, z$x, drop = FALSE]), y = z$train$Y, C = cmat, U_obs = u, latent_dim = p$d, engine = "multivariate",
        m_vec = as.integer(p$m_vec), ordinal_levels = levels, ident = p$ident, standardize_U = isTRUE(p$standardize_U),
        kernel = "se", store_scores = TRUE, thin = 1L,
        sampler = if (!is.null(s$samplers)) s$samplers[[p$O]] else if (p$O == "O50") "ESS" else "HMC",
        parallel = s$cores > 1L, n_cores = s$cores,
        n_chains = s$chains, seed = p$seeds$production, verbose = TRUE)
}

# Clinical baseline fits and held-out prediction scores.

clinical_ezgp_mixed_matrix <- function(X, C, m_vec) {
    X <- as.matrix(X)
    C <- as.matrix(C)
    if (!is.numeric(X) || any(!is.finite(X)))
        stop("X must be a finite numeric matrix.")
    if (nrow(X) != nrow(C) || ncol(C) != length(m_vec))
        stop("X/C dimensions do not match.")
    if (any(!is.finite(C)) || any(C != round(C)))
        stop("C must contain finite integer codes.")
    for (j in seq_along(m_vec)) {
        if (any(C[, j] < 1L | C[, j] > m_vec[j]))
            stop("C contains an out-of-range category.")
    }
    out <- cbind(X, C)
    storage.mode(out) <- "double"
    colnames(out) <- c(paste0("x", seq_len(ncol(X))), paste0("c", seq_len(ncol(C))))
    out
}

clinical_ezgp_cross_collisions <- function(train_x, test_x, digits = 5L) {
    train_key <- apply(round(as.matrix(train_x), digits), 1L, paste, collapse = "\r")
    test_key <- apply(round(as.matrix(test_x), digits), 1L, paste, collapse = "\r")
    sum(test_key %in% train_key)
}

clinical_ezgp_select_tau_cv <- function(train_x, y_train, p, q, m_vec, seed, tau_fractions, cv_folds = 3L, maxeval = 100L,
    progress = NULL, initial_audit = NULL) {
    n <- nrow(train_x)
    cv_folds <- max(2L, min(as.integer(cv_folds), n))
    set.seed(as.integer(seed))
    fold_id <- sample(rep(seq_len(cv_folds), length.out = n))
    response_var <- max(stats::var(y_train), .Machine$double.eps)
    tau_fractions <- unique(as.numeric(tau_fractions))
    tau_grid <- tau_fractions * response_var
    audit <- list()
    index <- 0L
    for (tt in seq_along(tau_grid)) {
        for (fold in seq_len(cv_folds)) {
            index <- index + 1L
            train_id <- fold_id != fold
            validation_id <- !train_id
            prior <- if (is.data.frame(initial_audit)) {
                initial_audit[initial_audit$tau_index == tt & initial_audit$inner_fold == fold, , drop = FALSE]
            }
            else data.frame()
            if (nrow(prior) == 1L) {
                audit[[index]] <- prior
                if (is.function(progress))
                  progress(do.call(rbind, audit), index, length(tau_grid) * cv_folds)
                next
            }
            started <- proc.time()[["elapsed"]]
            warnings <- character()
            ans <- tryCatch(withCallingHandlers({
                fit <- EzGP::EzGP_fit(X = train_x[train_id, , drop = FALSE], Y = as.numeric(y_train[train_id]),
                  p = p, q = q, m = m_vec, tau = tau_grid[tt], maxeval = as.integer(maxeval))
                if (length(fit$param) == 0L || any(!is.finite(fit$param))) {
                  stop("EzGP returned non-finite fitted parameters.")
                }
                pred <- mixedgp_ezgp_predict(train_x[validation_id, , drop = FALSE], fit)
                error <- pred$Y_hat - y_train[validation_id]
                if (any(pred$predictive_MSE <= 0))
                  stop("EzGP CV returned zero predictive variance.")
                list(nlpd = mean(0.5 * log(2 * pi * pred$predictive_MSE) + 0.5 * error^2/pred$predictive_MSE),
                  mse = mean(error^2), message = "")
            }, warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }), error = function(e) list(nlpd = NA_real_, mse = NA_real_, message = conditionMessage(e)))
            audit[[index]] <- data.frame(tau_index = tt, tau_fraction = tau_fractions[tt], tau = tau_grid[tt],
                inner_fold = fold, n_train = sum(train_id), n_validation = sum(validation_id), rounded_cross_collisions = clinical_ezgp_cross_collisions(train_x[train_id,
                  , drop = FALSE], train_x[validation_id, , drop = FALSE]), nlpd = ans$nlpd, mse = ans$mse, elapsed_seconds = unname(proc.time()[["elapsed"]] -
                  started), message = ans$message, warnings = paste(unique(warnings), collapse = " | "), stringsAsFactors = FALSE)
            if (is.function(progress))
                progress(do.call(rbind, audit), index, length(tau_grid) * cv_folds)
        }
    }
    audit <- do.call(rbind, audit)
    candidate <- do.call(rbind, lapply(seq_along(tau_grid), function(tt) {
        z <- audit[audit$tau_index == tt, , drop = FALSE]
        data.frame(tau_index = tt, tau_fraction = tau_fractions[tt], tau = tau_grid[tt], cv_nlpd = if (all(is.finite(z$nlpd)))
            mean(z$nlpd)
        else Inf, cv_mse = if (all(is.finite(z$mse)))
            mean(z$mse)
        else Inf, successful_folds = sum(is.finite(z$nlpd)), stringsAsFactors = FALSE)
    }))
    if (!any(is.finite(candidate$cv_nlpd))) {
        stop("Covariance-consistent EzGP training-only CV failed for every nugget value.")
    }
    best <- which.min(candidate$cv_nlpd)
    list(tau = candidate$tau[best], selected_index = candidate$tau_index[best], cv_score = "nlpd", fold_id = fold_id,
        audit = audit, candidates = candidate)
}

clinical_ezgp_draws <- function(mean, variance, n_draw, seed) {
    if (any(!is.finite(mean)) || any(!is.finite(variance)) || any(variance < 0)) {
        stop("Invalid predictive mean or variance.")
    }
    set.seed(as.integer(seed))
    matrix(stats::rnorm(n_draw * length(mean), rep(mean, each = n_draw), rep(sqrt(variance), each = n_draw)), nrow = n_draw,
        ncol = length(mean))
}

clinical_plan_score <- function(draws, point, truth, training_sd) {
    draws <- as.matrix(draws)
    point <- as.numeric(point)
    if (ncol(draws) != length(truth) || any(!is.finite(draws)) || any(!is.finite(point)) || !is.finite(training_sd) ||
        training_sd <= 0)
        stop("Invalid held-out predictive scores.")
    qq <- apply(draws, 2, quantile, c(0.025, 0.975))
    r <- sqrt(mean((point - truth)^2))
    a <- mean(abs(point - truth))
    crps <- mean(vapply(seq_along(truth), function(j) {
        v <- sort(draws[, j])
        n <- length(v)
        mean(abs(v - truth[j])) - sum((2 * seq_len(n) - n - 1) * v)/n^2
    }, 0))
    width <- mean(qq[2, ] - qq[1, ])
    interval <- mean(qq[2, ] - qq[1, ] + 40 * pmax(qq[1, ] - truth, 0) + 40 * pmax(truth - qq[2, ], 0))
    data.frame(n = length(truth), RMSE = r, RMSE_SD = r/training_sd, MAE = a, MAE_SD = a/training_sd, CRPS = crps,
        CRPS_SD = crps/training_sd, Coverage95 = mean(truth >= qq[1, ] & truth <= qq[2, ]), Width95 = width, Width95_SD = width/training_sd,
        IntervalScore95 = interval, IntervalScore95_SD = interval/training_sd)
}

clinical_plan_baseline <- function(task, inputs, out, s, resolve_path, application) {
    dir <- resolve_path(out, "baselines", sprintf("fold%02d", task$fold), task$method)
    path <- resolve_path(dir, "fit.rds")
    if (all(file.exists(resolve_path(dir, c("fit.rds", "prediction_draws.rds")))))
        return(invisible("DONE"))
    z <- inputs$cells[[paste(task$fold, "O50", sep = "/")]]
    tr <- z$train
    te <- z$test
    p <- z$protocol
    mu <- colMeans(tr[, z$x, drop = FALSE])
    ss <- vapply(tr[, z$x, drop = FALSE], sd, 0)
    if (any(ss <= 0))
        stop("Constant ", application, " training X.")
    sx <- function(d) sweep(sweep(as.matrix(d[, z$x, drop = FALSE]), 2, mu, "-"), 2, ss, "/")
    xc <- sx(tr)
    xs <- sx(te)
    yc <- mean(tr$Y)
    ys <- sd(tr$Y)
    yt <- (tr$Y - yc)/ys
    ct <- as.matrix(tr[, z$c, drop = FALSE])
    cs <- as.matrix(te[, z$c, drop = FALSE])
    mvec <- as.integer(p$m_vec)
    if (task$method != "EzGP") {
        controls <- if (s$profile == "paper") mixedgp_competitor_controls()[[task$method]] else
            if (task$method == "LVGP") list(n_starts=1L,max_retries=1L,max_iter_ini=10L,max_iter_lat=3L,
                rescue_iter_ini=10L,rescue_iter_lat=3L,max_elapsed_seconds=120,parallel=TRUE) else
                list(n_starts=1L,rescue_starts=integer())
        if(task$method == "LVGP") controls$parallel <- FALSE
        ans <- do.call(fit_mixedgp_competitor, c(list(method = task$method, X = xc, y = yt, C = ct, new_X = xs,
            new_C = cs, m_vec = mvec, n_draw = 4L * s$draws_per_chain, seed = p$seeds[[if (task$method == "UC-GP") "UC_GP" else "LVGP"]]),
            controls))
        point <- yc + ys * as.numeric(ans$predictive_mean)
        draws <- yc + ys * as.matrix(ans$draws)
        model <- ans
    }
    else {
        tx <- clinical_ezgp_mixed_matrix(xc, ct, mvec)
        vx <- clinical_ezgp_mixed_matrix(xs, cs, mvec)
        sel <- clinical_ezgp_select_tau_cv(tx, yt, ncol(xc), length(z$c), mvec, p$seeds$EzGP, if (s$profile == "paper")
            c(1e-06, 0.0025, 0.01, 0.04, 0.16)
        else c(0.0025, 0.04), cv_folds = if (s$profile == "paper")
            3L
        else 2L, maxeval = if (s$profile == "paper")
            100L
        else 8L)
        model <- EzGP::EzGP_fit(tx, yt, p = ncol(xc), q = length(z$c), m = mvec, tau = sel$tau, maxeval = if (s$profile ==
            "paper")
            100L
        else 8L)
        pp <- mixedgp_ezgp_predict(vx, model)
        point <- yc + ys * pp$Y_hat
        draws <- yc + ys * clinical_ezgp_draws(pp$Y_hat, pp$predictive_MSE, 4L * s$draws_per_chain, p$seeds$EzGP_draws)
        mixedgp_atomic_csv(sel$audit, resolve_path(dir, "tau_cv_audit.csv"))
        mixedgp_atomic_csv(sel$candidates, resolve_path(dir, "tau_cv_candidates.csv"))
    }
    mixedgp_atomic_rds(list(model = model, center = mu, scale = ss, y_center = yc, y_scale = ys), path)
    mm <- cbind(data.frame(fold = task$fold, cell = "OI", method = task$method, protocol = "OI"), clinical_plan_score(draws,
        point, te$Y, ys))
    mixedgp_atomic_csv(mm, resolve_path(dir, "metrics.csv"))
    mixedgp_atomic_rds(list(draws = draws, point = point), resolve_path(dir, "prediction_draws.rds"))
    invisible("DONE")
}

clinical_reference_points <- function(calibration, targets, c_names, u_name) {
    global <- rep(mean(calibration[[u_name]]), nrow(targets))
    c1 <- tapply(calibration[[u_name]], calibration$C1, mean)
    one <- as.numeric(c1[as.character(targets$C1)])
    one[!is.finite(one)] <- global[!is.finite(one)]
    key <- function(d) apply(d[, c_names, drop = FALSE], 1, paste, collapse = "/")
    joint <- tapply(calibration[[u_name]], key(calibration), mean)
    jp <- as.numeric(joint[key(targets)])
    fallback <- !is.finite(jp)
    jp[fallback] <- one[fallback]
    list(global = global, C1 = one, joint = jp, fallback = sum(fallback))
}

# Diagnostics and summaries reported for each fold.

clinical_plan_diagnostics <- function(fit) {
    parts <- fit$diagnostics[grep("^rhat_", names(fit$diagnostics))]
    parts <- Filter(function(z) is.data.frame(z) && nrow(z)>0L && all(c("parameter", "rhat", "ess_bulk", "ess_tail") %in% names(z)),
        parts)
    d <- do.call(rbind, lapply(names(parts), function(n) {
        z <- parts[[n]][, c("parameter", "rhat", "ess_bulk", "ess_tail")]
        z$group <- n
        z
    }))
    core <- d[!grepl("^dictionary_occupancy", d$parameter), , drop = FALSE]
    pass <- function(z) nrow(z) > 0L && all(is.finite(z$rhat) & is.finite(z$ess_bulk) & is.finite(z$ess_tail) &
        z$rhat <= 1.01 & z$ess_bulk >= 400 & z$ess_tail >= 400)
    mx <- function(x) if (any(is.finite(x)))
        max(x[is.finite(x)])
    else NA_real_
    mn <- function(x) if (any(is.finite(x)))
        min(x[is.finite(x)])
    else NA_real_
    list(parameters = d, summary = data.frame(iterations = fit$checkpoint$iteration, burn = fit$checkpoint$burn,
        chains = length(fit$checkpoint$states), max_rhat = mx(core$rhat), min_bulk_ESS = mn(core$ess_bulk), min_tail_ESS = mn(core$ess_tail),
        core_nonfinite = sum(!is.finite(core$rhat) | !is.finite(core$ess_bulk) | !is.finite(core$ess_tail)), core_pass = pass(core),
        strict_all_pass = pass(d)))
}

clinical_trace_diagnostic <- function(values,chain) {
  groups<-split(values,chain);n<-min(lengths(groups));x<-do.call(cbind,lapply(groups,head,n))
  data.frame(states_per_chain=n,chains=ncol(x),mean=mean(values),posterior_SD=sd(values),
    Rhat=posterior::rhat(x),bulk_ESS=posterior::ess_bulk(x),tail_ESS=posterior::ess_tail(x),MCSE=posterior::mcse_mean(x))
}

clinical_summary <- function(d,groups,metrics) {
  if(!nrow(d))return(data.frame())
  split_key<-interaction(d[,groups,drop=FALSE],drop=TRUE,lex.order=TRUE)
  mixedgp_bind(lapply(split(d,split_key),function(x){
    out<-x[1,groups,drop=FALSE];out$folds<-length(unique(x$fold))
    for(k in metrics){v<-as.numeric(x[[k]]);out[[paste0(k,'_mean')]]<-mean(v);out[[paste0(k,'_SD')]]<-if(length(v)>1)sd(v)else NA_real_}
    out
  }))
}

clinical_u_table <- function(d) {
  if(!nrow(d))return(data.frame())
  tab<-clinical_summary(d,c('cell','coordinate'),c('RMSE','RMSE_SD','MAE_SD','CRPS_SD','Coverage95','Width95_SD','IntervalScore95_SD'))
  tab$gain_vs_C1_percent<-vapply(seq_len(nrow(tab)),function(i){
    v<-d[d$cell==tab$cell[i]&d$coordinate==tab$coordinate[i],]
    100*(1-sqrt(mean(v$RMSE^2))/sqrt(mean(v$C1_mean_RMSE^2)))},0)
  out<-tab[,c('cell','coordinate','folds')]
  for(k in c('RMSE','RMSE_SD','MAE_SD','CRPS_SD','Coverage95','Width95_SD','IntervalScore95_SD'))
    out[[k]]<-sprintf('%.4f (%.4f)',tab[[paste0(k,'_mean')]],tab[[paste0(k,'_SD')]])
  out$gain_vs_C1_percent<-sprintf('%+.2f',tab$gain_vs_C1_percent);out
}

clinical_integration_table <- function(a,all_folds=FALSE) {
  if(is.null(a$functionals))return(data.frame())
  d<-a$functionals$integration
  if(!all_folds)d<-d[d$fold==a$settings$representative_fold,,drop=FALSE]
  data.frame(Fold=d$fold,Calibration=d$cell,Nodes=d$n_latent,`Check nodes`=d$n_latent_check,
    `Mean at nodes`=sprintf('%.5f',d$mean),`Mean at check nodes`=sprintf('%.5f',d$mean_check),
    Difference=sprintf('%+.5f',d$difference),check.names=FALSE)
}

clinical_integer <- function(value,name,minimum=1L) {
  n<-suppressWarnings(as.numeric(value))
  if(length(n)!=1L||!is.finite(n)||n<minimum||n!=floor(n)||n>.Machine$integer.max)
    stop(name,' must be an integer >= ',minimum)
  as.integer(n)
}

clinical_integer_list <- function(value,name) {
  if(is.character(value)&&length(value)==1L) {
    if(grepl('^[0-9]+:[0-9]+$',value)) {
      z<-as.integer(strsplit(value,':',fixed=TRUE)[[1]]);value<-seq.int(z[1],z[2])
    }else value<-strsplit(value,',',fixed=TRUE)[[1]]
  }
  unname(vapply(unlist(value),clinical_integer,1L,name=name))
}

clinical_bind <- function(parts) {
  mixedgp_bind(Filter(function(x) is.data.frame(x) && nrow(x) > 0L, parts))
}

clinical_csv <- function(path,required=TRUE) {
  if(!file.exists(path)){if(required)stop('Missing saved report prerequisite: ',path);return(data.frame())}
  read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
}

clinical_table_html <- function(d,caption='',note='') {
  if(!is.data.frame(d)||!nrow(d))return('<p>No saved result available for this quantity.</p>')
  for(j in seq_along(d))if(is.numeric(d[[j]]))d[[j]]<-round(d[[j]],4)
  # Reuse Ocean's padding, rules, header shading, escaping and bold-mean markup.
  mixedgp_table_html(d,caption,note)
}

clinical_metric_table <- function(a, protocol, full, render_table) {
  d<-a$prediction[a$prediction$protocol==protocol,,drop=FALSE]
  metrics<-c('RMSE','RMSE_SD','MAE_SD','CRPS_SD','Coverage95','Width95_SD','IntervalScore95_SD')
  tab<-clinical_summary(d,c('cell','method'),metrics)
  if(!nrow(tab))return('<p>No available saved scores for this protocol.</p>')
  tab$CORE<-vapply(seq_len(nrow(tab)),function(i){
    if(tab$method[i]!='EIV-GP')return('N/A')
    q<-a$convergence[a$convergence$cell==tab$cell[i],];paste0(sum(q$core_pass),'/',nrow(q))},'')
  method<-tab$method
  for(i in seq_len(nrow(tab))) {
    flagged<-if(method[i]=='EIV-GP')tab$CORE[i]!=paste0(tab$folds[i],'/',tab$folds[i])else
      any(a$method_status$cell==tab$cell[i]&a$method_status$method==method[i]&a$method_status$state=='OPTIMIZER_FLAGGED')
    if(flagged)method[i]<-paste0(method[i],'*')
  }
  result<-data.frame(Method=method,Calibration=tab$cell,
    Test=if(protocol=='OI')'(X,C)'else ifelse(tab$method=='EIV-GP','(X,U)','(X,U,C)'),
    Folds=tab$folds,check.names=FALSE)
  shown<-if(full)metrics else c('RMSE','RMSE_SD','CRPS_SD','Coverage95','Width95_SD')
  labels<-c(RMSE='RMSE',RMSE_SD='RMSE/sY',MAE_SD='MAE/sY',CRPS_SD='CRPS/sY',
    Coverage95='Coverage (%)',Width95_SD='Width/sY',IntervalScore95_SD='Interval score/sY')
  best_mask<-matrix(FALSE,nrow(result),length(shown),dimnames=list(NULL,unname(labels[shown])))
  for(k in shown) {
    scale<-if(k=='Coverage95')100 else 1
    values<-sprintf(if(k=='Coverage95')'%.2f (%.2f)'else'%.4f (%.4f)',
      scale*tab[[paste0(k,'_mean')]],scale*tab[[paste0(k,'_SD')]])
    if(k%in%c('RMSE','RMSE_SD','MAE_SD','CRPS_SD','IntervalScore95_SD')) {
      strata<-if(protocol=='OI')rep('shared',nrow(tab))else tab$cell
      for(g in unique(strata)) {
        ix<-which(strata==g);best<-min(tab[[paste0(k,'_mean')]][ix])
        hit<-ix[tab[[paste0(k,'_mean')]][ix]==best]
        # Unconverged methods remain eligible; the asterisk records their status.
        best_mask[hit,labels[[k]]]<-TRUE
      }
    }
    result[[labels[[k]]]]<-values
  }
  result$CORE<-tab$CORE
  attr(result,'best')<-best_mask
  render_table(result,if(protocol=='OI')'Ordinal-input prediction: fold mean (sample SD)'else
    'Complete-case prediction: fold mean (sample SD)')
}

clinical_target_table <- function(a,all_folds=FALSE) {
  if(is.null(a$functionals))return(data.frame())
  d<-a$functionals$precision
  if(!all_folds)d<-d[d$fold==a$settings$representative_fold,,drop=FALSE]
  z<-a$input$cells[[1]];target<-rep('m(x,c)',nrow(d))
  for(j in seq_along(z$u)) {
    name<-paste0('Mean hidden ',a$protocol$U_order[j]);at<-d$target==name
    label<-if(grepl('FDG',a$protocol$U_order[j]))'FDG'else if(grepl('HIP',a$protocol$U_order[j]))'HIP1000/ICV'else a$protocol$U_order[j]
    target[at]<-paste0(label,' mean (',ifelse(d$cell[at]=='O0','model','raw'),')')
  }
  d$Target<-target
  d<-d[order(match(d$target,unique(d$target)),match(d$cell,c('O0','O20','O50')),d$fold),,drop=FALSE]
  out<-data.frame(Target=d$Target,Calibration=d$cell,`Mean (SD)`=sprintf('%.4f (%.4f)',d$mean,d$posterior_SD),
    `R-hat`=sprintf('%.3f',d$Rhat),`Bulk ESS`=sprintf('%.1f',d$bulk_ESS),`Tail ESS`=sprintf('%.1f',d$tail_ESS),
    MCSE=ifelse(abs(d$MCSE)<1e-4,formatC(d$MCSE,format='e',digits=2),sprintf('%.4f',d$MCSE)),check.names=FALSE)
  if(all_folds)out<-data.frame(Fold=d$fold,out,check.names=FALSE)
  out
}

clinical_input_distributions <- function(a, resolve_path) {
  library(ggplot2);parts<-list()
  for(key in names(a$paths)) {
    path<-a$paths[[key]];if(path$cell=='O0'||path$fold!=a$settings$representative_fold)next
    z<-a$input$cells[[key]]
    hidden<-which(a$input$cells[[paste(path$fold,'O50',sep='/')]]$train$calibration==0L)
    saved<-readRDS(resolve_path(path$dir,'U_draws.rds'))
    if(!identical(saved$scale,'raw'))stop('Raw saved U draws required for physical distribution checks')
    ids<-unique(round(seq(1,dim(saved$draws)[1],length.out=min(128,dim(saved$draws)[1]))))
    for(j in seq_along(z$u)) {
      ref<-z$train[[z$u[j]]];mu<-mean(ref);ss<-sd(ref)
      draw<-matrix(saved$draws[ids,hidden,j],nrow=length(ids))
      tag<-data.frame(cell=path$cell,coordinate=z$protocol$U_order[j])
      parts[[length(parts)+1L]]<-data.frame(tag,C1=rep(as.character(z$train$C1[hidden]),each=length(ids)),
        value=as.vector((draw-mu)/ss),distribution='Posterior mixture')
      parts[[length(parts)+1L]]<-data.frame(tag,C1=as.character(z$train$C1[hidden]),value=(ref[hidden]-mu)/ss,distribution='Reference')
      means<-colMeans(matrix(saved$draws[,hidden,j],ncol=length(hidden)))
      parts[[length(parts)+1L]]<-data.frame(tag,C1=as.character(z$train$C1[hidden]),value=(means-mu)/ss,distribution='Posterior means')
    }
  }
  d<-clinical_bind(parts);if(!nrow(d))return(list())
  d$C1<-factor(d$C1);reference<-d[d$distribution=='Reference',];post<-d[d$distribution!='Reference',]
  draw_distribution<-function(class=FALSE) {
    g<-ggplot()+geom_histogram(data=reference,aes(value,after_stat(density)),bins=15,
      fill='grey80',colour='white')+geom_rug(data=reference,aes(value),alpha=.3)+
      geom_density(data=post,aes(value,colour=distribution,linetype=distribution),linewidth=.7)+
      scale_linetype_manual(values=c('Posterior mixture'='solid','Posterior means'='dashed'))+
      theme_minimal(base_size=11)+theme(legend.position='bottom')+
      labs(x='Common-hidden U (training SD units)',y='Density',colour=NULL,linetype=NULL)
    if(class)g+facet_grid(cell+coordinate~C1,scales='free')else g+facet_grid(cell~coordinate,scales='free')
  }
  list(input_distribution=draw_distribution(),class_distribution=draw_distribution(TRUE))
}
