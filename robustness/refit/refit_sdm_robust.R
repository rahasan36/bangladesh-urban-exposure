# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

suppressPackageStartupMessages({library(terra); library(ENMeval); library(maxnet)})
args <- commandArgs(TRUE); OUTD <- args[5]; dir.create(OUTD, showWarnings = FALSE); spfile <- args[1]; part <- as.integer(args[2]); nparts <- as.integer(args[3]); recfile <- args[4]
vars <- c("bio1","bio3","bio9","bio11","bio14","bio15","bio17","bio18","lc_up")
env <- rast(file.path("pred", paste0(vars, ".tif"))); names(env) <- vars
rec <- read.csv(recfile); S <- read.csv(spfile)
S <- S[seq_len(nrow(S)) %% nparts == (part - 1), ]
for (i in seq_len(nrow(S))) {
  sp <- S$species[i]; fo <- file.path(OUTD, paste0("res_", sp, ".csv"))
  if (file.exists(fo)) next
  t0 <- Sys.time(); set.seed(20261127 + i)
  occ <- rec[rec$species == sp, c("decimalLongitude", "decimalLatitude")]
  ev <- terra::extract(env, occ); occ <- occ[complete.cases(ev), ]
  bg <- as.data.frame(spatSample(env[[9]], 5000, "random", na.rm = TRUE, xy = TRUE))[, 1:2]
  names(occ) <- names(bg) <- c("x", "y")
  cb2 <- function(xy) { rc <- rowColFromCell(env, cellFromXY(env, as.matrix(xy))); r <- rc[, 1] - 1; c <- rc[, 2] - 1
    1 + ((r %/% 2 + c %/% 2) %% 2) + 2 * ((r %/% 4 + c %/% 4) %% 2) }
  go <- cb2(occ); gb <- cb2(bg); ug <- sort(unique(go)); scheme <- "checkerboard2"
  if (length(ug) < 2) { scheme <- "block"; bl <- get.block(occ, bg); go <- bl$occs.grp; gb <- bl$bg.grp; ug <- sort(unique(go)) }
  go <- match(go, ug); gb <- match(gb, ug); gb[is.na(gb)] <- sample(seq_along(ug), sum(is.na(gb)), replace = TRUE)
  grp <- list(occs.grp = go, bg.grp = gb)
  TG <- expand.grid(fc = c("L", "LQ", "H", "LQH", "LQHP", "LQHPT"), rm = seq(0.5, 4, 0.5), stringsAsFactors = FALSE); RR <- list(); MM <- list()
  for (j in seq_len(nrow(TG))) {
    ej <- try(ENMevaluate(occs = cbind(occ, terra::extract(env, occ, ID = FALSE)), bg = cbind(bg, terra::extract(env, bg, ID = FALSE)), algorithm = "maxnet",
                          partitions = "user", user.grp = grp, other.settings = list(validation.bg = "full"), tune.args = list(fc = TG$fc[j], rm = TG$rm[j]),
                          parallel = FALSE, quiet = TRUE), silent = TRUE)
    if (!inherits(ej, "try-error")) { RR[[length(RR) + 1]] <- ej@results; MM[[length(MM) + 1]] <- ej@models[[1]] }
  }
  if (length(RR) == 0) { write.csv(data.frame(species = sp, error = "all settings failed"), fo, row.names = FALSE); next }
  e <- list(); r0 <- do.call(rbind, RR)
  r <- r0; ord <- order(-r$auc.val.avg); pred <- NULL
  for (k in ord) { m <- MM[[k]]; pred <- try(predict(env, m, type = "cloglog", na.rm = TRUE), silent = TRUE); if (!inherits(pred, "try-error")) break }
  po <- terra::extract(pred, occ, ID = FALSE)[, 1]; pb <- terra::extract(pred, bg, ID = FALSE)[, 1]
  th <- sort(unique(c(po, pb))); ss <- sapply(th, function(t) mean(po >= t) + mean(pb < t)); thr <- th[which.max(ss)]
  writeRaster(pred >= thr, file.path(OUTD, paste0("Binary_refit_", sp, ".tif")), overwrite = TRUE, datatype = "INT1U", NAflag = 255)
  write.csv(data.frame(species = sp, n_occ = nrow(occ), partition = scheme, n_folds = length(ug), fc = as.character(r$fc[k]), rm = r$rm[k], auc_val = r$auc.val.avg[k], auc_val_sd = r$auc.val.sd[k],
                       cbi_val = r$cbi.val.avg[k], or10p_val = r$or.10p.avg[k], ormtp_val = r$or.mtp.avg[k], auc_train = r$auc.train[k], threshold = thr,
                       sens_train = mean(po >= thr), spec_train = mean(pb < thr), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))), fo, row.names = FALSE)
  cat(sp, round(r$auc.val.avg[k], 3), round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n")
}
