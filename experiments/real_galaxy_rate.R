
rm(list=ls())
source("helper/real_galaxy_rate_helper.R")

n_clust <- 4
n_iter <- 10000
gammas <- c(1,2,3,5,10,20)
seeds <- 1:10
skip_existing <- TRUE


#'------------------------------------------------------------------------------
#' run experiment

# tasks <- expand.grid(aug = rev(gammas), seed = seeds)
# tasks <- tasks[order(-tasks$aug, tasks$seed), , drop = FALSE]
# rownames(tasks) <- NULL
# 
# result_path <- function(aug, seed) {
#   file.path(RUNS, "hardcore", paste0("gamma", aug), paste0("seed", seed), "info.rds")
# }
# 
# completed <- vapply(seq_len(nrow(tasks)), function(i) {
#   f <- result_path(tasks$aug[i], tasks$seed[i])
#   if (!skip_existing || !file.exists(f)) return(FALSE)
#   info <- tryCatch(readRDS(f), error = function(e) NULL)
#   is.list(info) && length(info$ess) > 0L &&
#     length(info$time) == 1L && is.finite(info$time)
# }, logical(1))
# 
# message("Skipping ", sum(completed), " existing completed jobs")
# tasks <- tasks[!completed, , drop = FALSE]
# 
# if (nrow(tasks) == 0L) {
#   message("All requested results are already saved.")
# } else {
#   n_clust <- min(n_clust, nrow(tasks))
#   message("Running ", nrow(tasks), " jobs using ", n_clust, " PSOCK workers")
# 
#   cl <- makeCluster(n_clust, type = "PSOCK",
#                     outfile = "real_galaxy_parallel_workers.log")
# 
#   job_results <- tryCatch({
#     clusterEvalQ(cl, {
#       set.seed(1)
#       source("helper/real_galaxy_rate_helper.R")
#       library(coda)
#       NULL
#     })
#     clusterExport(cl, "eta_kmeans", envir = environment())
# 
#     parLapplyLB(cl, seq_len(nrow(tasks)), function(i, task_table, iterations) {
#       aug <- task_table$aug[i]
#       seed <- task_table$seed[i]
#       wd <- file.path(RUNS, "hardcore", paste0("gamma", aug),
#                       paste0("seed", seed))
#       dir.create(wd, recursive = TRUE, showWarnings = FALSE)
#       t0 <- proc.time()[["elapsed"]]
# 
#       tryCatch({
#         get_results(kernel = "hardcore", eta = eta_kmeans,
#                     n_iter = iterations, aug = aug, seed = seed)
#         if (!file.exists(file.path(wd, "info.rds"))) {
#           stop("Expected info.rds was not saved")
#         }
#         data.frame(gamma = aug, seed = seed, ok = TRUE,
#                    elapsed_min = (proc.time()[["elapsed"]] - t0) / 60,
#                    error = "")
#       }, error = function(e) {
#         data.frame(gamma = aug, seed = seed, ok = FALSE,
#                    elapsed_min = (proc.time()[["elapsed"]] - t0) / 60,
#                    error = conditionMessage(e))
#       })
#     }, task_table = tasks, iterations = n_iter)
#   }, finally = stopCluster(cl))
# 
#   job_summary <- do.call(rbind, job_results)
#   write.csv(job_summary, "real_galaxy_parallel_summary.csv", row.names = FALSE)
#   print(job_summary)
#   if (any(!job_summary$ok)) {
#     warning("Some jobs failed: inspect real_galaxy_parallel_summary.csv and the worker log")
#   } else {
#     message("All submitted jobs completed successfully")
#   }
# }


#'------------------------------------------------------------------------------
#' plots

results <- do.call(rbind, lapply(gammas, function(gamma) {
  
  do.call(rbind, lapply(seeds, function(seed) {
    info <- readRDS(file.path(RUNS, "hardcore", paste0("gamma", gamma),
                              paste0("seed", seed), "info.rds"))
    
    ess  <- as.numeric(info$ess)
    asjd <- as.numeric(info$asjd)
    time <- as.numeric(info$time)
    
    data.frame(gamma = gamma, seed = seed, ESS_iter = ess / n_iter, ASJD = asjd,
      ESS_sec = ess / time, ASJD_sec = asjd / time, CPU_time = time)
  }))
}))


summary_asjd      <- summarize(results, "ASJD")
summary_asjd_rate <- summarize(results, "ASJD_sec")
summary_ess_iter  <- summarize(results, "ESS_iter")
summary_ess_rate  <- summarize(results, "ESS_sec")
summary_time      <- summarize(results, "CPU_time")


plot_ess_iter <- plot_errorbar_gg(summary_ess_iter, title = "ESS/iter",
      xlab = expression("Aug. Fac. (" * gamma * ")"))

plot_ess_rate <- plot_errorbar_gg(summary_ess_rate, title = "ESS/s",
      xlab = expression("Aug. Fac. (" * gamma * ")"))

plot_time <- plot_errorbar_gg(summary_time, title = "CPU Time (s)",
      xlab = expression("Aug. Fac. (" * gamma * ")"))

plot_asjd <- plot_errorbar_gg(summary_asjd, title = "ASJD",
      xlab = expression("Aug. Fac. (" * gamma * ")"))

plot_asjd_rate <- plot_errorbar_gg(summary_asjd_rate, title = "ASJD/s",
      xlab = expression("Aug. Fac. (" * gamma * ")"))


plot_ess <- (plot_ess_iter + plot_ess_rate) + plot_layout(nrow = 1, ncol = 2)

print(plot_ess)

plot_asjd <- (plot_asjd + plot_asjd_rate) + plot_layout(nrow = 1, ncol = 2)

print(plot_asjd)

print(plot_time)




