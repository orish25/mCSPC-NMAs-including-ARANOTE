# Shared function for generating execution logs
generate_execution_logs <- function(script) {
  
  # Log directory
  log_folder_dir <- file.path(dirname(dirname(script)), "log")
  dir.create(log_folder_dir, showWarnings = FALSE)
  
  log_file_dir <- file.path(log_folder_dir, 
                            sub("\\.R$", ".log", basename(script)))
  
  # Console logging
  log_con <- file(log_file_dir, open = "w")
  sink(log_con, type = "output", split = TRUE)
  sink(log_con, type = "message")
  
  old_options <- options("warn")
  options(warn = 1)
  
  on.exit({
    options(old_options)
    sink(type = "output")
    sink(type = "message")
    close(log_con)
  })
  
  # Record execution
  cat("Script:", script, "\n")
  cat("Start time:", as.character(Sys.time()), "\n")
  
  # Run analysis
  tryCatch({
    source(script, echo = FALSE)
  }, error = function(e){
    cat("\nExecution failed:", conditionMessage(e), "\n")
    stop(e)
  }, finally = {
    cat("\nEnd time:", as.character(Sys.time()), "\n")
    print(sessionInfo())
    }
  )
}