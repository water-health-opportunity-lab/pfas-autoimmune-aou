library(nimble)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
input_path <- args[1]
function_path <- args[2]
model_code_path <- args[3]
status_path <- args[4]

record_progress <- function(message) {
  cat(format(Sys.time()), message, "\n")
  flush.console()
}

write_status <- function(status, details = list()) {
  result <- c(list(
    status = status,
    timestamp = Sys.time()
  ), details)
  temporary_path <- paste0(status_path, ".tmp")
  saveRDS(result, temporary_path)
  stopifnot(file.rename(temporary_path, status_path))
}

tryCatch({
  write_status("initializing")
  record_progress("Loading validated model inputs")
  configuration <- readRDS(input_path)
  input <- configuration$model_input
  set.seed(configuration$metadata$seed)
  source(function_path, local = .GlobalEnv)
  model_code <- readRDS(model_code_path)
  stopifnot(
    is.call(model_code),
    all(configuration$input_validation),
    all(configuration$initialization_validation)
  )

  record_progress(paste("Disease:", input$disease))
  record_progress(paste("Participants:", input$n_estimation))
  write_status("constructing")
  construction_time <- system.time({
    model <- nimbleModel(
      code = model_code,
      constants = input$constants,
      data = input$data,
      inits = configuration$initial_values,
      check = TRUE,
      calculate = FALSE
    )
  })

  record_progress("Full model construction completed")
  write_status("calculating")
  calculation_time <- system.time({
    initial_log_probability <- model$calculate()
  })
  stopifnot(is.finite(initial_log_probability))
  record_progress("Initial joint log probability is finite")

  write_status("compiling", list(
    construction_seconds = unname(construction_time["elapsed"]),
    calculation_seconds = unname(calculation_time["elapsed"])
  ))
  record_progress("Compiling full disease-specific model")
  compilation_time <- system.time({
    compiled_model <- compileNimble(model)
  })

  compiled_log_probability <- compiled_model$calculate()
  stopifnot(
    is.finite(compiled_log_probability),
    isTRUE(all.equal(
      initial_log_probability,
      compiled_log_probability,
      tolerance = 1e-8
    ))
  )

  write_status("compiled", list(
    disease = input$disease,
    n_participants = input$n_estimation,
    construction_seconds = unname(construction_time["elapsed"]),
    calculation_seconds = unname(calculation_time["elapsed"]),
    compilation_seconds = unname(compilation_time["elapsed"]),
    likelihood_validation_passed = TRUE
  ))
  record_progress("Full model compilation and validation completed")
}, error = function(e) {
  write_status("failed", list(
    error_message = conditionMessage(e)
  ))
  record_progress(conditionMessage(e))
  quit(save = "no", status = 1L)
})
