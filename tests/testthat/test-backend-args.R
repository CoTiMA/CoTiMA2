test_that("Native ctsem Julia is default and explicit Stan preserves legacy defaults", {
  expect_identical(ctmaBackendDefaults(), ctmaBackendDefaults("ctsemjulia"))
  expect_false(ctmaBackendDefaults("stan")$optimcontrol$estonly)
  expect_gt(ctmaBackendDefaults("stan")$optimcontrol$finishsamples, 0L)
  expect_identical(
    ctmaBackendDefaults("stan", "Bayes", "ctmaReFit"),
    CoTiMAStanctArgs
  )
})

test_that("Julia defaults are workflow and estimation specific", {
  ml <- ctmaBackendDefaults("julia", "ML", "ctmaJuliaFit")
  bayes <- ctmaBackendDefaults("julia", "Bayes", "ctmaJuliaFit")
  re_bayes <- ctmaBackendDefaults("julia", "Bayes", "ctmaReFit")
  package_ml <- ctmaBackendDefaults("julia", "ML", "ctmaFit")

  expect_identical(ml$carefulFit, TRUE)
  expect_identical(ml$julia_threads, "auto")
  expect_identical(ml$subject_threads, "auto")
  expect_identical(ml$multistart, 1L)
  expect_true(ml$uncertainty)
  expect_true(ml$transformed)
  expect_false("chains" %in% names(ml))
  expect_identical(bayes$metric, "diagonal")
  expect_identical(bayes$chains, 4L)
  expect_false("maxiters" %in% names(bayes))
  expect_identical(re_bayes$metric, "dense")
  expect_identical(re_bayes$progress_every, 25L)
  expect_true(package_ml$uncertainty)
  expect_true(package_ml$transformed)

  expect_error(
    ctmaBackendDefaults("julia", "ML", "ctmaReFit"),
    "currently support only"
  )
})

test_that("ctsemjulia defaults expose the native interface", {
  defaults <- ctmaBackendDefaults("ctsemjulia")

  expect_named(defaults, c(
    "study_id", "study_id_ti", "study_dummy_ti",
    "study_random_effects", "study_covariance", "subject_random_effects",
    "study_parameters", "subject_parameters", "reDRIFT",
    "reDIFFUSION", "reT0VAR", "remove_study_fixed_effects",
    "sdscale_study", "inits", "intoverpop", "stationary", "optimcontrol", "priors", "verbose"
  ))
  expect_true(defaults$remove_study_fixed_effects)
  expect_identical(defaults$sdscale_study, 1)
  expect_identical(defaults$optimcontrol$uncertainty, "hessian")
  bayes_defaults <- ctmaBackendDefaults(
    "ctsemjulia", "Bayes", "ctmaFit"
  )
  expect_null(bayes_defaults$sampleControl$sampler)
  expect_null(bayes_defaults$sampleControl$chains)
  expect_null(bayes_defaults$sampleControl$warmup)
  expect_null(bayes_defaults$sampleControl$draws)
  expect_null(bayes_defaults$sampleControl$processes)
  init_defaults <- ctmaBackendDefaults("ctsemjulia", "ML", "ctmaInit")
  expect_named(
    init_defaults,
    c("inits", "intoverpop", "stationary", "optimcontrol", "priors", "verbose")
  )
  expect_identical(init_defaults$optimcontrol$uncertainty, "hessian")
})

test_that("ctsemjulia resolves separately from the CoTiMA2 Julia backend", {
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    .package = "CoTiMA2"
  )
  expect_message(
    resolved <- CoTiMA2:::.ctmaResolveFitBackend(
      backend = "ctsemjulia",
      backendArgs = list(study_random_effects = "CINT"),
      estimation = "ML",
      workflow = "ctmaFit"
    ),
    "Julia"
  )
  expect_identical(resolved$backend, "ctsemjulia")
  expect_identical(
    resolved$backend_args$optimcontrol$uncertainty, "hessian"
  )

  resolved_partial <- CoTiMA2:::.ctmaResolveFitBackend(
    backend = "ctsemjulia",
    backendArgs = list(optimcontrol = list(laplace_inner_maxiter = 500L)),
    estimation = "ML",
    workflow = "ctmaFit"
  )
  expect_identical(
    resolved_partial$backend_args$optimcontrol$uncertainty, "hessian"
  )
  expect_identical(
    resolved_partial$backend_args$optimcontrol$laplace_inner_maxiter, 500L
  )
  expect_identical(resolved$backend_args$study_random_effects, "CINT")
  expect_null(resolved$stan_args)
  resolved_saem <- CoTiMA2:::.ctmaResolveFitBackend(
    backend = "ctsemjulia", estimation = "Bayes", workflow = "ctmaFit",
    backendArgs = list(sampleControl = list(
      sampler = "saem", chains = 3L, maxDraws = 8000L
    ))
  )
  expect_identical(resolved_saem$backend_args$sampleControl$sampler, "saem")
  expect_null(resolved_saem$backend_args$sampleControl$placement)
  expect_identical(resolved_saem$backend_args$sampleControl$chains, 3L)
  expect_identical(resolved_saem$backend_args$sampleControl$maxDraws, 8000L)
  expect_error(
    CoTiMA2:::.ctmaResolveFitBackend(
      backend = "ctsemjulia", estimation = "Bayes", workflow = "ctmaFit",
      backendArgs = list(sampleControl = list(sampler = "slice"))
    ),
    "nuts.*saem"
  )
})

test_that("ctmaAllInvFit exposes Julia backend defaults", {
  defaults <- ctmaBackendDefaults("julia", "ML", "ctmaAllInvFit")
  expect_true(defaults$uncertainty)
  expect_true(defaults$transformed)
  expect_true(all(c("backend", "backendArgs") %in%
                    names(formals(ctmaAllInvFit))))
})

test_that("central core resolution is backend aware", {
  stan <- CoTiMA2:::.ctmaResolveCores(
    -1L, backend = "stan", max_stan_workers = 8L, announce = FALSE
  )
  expect_gte(stan$resolved, 1L)
  expect_lte(stan$resolved, 8L)

  tasks <- CoTiMA2:::.ctmaResolveCores(
    12L, backend = "stan", task_count = 3L,
    max_stan_workers = 32L, announce = FALSE
  )
  expect_identical(tasks$resolved, min(3L, tasks$available))

  julia <- CoTiMA2:::.ctmaResolveCores(
    -1L, backend = "julia", max_stan_workers = 1L, announce = FALSE
  )
  expect_identical(julia$resolved, max(1L, julia$available - 1L))

  native <- CoTiMA2:::.ctmaResolveCores(
    -1L, backend = "ctsemjulia", max_stan_workers = 1L,
    announce = FALSE
  )
  expect_identical(native$resolved, max(1L, native$available - 1L))
})

test_that("backend overrides merge recursively and by name", {
  defaults <- list(
    iter = 1000L,
    verbose = 0L,
    control = list(adapt_delta = 0.8, max_treedepth = 10L)
  )
  result <- CoTiMA2:::.ctmaMergeBackendArgs(defaults, list(
    control = list(max_treedepth = 12L),
    iter = 500L
  ))

  expect_identical(result$iter, 500L)
  expect_identical(result$verbose, 0L)
  expect_identical(result$control$adapt_delta, 0.8)
  expect_identical(result$control$max_treedepth, 12L)
})

test_that("empty top-level and nested backend lists are valid", {
  defaults <- list(control = list(), iter = 1000L)
  expect_identical(
    CoTiMA2:::.ctmaMergeBackendArgs(defaults, list()),
    defaults
  )
  expect_identical(
    CoTiMA2:::.ctmaMergeBackendArgs(defaults, list(control = list())),
    defaults
  )
})

test_that("backend overrides reject unnamed and unknown controls", {
  defaults <- list(iter = 1000L, control = list(adapt_delta = 0.8))

  expect_error(
    CoTiMA2:::.ctmaMergeBackendArgs(defaults, list(500L)),
    "fully named list"
  )
  expect_error(
    CoTiMA2:::.ctmaMergeBackendArgs(defaults, list(unknown = 1)),
    "Unknown backendArgs: unknown"
  )
  expect_error(
    CoTiMA2:::.ctmaMergeBackendArgs(
      defaults, list(control = list(unknown = 1))
    ),
    "Unknown backendArgs\\$control: unknown"
  )
})

test_that("backend defaults are isolated between calls", {
  first <- ctmaBackendDefaults("julia", "ML", "ctmaJuliaFit")
  first$maxiters <- 999L
  second <- ctmaBackendDefaults("julia", "ML", "ctmaJuliaFit")
  expect_identical(second$maxiters, 5000L)

  stan_first <- ctmaBackendDefaults("stan")
  stan_first$control$adapt_delta <- 0.99
  expect_identical(ctmaBackendDefaults("stan")$control$adapt_delta, 0.8)
})

test_that("Stan defaults come from a fresh private factory", {
  first <- CoTiMA2:::.ctmaStanBackendDefaults()
  first$iter <- 3L
  first$optimcontrol$finishsamples <- 7L
  second <- CoTiMA2:::.ctmaStanBackendDefaults()
  expect_identical(second$iter, 1000)
  expect_identical(second$optimcontrol$finishsamples, 1000)
  expect_identical(ctmaBackendDefaults("stan"), CoTiMAStanctArgs)
})

test_that("legacy Stan argument use is deprecated", {
  expect_warning(
    CoTiMA2:::.ctmaResolveFitBackend(
      backend = "stan",
      legacy_stan_args = list(iter = 500L),
      workflow = "ctmaFit"
    ),
    "CoTiMAStanctArgs"
  )
})
test_that("CoTiMA2 preview identity and major-call notices are explicit", {
  call_state <- getFromNamespace(".ctma_call_state", "CoTiMA2")
  call_state$depth <- 0L
  expect_identical(utils::packageDescription("CoTiMA2")$Package, "CoTiMA2")
  # There is no hand-kept version constant any more: the note reads the version
  # from the installed namespace, so the two can no longer drift apart.
  expect_identical(unname(getNamespaceVersion("CoTiMA2")),
    as.character(utils::packageVersion("CoTiMA2")))
  expect_message(
    CoTiMA2:::.ctmaVersionNote(),
    "This is the experimental CoTiMA 2.0 package"
  )
  expect_message(
    CoTiMA2:::.ctmaVersionNote(),
    paste0("(version ", as.character(utils::packageVersion("CoTiMA2")), ")"),
    fixed = TRUE
  )

  major_functions <- c(
    "ctmaPrep", "ctmaInit", "ctmaFit", "ctmaEqual", "ctmaOptimizeFit",
    "ctmaPower", "ctmaBiG", "ctmaPub", "ctmaRedHet",
    "ctmaJuliaFit", "ctmaJuliaSetup", "ctAddJuliaSamples", "ctmaRePrep",
    "ctmaReFit", "ctmaReRedHet"
  )
  for (function_name in major_functions) {
    function_body <- deparse(body(getExportedValue("CoTiMA2", function_name)))
    expect_true(
      any(grepl(".ctmaVersionNote()", function_body, fixed = TRUE)),
      info = function_name
    )
    expect_true(
      any(grepl(".ctmaRegisterExecutionTimer", function_body, fixed = TRUE)),
      info = paste(function_name, "execution timer")
    )
  }
})

test_that("execution timer reports seconds for short calls", {
  timer <- CoTiMA2:::.ctmaRegisterExecutionTimer("exampleFunction")
  expect_message(
    elapsed <- timer(),
    paste0(
      "exampleFunction total wall-clock execution time: ",
      "[0-9]+\\.[0-9]{3} seconds\\."
    )
  )
  expect_true(is.numeric(elapsed))
  expect_gte(elapsed, 0)
})

test_that("nested CoTiMA calls suppress duplicate version notices", {
  call_state <- CoTiMA2:::.ctma_call_state
  call_state$depth <- 0L
  outer_timer <- CoTiMA2:::.ctmaRegisterExecutionTimer("outer")
  expect_silent(CoTiMA2:::.ctmaVersionNote())
  inner_timer <- CoTiMA2:::.ctmaRegisterExecutionTimer("inner")
  expect_silent(CoTiMA2:::.ctmaVersionNote())
  suppressMessages(inner_timer())
  expect_silent(CoTiMA2:::.ctmaVersionNote())
  suppressMessages(outer_timer())
  expect_message(
    CoTiMA2:::.ctmaVersionNote(),
    "This is the experimental CoTiMA 2.0 package"
  )
})


test_that("public fitting and configuration defaults select native ctsem Julia", {
 for (fun in list(ctmaInit, ctmaFit, ctmaFitConfig, ctmaBackendDefaults))
   expect_identical(eval(formals(fun)$backend)[1L], "ctsemjulia")
 expect_identical(ctmaBackendDefaults()$optimcontrol$uncertainty, "hessian")
})

test_that("pooled, power and equality workflows default to native ctsem Julia", {
 local_mocked_bindings(.ctmaRequireCtsemJuliaLaplace=function() list(available=TRUE),
   .package="CoTiMA2")
 for (fun in list(ctmaAllInvFit, ctmaPower, ctmaEqual))
   expect_identical(eval(formals(fun)$backend), c("ctsemjulia", "stan", "julia"))
 for (workflow in c("ctmaAllInvFit", "ctmaEqual")) {
   ml <- ctmaBackendDefaults("ctsemjulia", "ML", workflow)
   expect_identical(ml, ctmaBackendDefaults("ctsemjulia", "ML", "ctmaInit"))
   expect_identical(ml$optimcontrol$uncertainty, "hessian")
   expect_identical(ctmaBackendDefaults("ctsemjulia", "Bayes", workflow),
     ctmaBackendDefaults("ctsemjulia", "Bayes", "ctmaInit"))
   resolved <- .ctmaResolveFitBackend("ctsemjulia", list(optimcontrol=list(maxiter=50L)),
     estimation="ML", workflow=workflow)
   expect_identical(resolved$backend, "ctsemjulia")
   expect_identical(resolved$backend_args$optimcontrol,
     list(uncertainty="hessian", maxiter=50L))
 }
 expect_error(ctmaBackendDefaults("ctsemjulia", "ML", "ctmaReFit"), "currently available for")
 expect_error(.ctmaCheckCtsemJuliaRequest("ctsemjulia", "ctmaReFit"),
   "Use backend = 'stan' or 'julia' here")
})

test_that("native sampler and optimizer controls pass the ctsemjulia validation", {
  # The accepted set is wider than the names listed by ctmaBackendDefaults().
  # `.ctmaResolveFitBackend()` treats optimcontrol as an extensible ctsem
  # interface and validates sampleControl against its own allowlist, so a
  # control that ctsem documents must not be rejected here. Pinned because the
  # visible defaults suggest a narrower interface than the one that is usable.
  local_mocked_bindings(
    .ctmaRequireCtsemJuliaLaplace = function() list(available = TRUE),
    .package = "CoTiMA2"
  )
  resolve <- function(estimation, args = list()) {
    suppressMessages(.ctmaResolveFitBackend(
      backend = "ctsemjulia", backendArgs = args,
      estimation = estimation, workflow = "ctmaFit"
    ))
  }

  # NUTS tuning: tree depth and step-size adaptation are ctsem controls that
  # the visible defaults do not list.
  nuts <- resolve("Bayes", list(sampleControl = list(
    sampler = "nuts", maxdepth = 12L, target_accept = 0.9, maxdelta = 0.99,
    init_scale = 0.05, adapt_metric = "dense", adapt_effects = FALSE,
    settleTol = 0.01
  )))
  control <- nuts$backend_args$sampleControl
  expect_identical(control$sampler, "nuts")
  expect_identical(control$maxdepth, 12L)
  expect_identical(control$target_accept, 0.9)
  expect_identical(control$maxdelta, 0.99)
  expect_identical(control$init_scale, 0.05)
  expect_identical(control$adapt_metric, "dense")
  expect_identical(control$adapt_effects, FALSE)
  expect_identical(control$settleTol, 0.01)

  # Stan-style aliases are accepted as well.
  aliases <- resolve("Bayes", list(
    sampleControl = list(max_treedepth = 11L, adapt_delta = 0.95)
  ))
  expect_identical(aliases$backend_args$sampleControl$max_treedepth, 11L)
  expect_identical(aliases$backend_args$sampleControl$adapt_delta, 0.95)

  # The sampling length can be requested directly, without ctmaFit(iter = ).
  length_args <- resolve("Bayes", list(sampleControl = list(iter = 6000L)))
  expect_identical(length_args$backend_args$sampleControl$iter, 6000L)

  # Unset controls stay unset: they are dropped, never filled with a guess.
  plain <- resolve("Bayes")
  expect_length(plain$backend_args$sampleControl, 0L)

  # The documented fast-diagnostics recipe keeps the explicit Hessian default.
  fast <- resolve("ML", list(optimcontrol = list(estonly = TRUE)))
  expect_identical(
    fast$backend_args$optimcontrol, list(uncertainty = "hessian", estonly = TRUE)
  )
  iter_limit <- resolve("ML", list(optimcontrol = list(maxiter = 20000L)))
  expect_identical(
    iter_limit$backend_args$optimcontrol,
    list(uncertainty = "hessian", maxiter = 20000L)
  )

  # A genuinely unknown control is still rejected, and the message names the
  # complete accepted set so the interface stays discoverable.
  expect_error(
    resolve("Bayes", list(sampleControl = list(slice = TRUE))),
    "Unknown backendArgs\\$sampleControl: slice.*Accepted names: .*maxdepth"
  )
  # Sampler controls are meaningless for an optimized fit.
  expect_error(
    resolve("ML", list(sampleControl = list(maxdepth = 10L))),
    "optimize = FALSE"
  )
})
