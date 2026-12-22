test_that("the current native fitting API does not require public Laplace checks", {
  skip_if_not_installed("ctsem", "4.0.0")
  skip_if_not_installed("JuliaConnectoR")
  expect_true(.ctmaCtsemJuliaLaplaceStatus()$available,
    info = "Native fitting must remain available after ctsem internalises its Laplace check.")
  expect_silent(.ctmaRequireCtsemJuliaLaplace())
})

test_that("the native route recognises the public fitting interface alone", {
  skip_if_not_installed("ctsem", "4.0.0")
  namespace <- new.env(parent = emptyenv())
  for (name in c("ctFit", "ctFitUncertainty", "ctJuliaStatus", "ctJuliaSetup",
      ".ctAnyVarying", ".ctOuterVaryingColumns")) {
    namespace[[name]] <- get(name, envir = asNamespace("ctsem"))
  }
  expect_true(all(.ctmaCtsemJuliaFitAPI(namespace)))
  expect_identical(.ctmaCtsemJuliaCorrectionMode(namespace), "native")
  expect_false(exists("ctLaplaceCheck", namespace, inherits = FALSE))
  expect_false(exists(".ctLaplaceQuadratureGap", namespace, inherits = FALSE))
})

test_that("missing or incompatible fitting functions remain unavailable", {
  skip_if_not_installed("ctsem", "4.0.0")
  namespace <- new.env(parent = emptyenv())
  for (name in c("ctFit", "ctFitUncertainty", "ctJuliaStatus", "ctJuliaSetup",
      ".ctAnyVarying", ".ctOuterVaryingColumns")) {
    namespace[[name]] <- get(name, envir = asNamespace("ctsem"))
  }
  for (name in c("ctFit", "ctFitUncertainty", "ctJuliaStatus", "ctJuliaSetup",
      ".ctAnyVarying", ".ctOuterVaryingColumns")) {
    saved <- namespace[[name]]
    rm(list = name, envir = namespace)
    expect_false(all(.ctmaCtsemJuliaFitAPI(namespace)), info = name)
    namespace[[name]] <- saved
  }
  namespace$ctFit <- function(datalong, model, ...) NULL
  expect_false(.ctmaCtsemJuliaFitAPI(namespace)[["ctFit"]])
  namespace$ctFit <- "not a function"
  expect_false(.ctmaCtsemJuliaFitAPI(namespace)[["ctFit"]])
  expect_true(all(!.ctmaCtsemJuliaFitAPI(NULL)))
})
