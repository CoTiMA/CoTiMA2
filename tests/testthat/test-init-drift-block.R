# Primary-study summaries with random intercepts modelled as extra processes
# carry a DRIFT matrix that is larger than n.latent x n.latent. The summary
# tables must contain only the block of the observed processes.

drift_table <- function(n.states) {
  grid <- expand.grid(row = seq_len(n.states), col = seq_len(n.states))
  data.frame(matrix = "DRIFT", row = grid$row, col = grid$col,
             mode = 10 * grid$row + grid$col,
             sd = grid$row + grid$col / 10,
             "2.5%" = -1, "97.5%" = 1, check.names = FALSE)
}

test_that("the drift block of a two-process fit is returned unchanged", {
  pm <- rbind(drift_table(2),
              data.frame(matrix = "DIFFUSIONcov", row = 1, col = 1, mode = 5,
                         sd = 1, "2.5%" = 0, "97.5%" = 2, check.names = FALSE))
  expect_identical(CoTiMA2:::.ctmaInitDriftBlock(pm, "mode", 2L),
                   c(11, 21, 12, 22))
})

test_that("random-intercept processes are excluded from the drift block", {
  pm <- drift_table(4)  # two processes plus two random-intercept states
  expect_identical(CoTiMA2:::.ctmaInitDriftBlock(pm, "mode", 2L),
                   c(11, 21, 12, 22))
  expect_identical(CoTiMA2:::.ctmaInitDriftBlock(pm, "sd", 2L),
                   c(1.1, 2.1, 1.2, 2.2))
  expect_length(CoTiMA2:::.ctmaInitDriftBlock(pm, "2.5%", 2L), 4L)
})

test_that("tables with row names instead of a matrix column are supported", {
  pm <- as.matrix(drift_table(3)[, -1])
  rownames(pm) <- rep("DRIFT", nrow(pm))
  expect_identical(CoTiMA2:::.ctmaInitDriftBlock(pm, "mode", 2L),
                   c(11, 21, 12, 22))
})

test_that("only drift columns are labelled as discrete-time effects", {
  expect_identical(
    CoTiMA2:::.ctmaDiscreteTimeLabels(c("", "V1toV1", "V2toV1")),
    c("", "V1toV1 discrete time", "V2toV1 discrete time"))
})
