test_that('the nesting relation separates the diagnostic cases', {
 input <- 7164.631
 expect_equal(.ctmaEqualRefitRelation(7166.476, input), 'worse_than_input')
 expect_equal(.ctmaEqualRefitRelation(7229.387, input), 'worse_than_input')
 expect_equal(.ctmaEqualRefitRelation(input, input), 'at_input_optimum')
 expect_equal(.ctmaEqualRefitRelation(input + 1e-9, input), 'at_input_optimum')
 expect_equal(.ctmaEqualRefitRelation(7000, input), 'better_than_input')
 expect_true(is.na(.ctmaEqualRefitRelation(NA_real_, input)))
 expect_true(is.na(.ctmaEqualRefitRelation(7166.476, NA_real_)))
})

test_that('the tolerance scales with the reported -2LL', {
 expect_equal(.ctmaEqualRefitTolerance(0), 1e-6)
 expect_equal(.ctmaEqualRefitTolerance(7164.631), 1e-6 * 7164.631)
 expect_equal(.ctmaEqualRefitRelation(7164.631 + 0.001, 7164.631), 'at_input_optimum')
 expect_equal(.ctmaEqualRefitRelation(7164.631 - 0.001, 7164.631), 'at_input_optimum')
 expect_equal(.ctmaEqualRefitRelation(7164.631 - 1, 7164.631), 'better_than_input')
})

test_that('the spread over starts detects multimodal refits', {
 expect_equal(.ctmaEqualRefitSpread(c(7166.476, 7229.387)), 7229.387 - 7166.476)
 expect_equal(.ctmaEqualRefitSpread(c(7166.476, 7166.476)), 0)
 expect_true(is.na(.ctmaEqualRefitSpread(7166.476)))
 expect_true(is.na(.ctmaEqualRefitSpread(c(NA_real_, NA_real_))))
 expect_equal(.ctmaEqualRefitSpread(c(NA_real_, 7166.476, 7229.387)), 7229.387 - 7166.476)
 expect_equal(.ctmaEqualRefitSpread(c(7166.476, NA_real_)), NA_real_)
})

test_that('the supplied -2LL is read from every supported container', {
 expect_equal(.ctmaEqualInputMinus2ll(list(summary = list(minus2ll = 7164.631))), 7164.631)
 expect_equal(.ctmaEqualInputMinus2ll(list(estimate = list(loglik = -3582.3155))), 7164.631)
 expect_equal(.ctmaEqualInputMinus2ll(list(optimization = list(loglik = -3582.3155))), 7164.631)
 expect_true(is.na(.ctmaEqualInputMinus2ll(list())))
 expect_true(is.na(.ctmaEqualInputMinus2ll(list(summary = list(minus2ll = c(1, 2))))))
 expect_true(is.na(.ctmaEqualInputMinus2ll(list(summary = list(minus2ll = NA_real_)))))
})

test_that('the refit -2LL is read from summary objects', {
 expect_equal(.ctmaEqualRefitMinus2ll(list(loglik = -3583.238)), 7166.476)
 expect_equal(.ctmaEqualRefitMinus2ll(list(minus2ll = 7229.387)), 7229.387)
 expect_true(is.na(.ctmaEqualRefitMinus2ll(list())))
 expect_true(is.na(.ctmaEqualRefitMinus2ll(list(loglik = c(-1, -2)))))
})

test_that('refit controls are validated before any fit', {
 expect_equal(.ctmaEqualCountArgument(5L, 'refitAttempts', 1L), 5L)
 expect_equal(.ctmaEqualCountArgument(1, 'refitAttempts', 1L), 1L)
 expect_equal(.ctmaEqualCountArgument(0L, 'refitSeed', 0L), 0L)
 expect_error(.ctmaEqualCountArgument(0L, 'refitAttempts', 1L), 'single integer')
 expect_error(.ctmaEqualCountArgument(2.5, 'refitAttempts', 1L), 'single integer')
 expect_error(.ctmaEqualCountArgument('5', 'refitAttempts', 1L), 'single integer')
 expect_error(.ctmaEqualCountArgument(NA_integer_, 'refitAttempts', 1L), 'single integer')
 expect_error(.ctmaEqualCountArgument(c(1L, 2L), 'refitAttempts', 1L), 'single integer')
 expect_error(.ctmaEqualCountArgument(-1L, 'refitSeed', 0L), 'single integer')
})

test_that('ctmaEqual exposes the refit controls and records them', {
 f <- formals(ctmaEqual)
 expect_equal(f$refitAttempts, 5L)
 expect_null(f$refitSeed)
 expect_true('refitAttempts' %in% names(f))
 expect_true('refitSeed' %in% names(f))
})
