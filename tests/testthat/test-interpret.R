test_that("interpret() returns what the underlying function returns", {
  x <- iris[, 1:4]
  fit <- cluster(x, method = "kmeans", k = 3, seed = 1)
  expect_identical(interpret(fit, x[51, ]), ceterisparibus(fit, x[51, ]))
  expect_identical(interpret(fit, x[51, ], n_boot = 5, seed = 1), ceterisparibus(fit, x[51, ], n_boot = 5, seed = 1))
  expect_identical(interpret(fit, x[1:2, ], type = "switch"), switchpoints(fit, x[1:2, ]))
  expect_identical(
    interpret(fit, x[1, ], type = "lime", n_permutations = 50, seed = 1),
    limeexplain(fit, x[1, ], n_permutations = 50, seed = 1)
  )
  expect_identical(interpret(fit, type = "certainty"), certainty(fit))
  expect_identical(interpret(fit, x[1:3, ], type = "certainty", threshold = 0.2), certainty(fit, x[1:3, ], threshold = 0.2))
  expect_identical(
    interpret(fit, type = "importance", n_repeats = 2, seed = 1),
    featureimportance(fit, n_repeats = 2, seed = 1)
  )
  expect_identical(interpret(fit, type = "uncertainty", n_boot = 5, seed = 1), uncertainty(fit, n_boot = 5, seed = 1))
})

test_that("interpret() says which data it needs", {
  fit <- cluster(iris[, 1:4], method = "kmeans", k = 3, seed = 1)
  expect_error(interpret(fit), "`new_data` is required")
  expect_error(interpret(fit, type = "lime"), "`new_data` is required")
  expect_error(interpret(fit, iris[1, 1:4], type = "importance"), "whole fit")
  expect_error(interpret(fit, iris[1, 1:4], type = "nope"), "should be one of")
})
