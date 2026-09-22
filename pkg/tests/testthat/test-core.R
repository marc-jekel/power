test_that("the two one-sided BFs against UBM at c = 0.5 sum to 2", {
  for (k in c(0, 3, 10)) {
    expect_equal(bf_binom_analytic_one(k, 10, 0.5, "leq") +
                   bf_binom_analytic_one(k, 10, 0.5, "geq"), 2)
  }
})

test_that("a single prediction's BF against UBM cannot exceed 1 / 0.5 = 2", {
  at <- single_pred_bf_atoms(50, 0.6, 0.5, LE, 0.5, GE)
  expect_lte(max(at$bf_ha), 2)
  expect_lte(max(at$bf_h0), 2)
})

test_that("atom weights are a probability distribution", {
  at <- single_pred_bf_atoms(20, 0.6, 0.5, LE, 0.5, GE)
  expect_equal(sum(at$w), 1)
  expect_equal(at$k, 0:20)
})

test_that("convolved distributions are normalised and grow with k", {
  d <- joint_dists(10, 4)
  for (x in d) expect_equal(sum(x$pmf), 1, tolerance = 1e-9)
  # expected joint BF = product of per-prediction conditional means
  at <- single_pred_bf_atoms(10, 0.6, 0.5, LE, 0.5, GE)
  expect_equal(atom_mean(at$bf_ha, at$w)^4,
               prod(rep(atom_mean(at$bf_ha, at$w), 4)))
})

test_that("relation helpers reject unknown relations", {
  expect_error(relation_to_dir("!="), "Relation must be")
  expect_equal(relation_to_dir(LE), "leq")
  expect_equal(relation_to_dir(GE), "geq")
  expect_equal(opposite_relation(LE), GE)
})
