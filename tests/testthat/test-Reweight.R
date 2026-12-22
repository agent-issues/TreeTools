test_that("Reweight()", {
  mat <- rbind(
    a = c(c1 = 0, c2 = 0, c3 = 2, c4 = 0),
    b = c(0, 0, 2, 0),
    c = c(1, 0, 3, 0),
    d = c(1, 0, 3, 0))
  dat <- MatrixToPhyDat(mat)
  
  expect_error(Reweight(mat, letters[1:4]),
               "must be a numeric vector")
  expect_error(Reweight(mat, 1:2),
               "Length of `weights` \\(2\\) must match .* characters \\(4\\)")
  expect_error(Reweight(mat, 1:8),
               "Length of `weights` \\(8\\) must match .* characters \\(4\\)")
  expect_error(Reweight(mat, c("-1" = 2, "999" = 911)),
               "Indices in `names\\(weights\\)` .*ween 1 and 4. Found -1, 999")
  
  newWeights <- c(0, 1, 3, 1)
  expect_equal(
    Reweight(mat, newWeights),
    `colnames<-`(mat[, c(2, 3, 3, 3, 4)],
                 c("c2_1", "c3_1", "c3_2", "c3_3", "c4_1"))
  )
  
  rwDat <- Reweight(dat, c("3" = 3, "2" = 1, "1" = 0))
  expect_equal(PhyDatToMatrix(rwDat), PhyDatToMatrix(dat))
  rwAtt <- attributes(rwDat)
  sameAtt <- c("names", "nc", "levels", "allLevels", "contrast", "type",
               "nr", "index", "class")
  expect_equal(rwAtt[sameAtt], attributes(dat)[sameAtt])
  expect_equal(sum(rwAtt[["weight"]]), sum(newWeights))
  expect_equal(rwAtt[["weight"]], c(0, 2, 3))
})

test_that("Reweight() okay with tree search", {
  skip_if_not_installed("TreeSearch")
  library("TreeSearch")
  tree <- NJTree(Lobo.phy)
  expect_equal(TreeLength(tree, Reweight(Lobo.phy,
                                       rep_len(2, length(Lobo.data[[1]])))),
               TreeLength(tree, Lobo.phy) * 2)
  
  expect_equal(TreeLength(tree, Reweight(Lobo.phy[, 9:12], c(0, 100, 1, 0))),
               TreeLength(tree, Lobo.phy[, 10]) * 100 +
                 TreeLength(tree, Lobo.phy[, 11])) # = 105
})

test_that("Weights survive subsetting", {
  mat <- cbind(c(0, 1, 0, 1, 0, 1, 0, 1),
               c(0, 0, 0, 0, 1, 1, 1, 1),
               c(0, 0, 1, 1, 0, 0, 1, 1))
  rownames(mat) <- paste0("t", 1:8)
  dat <- MatrixToPhyDat(mat)
  Weight <- function(x) attr(x, "weight")
  weighted <- Reweight(dat, c(3, 1, 2))

  # Taxa
  expect_identical(Weight(weighted[1:7]), c(3L, 1L, 2L))
  expect_identical(Weight(weighted[-8]), c(3L, 1L, 2L))
  expect_identical(Weight(weighted[paste0("t", 7:1), ]), c(3L, 1L, 2L))

  # Characters
  expect_identical(Weight(weighted[, 3:2]), 2:1)
  expect_identical(Weight(weighted[, -1]), 1:2)
  expect_identical(Weight(weighted[, c(TRUE, FALSE, TRUE)]), 3:2)
  expect_identical(Weight(weighted[1:7, c(1, 3, 1)]), c(6L, 2L))

  # Patterns that differ only in dropped taxa are merged; weights are summed
  merged <- weighted[c("t1", "t4", "t5", "t8")] # 0101, 0011, 0101
  expect_identical(attr(merged, "index"), c(1L, 2L, 1L))
  expect_identical(Weight(merged), c(5L, 1L))

  # Zero and fractional weights
  expect_identical(Weight(Reweight(dat, c(0, 1, 2))[1:7]), 0:2)
  expect_equal(Weight(Reweight(dat, c(0.5, 1, 2.25))[1:7]), c(0.5, 1, 2.25))

  # Characters that share a pattern share its weight
  shared <- Reweight(MatrixToPhyDat(mat[, c(1, 1, 2)]), c(1, 3, 5))
  expect_identical(Weight(shared[1:7]), 4:5)
  expect_identical(Weight(shared[, 2:3]), c(2L, 5L))

  # Division does not leave whole weights fractional: 49 * (1 / 49) != 1
  many <- Reweight(MatrixToPhyDat(mat[, rep(1, 49)]), c(1, rep(0, 48)))
  expect_identical(Weight(many[1:7]), 1L)

  # Weights beyond the integer range are retained
  expect_equal(Weight(Reweight(dat, c(1, 1, 2 ^ 33))[1:7]), c(1, 1, 2 ^ 33))
})

test_that("Subsetting unweighted data is unaffected by weight handling", {
  data("Lobo", package = "TreeTools")
  mat <- PhyDatToMatrix(Lobo.phy)
  # Not comparing entire objects, whose levels may bear a `fastmatch` hash table
  ExpectSame <- function(x, y) {
    expect_identical(attr(x, "weight"), attr(y, "weight"))
    expect_identical(attr(x, "index"), attr(y, "index"))
    expect_identical(PhyDatToMatrix(x), PhyDatToMatrix(y))
  }
  ExpectSame(Lobo.phy[1:12], MatrixToPhyDat(mat[1:12, ]))
  ExpectSame(Lobo.phy[-3, 20:40], MatrixToPhyDat(mat[-3, 20:40]))
  ExpectSame(Lobo.phy[, 5], MatrixToPhyDat(mat[, 5, drop = FALSE]))

  noWeight <- Lobo.phy
  attr(noWeight, "weight") <- NULL
  ExpectSame(noWeight[1:12], Lobo.phy[1:12])
})
