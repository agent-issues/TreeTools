test_that("LongBranch() fails safely", {
  expect_error(LongBranch(list(1, 2)), "list of .phylo. objects")
  expect_warning(expect_null(LongBranch(BalancedTree(8))), "edge lengths")
  expect_null(LongBranch(NULL))
})

test_that("LongBranch() succeeds", {
  evenLength <- BalancedTree(8, rep(1, 14))
  expect_equal(unname(LongBranch(evenLength)), rep(0, 8))
  tree <- BalancedTree(8, lengths = c(rep(2, 4), 5:7, rep(2, 4), rep(1, 3)))
  lb <- LongBranch(tree)
  pat <- ape::cophenetic.phylo(tree)
  expect_equal(lb, (colSums(pat) / (NTip(tree) - 1) /
                      mean(pat[upper.tri(pat)])) - 1)
  expect_equal(LongBranch(c(tree, tree)), list(lb, lb))
  expect_equal(LongBranch(c(evenLength, tree)),
               LongBranch(list(evenLength, tree)))
})

test_that("Patristic distances are summed correctly", {
  set.seed(0)
  Check <- function(tree) {
    tree[["edge.length"]] <- runif(dim(tree[["edge"]])[[1]])
    expect_equal(.PatristicSums(tree), colSums(ape::cophenetic.phylo(tree)))
  }
  for (nTip in c(2, 3, 5, 20, 100)) {
    Check(BalancedTree(nTip))
    Check(PectinateTree(nTip))
    Check(StarTree(nTip))
    Check(Postorder(BalancedTree(nTip)))
  }
  Check(UnrootTree(BalancedTree(20)))
  Check(CollapseNode(BalancedTree(20), 24:27))

  integerLengths <- BalancedTree(5)
  integerLengths[["edge.length"]] <- 1:8
  expect_equal(.PatristicSums(integerLengths),
               colSums(ape::cophenetic.phylo(integerLengths)))
  
  lonely <- SingleTaxonTree("t1")
  lonely[["edge.length"]] <- 1
  expect_equal(.PatristicSums(lonely), c(t1 = 0))
})

test_that("patristic_sums() handles invalid input", {
  edge <- Preorder(BalancedTree(4))[["edge"]]
  expect_equal(patristic_sums(edge[0, ], numeric(0)), numeric(0))
  expect_error(patristic_sums(edge, 1:5), "a length for each edge")
  for (bad in c(0, 8, -1, NA)) {
    for (column in 1:2) {
      damaged <- edge
      damaged[3, column] <- bad
      expect_error(patristic_sums(damaged, 1:6), "Invalid tree")
    }
  }
})
