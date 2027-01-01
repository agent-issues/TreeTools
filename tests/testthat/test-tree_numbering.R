nastyEdge <- structure(c(9, 12, 10, 13, 11, 10, 11, 13, 10, 13, 12, 9,
                         5, 10,  1,  2,  3, 13,  9,  4, 11,  7,  8, 6),
                       dim = c(12, 2))
nasty <- structure(list(edge = nastyEdge, Nnode = 5L, tip.label = letters[1:8]),
                   class = "phylo")

expect_postorder <- function(edge) {
  parent <- edge[, 1]
  child <- edge[, 2]
  visited <- logical(max(parent))
  root <- min(parent)
  for (i in seq_along(parent)) {
    visited[parent[i]] <- TRUE
    expect_true(child[i] < root || visited[child[i]])
  }
  expect_equal(visited, c(logical(root - 1), !logical(max(parent) + 1 - root)))
}

test_that("RenumberTree() fails safely", {
  expect_error(RenumberTree(1:3, 1:4), "Length.*must match")
  expect_error(RenumberTree(1:3, 1:4, 5:6), "Length.*match")
  expect_error(RenumberTree(1:4, 1:4, 5:6), "Length mismatch")
})


test_that("RenumberTree() handles polytomies", {
  tr <- ape::read.tree(text = "(a, (b, d, c));")
  edge <- tr$edge
  parent <- edge[, 1]
  child <- edge[, 2]

  ret <- RenumberTree(parent, child)
  expect_equal(c(5, 5, 6, 6, 6), ret[, 1])
  expect_equal(c(1, 6, 2, 3, 4), ret[, 2])


  edge <- structure(c(6L, 7L, 5L, 7L, 6L, 5L,
                      2L, 5L, 3L, 6L, 1L, 4L),
                    dim = c(6L, 2L))

  # Must be in preorder; i.e. each node in left subtree before each node in
  # right subtree for each subtree
  #
  # Also, nodes should be rotated such that the lowest tip in a subtree
  # is always encountered first.
  #
  # These rules ensure a unique representation for any tree.
  expectation <- structure(c(5L, 6L, 6L, 5L, 7L, 7L,
                             6L, 1L, 2L, 7L, 3L, 4L),
                           dim = c(6L, 2L))
  expect_equal(RenumberTree(edge[, 1], edge[, 2]),
               expectation)

  expect_equal(c(9, 10, 10, 11, 11, 11, 10, 12, 12, 13, 13, 9,
                 10, 1, 11,  2,  4,  7, 12,  3, 13,  5,  6, 8),
               as.integer(RenumberTree(nasty$edge[, 1], nasty$edge[, 2])))
})

test_that("RenumberTree() handles singles", {
  withSingles <- ape::read.tree(text = "(a, (b, (c), (((d), (e)))));")
  expect_equal(as.integer(Preorder(withSingles)$edge),
               c(6, 6, 7, 7, 8, 7, 9, 10, 11, 10, 12,
                 1, 7, 2, 8, 3, 9, 10, 11, 4, 12, 5))
})

test_that("Replacement reorder functions work correctly", {
  ## Tree
  tree <- ape::read.tree(text = "((((((1,2),3),4),5),6),(7,(8,(9,(10,(11,12))))));")
  expect_equal(ape::reorder.phylo(tree, "cladewise"), Cladewise(tree))
  expect_equal(ape::reorder.phylo(tree, "pruningwise"), Pruningwise(tree))

  post6 <- Postorder(BalancedTree(6))$edge
  expect_postorder(post6)
  parent6 <- post6[, 1]
  child6 <- post6[, 2]

  # Order of tip pairs is arbitrary\
  expect_equal(1:2, sort(child6[parent6 == 9]))
  expect_equal(4:5, sort(child6[parent6 == 11]))
  expect_equal(c(6, 11), sort(child6[parent6 == 10]))
  expect_equal(c(3, 9), sort(child6[parent6 == 8]))
  expect_equal(c(8, 10), sort(child6[parent6 == 7]))

  star <- ape::read.tree(text = "(a, b, d, c);")
  edge <- RenumberTips(star, letters[1:4])$edge
  expect_equal(edge,
               RenumberTips(star, ape::read.tree(text = "(a, b, c, d);"))$edge)
  expect_equal(star$edge, RenumberTree(edge[, 1], edge[, 2]))
  expect_equal(list(star$edge[, 1], star$edge[, 2]),
               RenumberEdges(edge[, 1], edge[, 2]))
  
  attr(star, "order") <- "preorder"
  expect_equal(attr(RenumberTips(star, letters[1:4]), "order"), "cladewise")
  attr(star, "order") <- NULL
  expect_null(attr(RenumberTips(star, letters[1:4]), "order"))
})

test_that("RenumberTips() with numeric tipOrder", {
  tr <- BalancedTree(6)
  order <- c(6, 5, 4, 2, 3, 1)
  expect_equal(RenumberTips(tr, order), RenumberTips(tr, TipLabels(order)))
})

test_that("RenumberTips() handles misspecification", {
  expect_error(RenumberTips(BalancedTree(8), paste0("t", 0:5)),
               "Missing in `tree`: t0.*Missing in `tipOrder`: t6, t7, t8")
  expect_error(RenumberTips(BalancedTree(8), c(1, 1:8)),
               "Tree labels t1 repeated in `tipOrder`")
})

test_that("RenumberTips() works correctly", {
  abcd <- letters[1:4]
  dcba <- letters[4:1]
  bal7b <- BalancedTree(dcba)
  bsp7b <- as.Splits(bal7b)
  bal7f <- BalancedTree(abcd)
  bsp7f <- as.Splits(bal7f)
  pec7f <- PectinateTree(abcd)
  psp7f <- as.Splits(bal7f)
  pec7b <- PectinateTree(dcba)
  psp7b <- as.Splits(bal7b)

  l7 <- list("bal7b" = bal7b, "bal7f" = bal7f, "pec7f" = pec7f)
  f7 <- list(bal7f, bal7f, pec7f)
  b7 <- list(bal7b, bal7b, pec7b)
  mp7 <- structure(l7, class = "multiPhylo")

  expect_true(all.equal(unname(RenumberTips(l7, dcba)), b7))
  expect_true(all.equal(unname(RenumberTips(l7, 4:1)), b7))
  expect_true(all.equal(unname(RenumberTips(l7, abcd)), f7))
  expect_true(all.equal(unname(RenumberTips(l7, 4:1)), f7))
  
  sl7 <- list("bsp7b" = bsp7b, "bsp7f" = bsp7f, "psp7f" = psp7f)
  sf7 <- list(bsp7f, bsp7f, psp7f)
  sb7 <- list(bsp7b, bsp7b, psp7b)
  
  expect_splits_same <- function(x, y) {
    if (is.list(x)) {
      for (i in seq_along(x)) {
        expect_splits_same(x[[i]], y[[i]])
      }
    } else {
      expect_equal(TipLabels(x), TipLabels(y))
      expect_equal(PolarizeSplits(x, 1), PolarizeSplits(y, 1))
    }
  }
  
  expect_splits_same(RenumberTips(bsp7b, abcd), bsp7f)
  expect_splits_same(RenumberTips(sl7, dcba), sb7)
  expect_splits_same(RenumberTips(sl7, abcd), sf7)
  

  expect_true(all.equal(structure(f7, class = "multiPhylo"),
                        unname(RenumberTips(mp7, abcd))))
  expect_true(all.equal(structure(b7, class = "multiPhylo"),
                        unname(RenumberTips(mp7, dcba))))
  
  expect_null(RenumberTips(NULL))

  expect_equal(Preorder(RenumberTips(l7, c("extra tip", letters[1:5]))),
               Preorder(RenumberTips(l7, letters[1:4])))
  expect_error(RenumberTips(l7, letters[2:5]))
  
  
  expect_equal(
    attr(
      RenumberTips(structure(b7, TipLabel = dcba, class = "multiPhylo"), abcd),
      "TipLabel"
    ),
    abcd
  )
    
})

test_that("RenumberTips.multiPhylo() covers edge cases", {
  mp8 <- structure(
    list(BalancedTree(8), PectinateTree(8)),
    class = "multiPhylo"
  )

  # Numeric tipOrder
  result <- RenumberTips(mp8, 8:1)
  expect_equal(TipLabels(result[[1]]), paste0("t", 8:1))

  # No-op when order already matches (unlabelled: C++ pass-through, unchanged)
  result_noop <- RenumberTips(mp8, TipLabels(mp8[[1]]))
  expect_equal(result_noop[[1]][["edge"]], mp8[[1]][["edge"]])
  expect_equal(result_noop[[2]][["edge"]], mp8[[2]][["edge"]])

  # Duplicate error
  expect_error(RenumberTips(mp8, rep("t1", 8)), "repeated")

  # Length mismatch error
  expect_error(RenumberTips(mp8, paste0("t", 0:5)),
               "Missing in `tree`.*Missing in `tipOrder`")

  # Missing label error
  mp_shared <- structure(
    list(BalancedTree(8), PectinateTree(8)),
    TipLabel = paste0("t", 1:8),
    class = "multiPhylo"
  )
  expect_error(
    RenumberTips(mp_shared, c(paste0("t", 1:7), "t_unknown")),
    "missing from `tipOrder`"
  )
})

test_that("RenumberTips() unlabelled C++ path matches the per-tree path", {
  # The unlabelled multiPhylo / list fast path (renumber_tips_to in C++) must
  # produce results IDENTICAL to applying RenumberTips.phylo per tree, across
  # mixed tip orderings (incl. trees already in target order -> pass-through).
  set.seed(91)
  canon <- paste0("t", 1:12)
  forest <- c(
    list(BalancedTree(canon), PectinateTree(canon)),          # already in order
    lapply(1:6, function(i) ape::rtree(12, br = NULL))         # random orders
  )
  for (target in list(canon, rev(canon))) {
    ref <- lapply(forest, function(tr) RenumberTips(tr, target)) # per-tree R path
    mp  <- RenumberTips(structure(forest, class = "multiPhylo"), target)
    ls  <- RenumberTips(forest, target)                          # list method
    for (i in seq_along(forest)) {
      expect_identical(mp[[i]][["edge"]], ref[[i]][["edge"]])
      expect_identical(mp[[i]][["tip.label"]], ref[[i]][["tip.label"]])
      expect_identical(attr(mp[[i]], "order"), attr(ref[[i]], "order"))
      expect_identical(ls[[i]][["edge"]], ref[[i]][["edge"]])
    }
  }
})

test_that("RenumberTips.multiPhylo() materializes tip.label", {
  # TipLabel-labelled multiPhylo: individual trees should gain tip.label
  # even when the order already matches (needed by RoguePlot and others
  # that later remove TipLabel)
  labs <- paste0("t", 1:6)
  mp_labelled <- structure(
    list(BalancedTree(6), PectinateTree(6)),
    TipLabel = labs,
    class = "multiPhylo"
  )
  result <- RenumberTips(mp_labelled, labs)
  attr(result, "TipLabel") <- NULL
  # After removing TipLabel, individual trees should still have tip.label
  expect_equal(result[[1]][["tip.label"]], labs)
  expect_equal(result[[2]][["tip.label"]], labs)
})

test_that("RenumberTips.multiPhylo() preserves phylo class on elements", {
  labs <- paste0("t", 1:6)
  mp <- structure(
    list(BalancedTree(6), PectinateTree(6)),
    TipLabel = labs,
    class = "multiPhylo"
  )
  result <- RenumberTips(mp, rev(labs))
  # Each element should retain class "phylo", not be downgraded to "list"
  expect_s3_class(.subset2(result, 1), "phylo")
  expect_s3_class(.subset2(result, 2), "phylo")
})

test_that("RenumberTips.multiPhylo() handles unlabelled different orderings", {
  # Trees with different tip orderings in an unlabelled multiPhylo
  tree_abc <- read.tree(text = "(a, (b, c));")
  tree_cab <- read.tree(text = "(c, (a, b));")
  mp_mixed <- structure(list(tree_abc, tree_cab), class = "multiPhylo")

  result <- RenumberTips(mp_mixed, c("a", "b", "c"))
  per_tree <- lapply(mp_mixed, RenumberTips, c("a", "b", "c"))

  expect_equal(result[[1]][["edge"]], per_tree[[1]][["edge"]])
  expect_equal(result[[2]][["edge"]], per_tree[[2]][["edge"]])
  expect_equal(result[[1]][["tip.label"]], c("a", "b", "c"))
  expect_equal(result[[2]][["tip.label"]], c("a", "b", "c"))
})

test_that("RenumberTips.multiPhylo() batch matches per-tree", {
  set.seed(7429)
  trees <- c(
    replicate(50, RandomTree(12, root = TRUE), simplify = FALSE),
    replicate(50, PectinateTree(12), simplify = FALSE)
  )
  class(trees) <- "multiPhylo"
  target <- sort(TipLabels(trees[[1]]))

  batch <- RenumberTips(trees, target)
  per_tree <- structure(
    lapply(trees, RenumberTips.phylo, target),
    class = "multiPhylo"
  )

  for (i in seq_along(batch)) {
    expect_equal(batch[[i]][["edge"]], per_tree[[i]][["edge"]],
                 info = paste("tree", i))
    expect_equal(batch[[i]][["tip.label"]], per_tree[[i]][["tip.label"]],
                 info = paste("tree", i))
  }
})

test_that("postorder_order() places shuffled edges in a stable sequence", {
  # Sweep up the edges, taking each edge once all edges below it are taken
  Reference <- function(edge) {
    missing <- tabulate(edge[, 1], max(edge))
    waiting <- rev(seq_len(dim(edge)[[1]]))
    ret <- integer(0)
    while (length(waiting)) {
      still <- integer(0)
      for (i in waiting) {
        if (missing[[edge[i, 2]]]) {
          still <- c(still, i)
        } else {
          ret <- c(ret, i)
          missing[[edge[i, 1]]] <- missing[[edge[i, 1]]] - 1
        }
      }
      waiting <- still
    }
    ret
  }
  set.seed(0)
  # 1100 leaves have enough edges to exceed the fixed-size buffer
  for (tree in list(SingleTaxonTree("t1"), StarTree(5), PectinateTree(3),
                    PectinateTree(30), BalancedTree(30),
                    CollapseNode(BalancedTree(30), 33:36),
                    BalancedTree(1100))) {
    edge <- tree[["edge"]]
    edge <- edge[sample.int(dim(edge)[[1]]), , drop = FALSE]
    expect_equal(postorder_order(edge), Reference(edge))
  }
})

test_that("postorder_order() works", {
  edg7 <- BalancedTree(7)$edge
  expect_postorder(edg7[postorder_order(edg7), ])
  
  test2 <- edg7[c(1:4, 9, 8, 12, 11, 10, 7:5), ]
  expect_postorder(test2[postorder_order(test2), ])
  
  nastyEdge <- structure(c(9, 12, 10, 13, 11, 10, 11, 13, 10, 13, 12, 9,
                           5, 10,  1,  2,  3, 13,  9,  4, 11,  7,  8, 6),
                         dim = c(12, 2))
  expect_postorder(nastyEdge[postorder_order(nastyEdge), ])
  
  poly <- ape::read.tree(text = "((a, b, c), (d, (e, f)));")$edge
  expect_postorder(poly[postorder_order(poly), ])
  
  star <- ape::read.tree(text = "(a, b, c, d, e, f);")$edge
  expect_postorder(star[postorder_order(star), ])
  
  expect_error(PostorderOrder(1:5), "edge matrix of a `phylo` obj")
  expect_error(PostorderOrder(matrix(1, 3, 3)), "edge matrix of a `phylo` obj")
  expect_equal(PostorderOrder(BalancedTree(4)),
               rev(seq_len(nrow(BalancedTree(4)$edge))))
  expect_equal(PostorderOrder(Postorder(BalancedTree(4))),
               seq_len(nrow(BalancedTree(4)$edge)))
  expect_postorder(nastyEdge[PostorderOrder(nastyEdge), ])
  expect_postorder(nastyEdge[PostorderOrder(nasty), ])
  
})

test_that("Reorder methods work correctly", {
  bal7 <- BalancedTree(7)
  bal7$edge.length <- 1:12 * 10
  attr(bal7, "order") <- NULL
  pec7 <- PectinateTree(7)
  list7 <- list(bal7, pec7)
  stt <- SingleTaxonTree(1)
  bad <- bal7
  bad$Nnode <- 100
  attr(bad, "order") <- NULL
  mp7 <- structure(list7, class = "multiPhylo")
  
  Test <- function(Method, ..., testEdges = TRUE) {
    expect_identical(Method(bal7, ...), Method(list7, ...)[[1]])
    expect_identical(Method(pec7, ...), Method(mp7, ...)[[2]])
    expect_true(all.equal(Method(stt), stt))
    expect_identical(Method(bal7), Method(Method(bal7)))
    expect_equal(Method(bal7),
                 Method(Preorder(Postorder(Cladewise(Pruningwise(bal7))))))
    if (testEdges) expect_equal(Method(bal7)$edge, Method(bal7$edge))
    expect_error(Method(10))
    expect_error(Method(1:2))
    expect_error(Method(matrix("one")))
    expect_null(Method(NULL))
  }
  
  Test(ApePostorder, testEdges = FALSE)
  expect_error(ApePostorder(bad))

  Test(Postorder, testEdges = FALSE) # Different order if edge lengths present
  expect_postorder(Postorder(nastyEdge))

  Test(Cladewise)
  expect_error(Cladewise(bad))

  Test(Preorder)
  
  Test(TntOrder, testEdges = FALSE)

  Test(Pruningwise, testEdges = FALSE)
  expect_error(Pruningwise(bad))

})

test_that("Preorder() gives identical output", {
  tree1 <- BalancedTree(1:9)
  numbers <- c("One", "Two", "Three", "Four", "Five", "Six",
               "Seven", "Eight", "Nine")
  tree2 <- BalancedTree(numbers[1:9])
  # Force pre-order with NEW tip labels
  tree2 <- Preorder(Postorder(RenumberTips(tree2, sort(numbers))))
  tree2$tip.label <- as.character(match(sort(numbers), numbers))
  expect_true(all.equal(tree1, tree2))
  expect_false(identical(tree1, tree2))
  
  # Now preorder after renumbering.
  # Renumbering should drop the previous preorder attribute.
  pre2 <- Preorder(RenumberTips(tree2, as.character(1:9)))
  expect_equal(tree1, pre2)
  expect_identical(tree1, pre2)
})


test_that("Reorder methods retain edge weights", {
  bal7 <- BalancedTree(7)
  bal7$edge.length <- 1:12 * 10
  attr(bal7, "order") <- NULL
  expect_equal(Preorder(bal7)[["edge.length"]],
               bal7$edge.)
  expect_equal(Preorder(Cladewise(bal7))[["edge.length"]],
               bal7$edge.)
  expect_equal(Preorder(Postorder(bal7))[["edge.length"]],
               bal7$edge.)
})

test_that("Reorder methods retain node labels", {
  bal7 <- BalancedTree(7)
  startLabels <- paste("Node", 8:13)
  bal7[["node.label"]] <- startLabels
  attr(bal7, "order") <- NULL
  if (interactive()) {
    plot(bal7, show.node.label = TRUE, xpd = NA)
  }
  expect_equal(Preorder(bal7)[["node.label"]], startLabels)
  expect_equal(Cladewise(bal7)[["node.label"]], startLabels)
  expect_equal(Preorder(Cladewise(bal7))[["node.label"]], startLabels)
  expect_equal(Postorder(bal7)[["node.label"]], startLabels)
  expect_equal(Preorder(Postorder(bal7))[["node.label"]], startLabels)
})

test_that("Reorder methods move node labels with their nodes", {
  # Label each node by its clade, then check labels after renumbering
  .CladeLabels <- function(tr) {
    parts <- ape::prop.part(tr)
    vapply(parts, function(x) paste(sort(attr(parts, "labels")[x]),
                                    collapse = " "), "")
  }
  set.seed(161)
  tree <- RandomTree(12, root = TRUE)
  # Number internal nodes in an order other than preorder
  nTip <- NTip(tree)
  nodeOrder <- c(seq_len(nTip + 1), nTip + 1 + sample(tree[["Nnode"]] - 1))
  tree[["edge"]][] <- nodeOrder[tree[["edge"]]]
  attr(tree, "order") <- NULL
  tree[["node.label"]] <- .CladeLabels(tree)
  noLengths <- tree
  noLengths[["edge.length"]] <- NULL
  
  for (tr in list(tree, noLengths)) {
    for (Method in list(Preorder, Postorder, TntOrder, Cladewise,
                        ApePostorder, Pruningwise)) {
      reordered <- Method(tr)
      expect_equal(reordered[["node.label"]], .CladeLabels(reordered))
    }
  }
})

test_that("Malformed trees don't cause crashes", {
  treeDoubleNode <- read.tree(text = "((((((1,2)),3),4),5),6);")
  treePolytomy   <- read.tree(text = "((((1,2,3),4),5),6);")
  treeDoublyPoly <- read.tree(text = "(((((1,2,3)),4),5),6);")
  nasty <- structure(list(edge = structure(
    c(9, 12, 10, 13, 11, 10, 11, 13, 10, 13, 12, 9,
      5, 10,  1,  2,  3, 13,  9,  4, 11,  7,  8, 6),
    dim = c(12, 2)),
    Nnode = 5L,
    tip.label = letters[1:8]),
    class = "phylo") # Danger: Do not plot!

  reordered <- Preorder(treeDoubleNode)$edge
  expect_equal(11L, dim(reordered)[1])
  expect_equal(5L, sum(tabulate(reordered[, 1]) == 2L))

  postordered <- Postorder(treeDoubleNode)$edge
  expect_equal(11L, dim(postordered)[1])
  expect_equal(5L, sum(tabulate(postordered[, 1]) == 2L))


  reordered <- Preorder(treePolytomy)$edge
  expect_equal(9L, dim(reordered)[1])
  expect_equal(c(2L, 2L, 2L, 3L), as.integer(table(reordered[, 1])))

  reordered <- Postorder(treePolytomy)$edge
  expect_equal(9L, dim(reordered)[1])
  expect_equal(c(2L, 2L, 2L, 3L), as.integer(table(reordered[, 1])))


  reordered <- Preorder(treeDoublyPoly)$edge
  expect_equal(10L, dim(reordered)[1])
  expect_equal(c(2L, 2L, 2L, 1L, 3L), as.integer(table(reordered[, 1])))

  reordered <- Postorder(treeDoublyPoly)$edge
  expect_equal(10L, dim(reordered)[1])
  expect_equal(c(2L, 2L, 2L, 1L, 3L), as.integer(table(reordered[, 1])))

  #C <- 0
  #plot(Preorder(nasty)); nodelabels(c(12, 10, 13, 11, 9) - C); tiplabels(1:8 - C)
  #edgelabels(c(2, 3, 6, 4, 8, 10, 9, 5, 7, 1, 12, 11) - C)
  reordered <- Preorder(nasty)$edge
  expect_equal(12L, dim(reordered)[1])
  # Nodes renumbered
  expect_equal(c(2L, 3L, 3L, 2L, 2L), tabulate(reordered[, 1])[9:13])

  reordered <- Postorder(nasty)$edge
  expect_equal(12L, dim(reordered)[1])
  expect_postorder(reordered)
})

test_that("Trees that claim to be in order are checked", {
  Ordered <- function(edge, order) {
    structure(list(edge = edge, Nnode = 3L, tip.label = letters[1:4]),
              class = "phylo", order = order)
  }
  Reorder <- list(preorder = list(Preorder, Cladewise, UnrootTree),
                  cladewise = list(Cladewise),
                  postorder = list(Postorder, ApePostorder),
                  pruningwise = list(Pruningwise))
  parent <- c(5, 6, 6, 5, 7, 7)
  broken <- list(
    "too many parents" = cbind(parent, c(6, 1, 2, 5, 3, 4)), # self-loop at root
    "too many parents" = cbind(parent, c(6, 1, 2, 7, 3, 3)),
    "form a cycle" = cbind(c(5, 6, 7, 5, 7, 6), c(1, 7, 6, 2, 3, 4)),
    "must be numbered" = cbind(parent, c(6, 1, 2, 7, 3, 8)),
    "must be numbered" = cbind(parent, c(6, 1, 2, 7, 3, 0)),
    "must be numbered" = cbind(parent, c(6, 1, 2, 7, 3, NA)),
    "must be numbered" = cbind(c(5, 6, 6, 9, 7, 7), c(6, 1, 2, 7, 3, 4)),
    "`nTip`" = cbind(c(5, 6, 6, 5, 1, 1), c(6, 1, 2, 7, 3, 4))
  )
  for (i in seq_along(broken)) {
    edge <- unname(broken[[i]])
    storage.mode(edge) <- "integer"
    for (order in names(Reorder)) for (Fn in Reorder[[order]]) {
      expect_error(Fn(Ordered(edge, order)), names(broken)[[i]],
                   info = paste(i, order))
    }
  }
  expect_error(check_edges(matrix(1:3, 1)), "two columns")
  expect_silent(check_edges(matrix(0L, 0, 2)))
})

test_that("Valid trees in the requested order are returned unchanged", {
  # Nodes need not be numbered below their descendants
  edge <- cbind(c(5L, 7L, 7L, 6L, 6L, 5L), c(7L, 1L, 6L, 2L, 3L, 4L))
  for (order in c("cladewise", "postorder", "pruningwise")) {
    tree <- structure(list(edge = edge, Nnode = 3L, tip.label = letters[1:4]),
                      class = "phylo", order = order)
    Fn <- switch(order, cladewise = Cladewise, postorder = Postorder,
                 pruningwise = Pruningwise)
    expect_identical(Fn(tree), tree)
  }
  for (tree in list(SingleTaxonTree("a"), StarTree(3), BalancedTree(9))) {
    expect_identical(Preorder(Preorder(tree)), Preorder(tree))
    expect_identical(Postorder(Postorder(tree)), Postorder(tree))
  }
})

test_that("Trees whose root has a single child can be reordered", {
  for (text in c("((a,b));", "((a,b,c));", "(((a,b),c,d));", "((((a,b),c,d)));",
                 "((((((a,b),c),d),e),f,g));", "(((a,b),(c,(d,e),f)));",
                 "((a,(b,c),(d)));", "((((a))),b,(c,d,e));")) {
    tree <- ape::read.tree(text = text)
    tree[["edge.length"]] <- seq_len(dim(tree[["edge"]])[[1]])
    preordered <- Preorder(tree)
    for (input in list(tree, preordered, Postorder(tree),
                       `attr<-`(tree, "order", NULL))) {
      for (Reorder in list(Cladewise, ApePostorder, Pruningwise)) {
        reordered <- Reorder(input)
        # The same edges, with the same lengths
        Edges <- function(x) {
          sort(paste(x[["edge"]][, 1], x[["edge"]][, 2], x[["edge.length"]]))
        }
        expect_equal(Edges(reordered), Edges(input), info = text)
        expect_equal(Preorder(`attr<-`(reordered, "order", NULL)), preordered,
                     info = text)
      }
      # Each node's descendants are listed before it, and its edges together
      edge <- Pruningwise(input)[["edge"]]
      below <- match(edge[, 2], edge[, 1])
      expect_true(all(is.na(below) | below < seq_along(below)), info = text)
      expect_equal(anyDuplicated(rle(edge[, 1])[["values"]]), 0, info = text)
    }
  }
})

test_that("Labels of nodes with a single child are not repeated", {
  Labels <- function(tree) tree[["node.label"]]
  Read <- function(text) ape::read.tree(text = text)
  
  expect_equal(Labels(Preorder(Read("(((a,b)x,c)y)z;"))), c("z", "y", "x"))
  expect_equal(Labels(Preorder(Read("((((a,b)w)x,c)y)z;"))),
               c("z", "y", "x", "w"))
  # Chains that lead to a leaf
  expect_equal(Labels(Preorder(Read("(((c)C1)C2,(a,b)ab)r;"))),
               c("r", "C2", "C1", "ab"))
  oneLeaf <- structure(list(edge = cbind(4:2, c(1L, 4:3)), Nnode = 3L,
                            tip.label = "a", node.label = c("A3", "A2", "A1")),
                       class = "phylo")
  expect_equal(Labels(Preorder(oneLeaf)), c("A3", "A2", "A1"))
  
  for (text in c("(((a,b)x,c)y)z;", "((((a,b)w)x,c)y)z;",
                 "((((a)A1)A2,b)ab,((c,d)cd)CD,e)r;", "((a,b)ab,(c,d)cd)r;")) {
    tree <- Read(text)
    preordered <- Preorder(tree)
    nEdge <- dim(tree[["edge"]])[[1]]
    shuffled <- tree
    shuffled[["edge"]] <- tree[["edge"]][nEdge:1, ]
    attr(shuffled, "order") <- NULL
    expect_equal(Preorder(shuffled), preordered, info = text)
    expect_equal(sort(Labels(preordered)), sort(Labels(tree)), info = text)
    
    # Postorder() numbers nodes as Preorder() does
    for (input in list(tree, preordered, shuffled)) {
      expect_equal(Labels(Postorder(input)), Labels(preordered), info = text)
      expect_equal(ape::write.tree(Preorder(Postorder(input))),
                   ape::write.tree(preordered), info = text)
    }
  }
  
  # More nodes in the new tree than the old
  expect_equal(node_label_order(cbind(c(3:5, 5L), c(4:5, 1:2)),
                                cbind(c(3L, 4L, 4L), c(4L, 1L, 2L)), 2),
               c(1, 2, NA))
})

test_that("is_preorder() recognizes preorder", {
  Shuffle <- function(edge) {
    edge <- edge[sample.int(dim(edge)[[1]]), , drop = FALSE]
    nodes <- sort(unique(edge[, 1]))[-1]
    swap <- seq_len(max(edge))
    swap[nodes] <- nodes[sample.int(length(nodes))]
    matrix(swap[edge], ncol = 2)
  }
  
  set.seed(1)
  for (nTip in c(2:6, 12, 40)) for (i in 1:5) {
    tree <- RandomTree(nTip, root = i %% 2 == 0)
    edge <- RenumberTree(tree[["edge"]][, 1], tree[["edge"]][, 2])
    expect_true(is_preorder(edge))
    shuffled <- Shuffle(edge)
    expect_equal(is_preorder(shuffled), identical(shuffled, edge))
    # Changing one entry usually means that edges do not describe a tree
    for (j in seq_along(edge)) {
      broken <- edge
      broken[[j]] <- sample(c(-1L, 0L, NA, seq_len(max(edge) + 1L)), 1)
      # If `broken` is not a tree, RenumberTree() gives an error
      expected <- tryCatch(RenumberTree(broken[, 1], broken[, 2]),
                           error = function(e) NULL)
      expect_equal(is_preorder(broken), identical(broken, expected))
    }
  }
  
  # Siblings out of sequence
  expect_false(is_preorder(cbind(c(4L, 5L, 5L, 4L), c(5L, 2L, 3L, 1L))))
  expect_false(is_preorder(cbind(c(4L, 4L, 4L), c(1L, 3L, 2L))))
  # Returning to a clade after leaving it
  expect_false(is_preorder(cbind(c(5L, 6L, 5L, 6L, 5L), c(6L, 1L, 2L, 3L, 4L))))
  # Nodes with no children
  expect_false(is_preorder(cbind(c(3L, 3L, 3L), c(1L, 4L, 2L))))
  expect_false(is_preorder(cbind(c(3L, 3L, 3L), c(1L, 2L, 4L))))
  # Nodes with one child
  expect_true(is_preorder(cbind(c(3L, 4L, 4L), c(4L, 1L, 2L))))
  expect_true(is_preorder(cbind(2L, 1L)))
  # No edges
  expect_true(is_preorder(matrix(0L, 0, 2)))
  expect_error(is_preorder(matrix(1:3, 1)), "two columns")
})

test_that("Preorder() numbers modified trees consistently", {
  Unmarked <- function(tree) {
    attr(tree, "order") <- NULL
    tree
  }
  ExpectStandard <- function(tree) {
    reordered <- Preorder(tree)
    expect_true(is_preorder(reordered[["edge"]]))
    expect_equal(reordered, Preorder(Unmarked(tree)))
    expect_identical(Preorder(reordered), reordered)
  }
  
  # Collapsing node 7 places leaves 1 and 4 alongside leaf 2 and its sister
  tree <- Preorder(ape::read.tree(text = "((a:1, d:2)x:3, (b:4, c:5)y:6)z;"))
  tree <- RenumberTips(tree, letters[1:4])
  tree <- CollapseNode(Preorder(tree), 6)
  expect_false(is_preorder(tree[["edge"]]))
  ordered <- Preorder(tree)
  expect_equal(ordered[["edge"]],
               cbind(c(5, 5, 6, 6, 5), c(1, 6, 2, 3, 4)))
  expect_equal(ordered[["edge.length"]], c(4, 6, 4, 5, 5))
  expect_equal(ordered[["node.label"]], c("z", "y"))
  expect_equal(TopologyOnly(tree)[["edge"]], ordered[["edge"]])
  expect_null(Preorder(tree, topologyOnly = TRUE)[["edge.length"]])
  
  set.seed(1)
  for (nTip in c(5, 8, 20)) for (i in 1:10) {
    tree <- RandomTree(nTip, root = TRUE)
    nEdge <- dim(tree[["edge"]])[[1]]
    tree[["edge.length"]] <- as.numeric(seq_len(nEdge))
    tree[["node.label"]] <- paste0("n", seq_len(tree[["Nnode"]]))
    ExpectStandard(CollapseNode(tree, nTip + 3))
    ExpectStandard(UnrootTree(tree))
    ExpectStandard(DropTip(tree, 1))
    ExpectStandard(KeepTip(tree, 2:4))
    ExpectStandard(KeepTipPreorder(tree, seq_len(nTip) > 1))
    ExpectStandard(Subtree(tree, nTip + 2))
    ExpectStandard(AddTip(tree, 1))
  }
  ExpectStandard(YuleTree(12))
  ExpectStandard(RandomTree(12, root = TRUE, nodes = 6))
})
