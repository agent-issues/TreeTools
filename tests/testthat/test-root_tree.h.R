ApeRoot <- function(tree, root, rr = TRUE) ape::root(tree, root, resolve.root = rr)

test_that("Memory leak not encountered", {
  # Example from TreeDist::ClusterTable
  tree1 <- ape::read.tree(text = "(A, (B, (C, (D, E))));");
  tree2 <- ape::read.tree(text = "(A, (B, (D, (C, E))));");
  # as.ClusterTable(tree1) calls: result must be tree1 in preorder
  expect_equal(Preorder(tree1), root_on_node(tree1, 1))

  # Check for memory leaks...
  root_on_node(RenumberTips(Preorder(tree2), LETTERS[1:5]), 1)[]
  root_on_node(RenumberTips(StarTree(LETTERS[5:1]), LETTERS[1:5]), 1)[]

  expect_error(root_on_node(tree1, 0), "`outgroup` must be a positive integer")
  expect_error(root_on_node(tree1, 999), "`outgroup` exceeds number of nodes")
})

test_that("Big trees don't fail", {
  # 2^14 + 1 is too big for int16; result must be in preorder
  expect_equal(root_on_node(PectinateTree(2^14 + 1), 1),
               Preorder(PectinateTree(2^14 + 1)))
})

test_that("root_on_node() always returns preorder (#168)", {
  # Regression: root_on_node() must return PREORDER edges even on its fast path
  # (outgroup already a direct child of the root).  It previously returned the
  # input unchanged there, leaking non-preorder edges into ClusterTable and
  # causing dropped splits / segfaults in consensus_tree() (#168).
  # The earlier already-preorder fixtures don't exercise this: their edge matrix
  # equals Preorder()'s regardless, so they only catch the `order` attribute.
  # We need a tree that is genuinely non-preorder AND has leaf 1 at the root.
  base <- ape::read.tree(text = "(A, (B, (C, (D, E))));") # leaf 1 (A) at root
  nonpre <- base
  nonpre[["edge"]] <- base[["edge"]][c(5, 1, 8, 2, 6, 3, 7, 4), , drop = FALSE]
  attr(nonpre, "order") <- NULL

  # Sanity: input is genuinely non-preorder, but leaf 1 is still a root child
  expect_false(identical(nonpre[["edge"]], Preorder(nonpre)[["edge"]]))
  rootNode <- NTip(nonpre) + 1L
  expect_true(any(nonpre[["edge"]][, 1] == rootNode &
                    nonpre[["edge"]][, 2] == 1L))

  rooted <- root_on_node(nonpre, 1)
  # Fix: edges are reordered to preorder (would equal nonpre's edges pre-fix)
  expect_identical(rooted[["edge"]], Preorder(nonpre)[["edge"]])
  expect_equal(attr(rooted, "order"), "preorder")
  expect_equal(rooted, Preorder(nonpre))
})

test_that("Small trees are rootable", {
  ztt <- ZeroTaxonTree()
  expect_equal(root_on_node(ztt, 1), ztt)
  expect_equal(root_binary(ztt[["edge"]], 1), ztt$edge)
  expect_equal(root_on_node(ztt, 999), ztt)
  
  stt <- SingleTaxonTree()
  expect_equal(root_on_node(stt, 1), stt)
  expect_equal(root_on_node(stt, 2), root_on_node(stt, 1))
})

test_that("Binary trees are rootable", {
  Test <- function(tree, root) {
    expect_equal(Preorder(ApeRoot(tree, tree$tip.label[root]))$edge,
                 root_binary(tree$edge, root))
  }
  Test(BalancedTree(9), 3)
  Test(BalancedTree(9), 1)
  Test(PectinateTree(9), 1)
  Test(PectinateTree(9), 7)
  ed9 <- PectinateTree(9)$edge
  expect_equal(root_binary(ed9, 10), ed9)
  expect_equal(root_binary(ed9, 1), ed9)
  expect_error(root_binary(ed9, 9999), "exceeds number of nodes")
})

test_that("Polytomous trees are rootable", {
  Test <- function(tree, root) {
    expect_equal(Preorder(ApeRoot(tree, tree$tip.label[root])),
                 root_on_node(tree, root))
  }
  bt <- BalancedTree(9)
  pt <- PectinateTree(9)
  Test(CollapseNode(bt, 12), 1)
  Test(CollapseNode(bt, 12), 3)
  Test(CollapseNode(bt, 11), 1)
  Test(CollapseNode(pt, 11), 1)
  Test(CollapseNode(pt, c(11, 12)), 1)
  Test(CollapseNode(pt, c(11, 12)), 3)
  Test(CollapseNode(pt, c(11, 12)), 5)
  Test(CollapseNode(pt, c(11, 13, 15)), 5)
  Test(CollapseNode(pt, c(11:13, 15)), 9)
  Test(StarTree(8), 1)

  # Day 1985 examples
  t1 <- Preorder(ape::read.tree(
    text = "((10, 7), (6, (8, 11)), (12, (4, (2, 1))), 14, (5, 9, 13), 3);"))
  Test(t1, 1)
  t2 <- Preorder(ape::read.tree(
    text = "(((2, 4, 5, 7, 9, 10, 12, 13), (1, 14)), (6, (8, 11)), 3);"))
  Test(t2, 1)
})

test_that("Rooted trees report preorder accurately", {
  set.seed(1)
  nTips <- 8
  edge <- do.call(cbind,
                  RenumberEdges(.RandomParent(nTips),
                                seq_len(nTips + nTips - 2L)))
  
  expect_preorder <- function(x) {
    expect_equal(x, Preorder(`attr<-`(x, "order", "unknown")))
  }
  
  # Check that we are in preorder
  expect_preorder(edge)
  
  expect_preorder(root_binary(edge, 2))
  expect_preorder(root_binary(edge, 6))
  expect_error(root_binary(edge, 999), "exceeds number of nodes")
  
  tree <- structure(list(edge = edge,
                         Nnode = nTips - 1L,
                         tip.label = TipLabels(nTips)),
                    order = "preorder",
                    class = "phylo")
  
  rootNode <- nTips + 1L
  expect_preorder(root_on_node(tree, rootNode))
  deepNode <- 2 * nTips - 2
  expect_preorder(root_on_node(tree, deepNode))
  
  weighted <- tree
  weights <- seq_len(dim(edge)[[1]])
  weighted[["edge.length"]] <- weights
  expect_equal(sort(root_on_node(weighted, rootNode)[["edge.length"]]),
                    weighted[["edge.length"]])
  expect_preorder(root_on_node(weighted, rootNode))
  expect_preorder(root_on_node(weighted, deepNode))
})

# ape::unroot() (5.8-1 and earlier) treats trees in "preorder" as if they were in
# postorder, and returns edges that do not form a tree. This is its output for
# BalancedTree(9), hard-coded in case ape's behaviour changes: note the edge
# from node 10 to itself.
BrokenTree <- function(order = "preorder") {
  structure(list(
    edge = cbind(
      c(10, 11, 12, 13, 13, 12, 11, 14, 14, 10, 10, 15, 15, 10, 16),
      c(11, 12, 13,  1,  2,  3, 14,  4,  5, 10, 15,  6,  7, 16,  9)
    ),
    Nnode = 7L,
    tip.label = paste0("t", 1:9)
  ), class = "phylo", order = order)
}

test_that("Rooting fails cleanly if edges do not form a tree", {
  broken <- BrokenTree()
  storage.mode(broken[["edge"]]) <- "integer"
  weighted <- broken
  weighted[["edge.length"]] <- rep(1, 15)

  expect_error(RootTree(broken, 1), "Invalid tree")
  expect_error(RootTree(broken, c("t1", "t2")), "Invalid tree")
  expect_error(RootTree(broken[["edge"]], 1), "Invalid tree")
  expect_error(RootTree(weighted, 1), "Invalid tree")
  expect_error(root_on_node(broken, 1), "Invalid tree")
  expect_error(root_on_node(weighted, 1), "Invalid tree")
  expect_error(root_binary(broken[["edge"]], 1), "must describe a binary tree")
  expect_error(RootOnNode(broken, 12), "Invalid tree: no path")
})

test_that("Rooting fails cleanly if there is no path to the root", {
  # Each vertex has a single parent, but 7 -> 8 -> 7 is a cycle
  cyclic <- cbind(c(6L, 6L, 6L, 7L, 7L, 8L, 8L, 9L),
                  c(1L, 2L, 9L, 3L, 8L, 7L, 4L, 5L))
  expect_error(root_binary(cyclic, 3), "no path from `outgroup` to root")
  for (outgroup in c(1, 3, 9)) {
    # Leaf 1 can reach the root; leaf 3 cannot; 9 is an internal node
    expect_error(root_on_node(list(edge = cyclic, Nnode = 4L), outgroup),
                 "Invalid tree")
    expect_error(root_on_node(list(edge = cyclic, Nnode = 4L,
                                   edge.length = rep(1, 8)), outgroup),
                 "Invalid tree")
  }
  expect_error(root_on_node(list(edge = cyclic, Nnode = 4L,
                                 edge.length = 1), 1), "Length mismatch")
  expect_error(Preorder(cyclic), "not all edges are connected to the root")

  # `Nnode` misreports the position of the root node
  bal <- BalancedTree(9)
  bal[["Nnode"]] <- 3L
  expect_error(root_on_node(bal, 1), "no path from `outgroup` to root")
})

test_that("Vertices with invalid numbers are rejected", {
  Damage <- function(row, col, value) {
    edge <- BalancedTree(9)[["edge"]]
    edge[row, col] <- as.integer(value)
    edge
  }
  for (edge in list(Damage(4, 2, -5), Damage(4, 2, 0), Damage(4, 2, 60),
                    Damage(4, 1, 60), Damage(4, 1, -5), Damage(4, 1, NA))) {
    expect_error(Preorder(edge), "Invalid tree: vertices must be numbered")
    expect_error(RenumberTree(edge[, 1], edge[, 2], rep(1, 16)),
                 "Invalid tree: vertices must be numbered")
    expect_error(postorder_order(edge),
                 "Invalid tree: vertices must be numbered")
    expect_error(root_binary(edge, 1), "must describe a binary tree")
  }
  expect_error(Preorder(Damage(4, 2, 2)), "vertex 2 has more than one parent")
})

test_that("Postorder() fails cleanly if edges form a cycle", {
  broken <- BrokenTree(NULL)
  expect_error(Postorder(broken), "Invalid tree")
  storage.mode(broken[["edge"]]) <- "integer"
  expect_error(postorder_order(broken[["edge"]]), "edges form a cycle")
  expect_error(as.Splits(broken), "edges form a cycle")
})

test_that("Cladewise() and Pruningwise() reject edges that do not form a tree", {
  broken <- BrokenTree(NULL)
  expect_error(Cladewise(broken), "Invalid tree")
  expect_error(Cladewise(broken[["edge"]], 9), "Invalid tree")
  expect_error(ApePostorder(broken), "Invalid tree")
  expect_error(Pruningwise(broken), "Invalid tree")

  bal <- BalancedTree(9)[["edge"]]
  Reorder <- function(edge, nEdge = 16) {
    NeworderPhylo(9, edge[, 1], edge[, 2], nEdge, 1)
  }
  expect_error(Reorder(bal, 17), "`nEdge` must match")
  bal[4, 2] <- 60L
  expect_error(Reorder(bal), "vertices must be numbered")
  bal[4, 2] <- 2L
  expect_error(Reorder(bal), "vertex 2 has too many parents")
  
  # 12 -> 13 -> 12
  cyclic <- BalancedTree(9)[["edge"]]
  cyclic[cyclic[, 2] == 12, 2] <- 1L
  cyclic[4, 2] <- 12L
  expect_error(Reorder(cyclic), "edges form a cycle")
})

test_that("Rooting doesn't require edges to be in preorder", {
  set.seed(0)
  for (nTip in c(3, 5, 20)) {
    for (tree in list(BalancedTree(nTip), PectinateTree(nTip),
                      UnrootTree(BalancedTree(nTip)))) {
      tree <- Preorder(tree)
      tree[["edge.length"]] <- seq_len(dim(tree[["edge"]])[[1]])
      shuffle <- sample.int(dim(tree[["edge"]])[[1]])
      shuffled <- tree
      shuffled[["edge"]] <- tree[["edge"]][shuffle, ]
      shuffled[["edge.length"]] <- tree[["edge.length"]][shuffle]
      attr(shuffled, "order") <- NULL
      for (tip in seq_len(nTip)) {
        expect_equal(RootTree(shuffled, tip), RootTree(tree, tip))
      }
    }
  }

  # Root is not numbered nTip + 1
  renumbered <- BalancedTree(5)
  renumbered[["edge"]][] <- c(1:5, 7, 6, 8, 9)[renumbered[["edge"]]]
  attr(renumbered, "order") <- NULL
  expect_equal(root_on_node(renumbered, 3), root_on_node(BalancedTree(5), 3))
})

test_that("RootTree() rejects impossible outgroups", {
  bal <- BalancedTree(9)
  expect_error(RootTree(bal, c(1, 99)), "Outgroup tips must be numbered")
  expect_error(RootTree(bal, c(1, NA)), "Outgroup tips must be numbered")
  expect_error(outgroup_ancestor(matrix(0L, 0, 2), 1:2), "no edges")
  expect_error(outgroup_ancestor(cbind(10L, 99L), 1:2), "Invalid tree")
  # Leaves 1 and 2 are not connected
  expect_error(outgroup_ancestor(cbind(3:4, 1:2), 1:2), "Invalid tree")
})

test_that("Deep trees can be reordered", {
  # Recursive implementations overflow the C stack
  deep <- PectinateTree(2e5)
  attr(deep, "order") <- NULL
  expect_equal(Cladewise(deep)[["edge"]], deep[["edge"]])
  expect_equal(dim(ApePostorder(deep)[["edge"]]), dim(deep[["edge"]]))
})

test_that("Edge ordering functions check their input", {
  bal <- BalancedTree(9)
  edge <- bal[["edge"]]
  expect_equal(attr(Cladewise(bal), "order"), "cladewise")
  expect_equal(Cladewise(bal)[["edge"]], edge)
  expect_error(NeworderPhylo(9, edge[, 1], edge[, 2], 16, 3), "`whichwise`")
  expect_error(NeworderPhylo(0, edge[, 1], edge[, 2], 16, 1), "`nTip`")
  expect_error(NeworderPruningwise(9, 2, edge[, 1], edge[, 2], 16), "`nNode`")
  set.seed(1)
  unordered <- edge[sample.int(16), ]
  # Must either succeed or fail, but not loop forever
  result <- tryCatch(
    NeworderPruningwise(9, 8, unordered[, 1], unordered[, 2], 16),
    error = function(e) conditionMessage(e)
  )
  expect_true(identical(sort(result), 1:16) ||
                identical(result, "Edges must be in cladewise order"))
})
