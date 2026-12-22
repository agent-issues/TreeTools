PathsBetweenLeaves <- function(tree) {
  # ape may misinterpret order = "preorder"
  attr(tree, "order") <- NULL
  paths <- ape::cophenetic.phylo(tree)
  labels <- sort(tree[["tip.label"]])
  paths[labels, labels]
}

expect_same_paths <- function(tree, rooted) {
  expect_equal(length(rooted[["edge.length"]]), dim(rooted[["edge"]])[[1]])
  expect_equal(sum(rooted[["edge.length"]]), sum(tree[["edge.length"]]))
  expect_equal(PathsBetweenLeaves(rooted), PathsBetweenLeaves(tree))
}

TestTrees <- function() {
  AddLengths <- function(tree) {
    # Powers of two: each combination of edges has a unique total
    tree[["edge.length"]] <- 2 ^ (seq_len(dim(tree[["edge"]])[[1]]) - 1)
    tree
  }
  balanced <- BalancedTree(7)
  trees <- lapply(list(
    balanced,
    PectinateTree(7),
    UnrootTree(balanced),
    UnrootTree(PectinateTree(7)),
    CollapseNode(balanced, 10),
    CollapseNode(balanced, c(10, 12)),
    UnrootTree(CollapseNode(balanced, 10)),
    StarTree(7),
    Postorder(balanced),
    BalancedTree(3)
  ), AddLengths)
  someZero <- trees[[1]]
  someZero[["edge.length"]][c(1, 4, 7)] <- 0
  allZero <- trees[[1]]
  allZero[["edge.length"]][] <- 0
  shuffled <- trees[[1]]
  shuffled[["edge"]] <- shuffled[["edge"]][c(12:7, 1:6), ]
  attr(shuffled, "order") <- NULL
  c(trees, list(someZero, allZero, shuffled))
}

test_that("Rooting adds together the edges either side of the old root", {
  tree <- ape::read.tree(text = "((a:1, b:2):4, (c:8, d:16):32);")
  rooted <- RootTree(tree, "a")
  expect_same_paths(tree, rooted)
  expect_equal(PathsBetweenLeaves(rooted)["b", "c"], 2 + 4 + 32 + 8)
  # The new root is at the outgroup's end of the edge
  expect_equal(rooted[["edge.length"]][rooted[["edge"]][, 2] == 1], 0)
})

test_that("Rooting doesn't change path lengths between leaves", {
  for (tree in TestTrees()) {
    nTip <- NTip(tree)
    nVert <- nTip + tree[["Nnode"]]
    expect_same_paths(tree, UnrootTree(tree))
    preordered <- Preorder(tree)
    for (node in seq_len(nVert)) {
      expect_same_paths(preordered, RootTree(preordered, node))
      expect_same_paths(preordered, root_on_node(preordered, node))
      expect_same_paths(tree, RootOnNode(tree, node))
      expect_same_paths(tree, RootOnNode(tree, node, resolveRoot = TRUE))
    }
    for (tip in seq_len(nTip)) {
      expect_same_paths(tree, RootTree(tree, tip))
      expect_same_paths(tree, root_on_node(tree, tip))
      expect_same_paths(tree, RootTree(tree, seq_len(tip)))
      if (tip > 1) {
        expect_same_paths(tree, RootTree(tree, c(tip, 1), fallback = 1))
      }
    }
  }
})

test_that("Edge lengths don't affect topology when rooting", {
  for (tree in TestTrees()) {
    bare <- tree
    bare[["edge.length"]] <- NULL
    for (node in seq_len(NTip(tree) + tree[["Nnode"]])) {
      for (Root in list(RootTree, RootOnNode,
                        function(...) RootOnNode(..., resolveRoot = TRUE))) {
        result <- Root(bare, node)
        expect_null(result[["edge.length"]])
        expect_equal(Root(tree, node)[["edge"]], result[["edge"]])
      }
    }
  }
})

test_that("RootOnNode() keeps the last leaf when it is a child of the root", {
  tree <- ape::read.tree(text = "((a:1, b:2):4, c:8);")
  unrooted <- RootOnNode(tree, 3)
  expect_same_paths(tree, unrooted)
  expect_equal(unrooted[["edge"]], cbind(4L, 1:3))
})
