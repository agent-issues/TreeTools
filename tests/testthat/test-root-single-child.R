# Trees whose root has a single child, or that have very few leaves

expect_valid_tree <- function(tree, info = NULL) {
  edge <- tree[["edge"]]
  nTip <- length(tree[["tip.label"]])
  nVert <- nTip + tree[["Nnode"]]
  expect_equal(dim(edge), c(nVert - 1L, 2L), info = info)
  # Every vertex but the root has one parent
  expect_equal(sort(edge[, 2]), seq_len(nVert)[-(nTip + 1L)], info = info)
  # Every node is a parent, and no leaf is
  expect_setequal(edge[, 1], nTip + seq_len(tree[["Nnode"]]))
  # In preorder, each path leads to the root
  isNode <- edge[, 2] > nTip
  expect_true(all(edge[isNode, 1] < edge[isNode, 2]), info = info)
  if (!is.null(tree[["edge.length"]])) {
    expect_equal(length(tree[["edge.length"]]), nVert - 1L, info = info)
  }
}

stemmed <- c("((a:1,b:2):5);",
             "((a:1,b:2,c:3):5);",
             "(((a:1,b:2):7,c:3):5);",
             "(((a:1,b:2,c:3):7):5);",
             "(((a:1,b:2):7,(c:1,d:4):2,e:3):5);",
             "((((e:1,b:2):7,(d:1,c:4):2):3):5);")
trimmed <- c("(a:1,b:2);",
             "(a:1,b:2,c:3);",
             "((a:1,b:2):7,c:3);",
             "(a:1,b:2,c:3);",
             "((a:1,b:2):7,(c:1,d:4):2,e:3);",
             "((e:1,b:2):7,(d:1,c:4):2);")

test_that("RootTree() supports roots with a single child", {
  for (i in seq_along(stemmed)) {
    tree <- ape::read.tree(text = stemmed[[i]])
    trim <- ape::read.tree(text = trimmed[[i]])
    labels <- TipLabels(tree)
    outgroups <- c(as.list(labels),
                   combn(labels, 2, simplify = FALSE))
    for (outgroup in outgroups) {
      info <- paste(stemmed[[i]], toString(outgroup))
      rooted <- RootTree(tree, outgroup)
      expect_valid_tree(rooted, info)
      expect_equal(rooted, RootTree(Preorder(trim), outgroup), info = info)
      expect_equal(RootTree(Preorder(tree), outgroup), rooted, info = info)
      
      # Without edge lengths
      noLength <- tree
      noLength[["edge.length"]] <- NULL
      expect_equal(RootTree(noLength, outgroup)[["edge"]], rooted[["edge"]],
                   info = info)
    }
  }
})

test_that("RootTree.matrix() supports roots with a single child", {
  edge <- ape::read.tree(text = "((((a,b),(c,d)),(e,f)));")[["edge"]]
  trim <- ape::read.tree(text = "(((a,b),(c,d)),(e,f));")[["edge"]]
  for (outgroup in list(1, 5, 1:2, 3:4, 5:6, 1:4, c(1, 3), c(1, 5), 7 + 3)) {
    trimOut <- if (length(outgroup) == 1 && outgroup > 6) outgroup - 1 else {
      outgroup
    }
    expect_equal(RootTree(edge, outgroup), RootTree(trim, trimOut),
                 info = toString(outgroup))
  }
})

test_that("RootOnNode() supports roots with a single child", {
  for (i in seq_along(stemmed)) {
    tree <- Preorder(ape::read.tree(text = stemmed[[i]]))
    trim <- Preorder(ape::read.tree(text = trimmed[[i]]))
    nTip <- NTip(tree)
    stem <- tree[["Nnode"]] - trim[["Nnode"]]
    
    # Edges listed, and nodes numbered, unconventionally
    shuffled <- tree
    nNode <- tree[["Nnode"]]
    renumber <- c(seq_len(nTip + 1L), nTip + rev(seq_len(nNode)[-1]))
    shuffled[["edge"]][] <- renumber[tree[["edge"]]]
    nEdge <- dim(tree[["edge"]])[[1]]
    shuffled[["edge"]] <- shuffled[["edge"]][nEdge:1, ]
    shuffled[["edge.length"]] <- rev(tree[["edge.length"]])
    attr(shuffled, "order") <- NULL
    
    for (node in seq_len(nTip + nNode)) for (resolve in c(FALSE, TRUE)) {
      info <- paste(stemmed[[i]], node, resolve)
      trimNode <- if (node <= nTip) node else max(nTip + 1L, node - stem)
      rooted <- RootOnNode(tree, node, resolve)
      expect_valid_tree(rooted, info)
      expect_equal(rooted, RootOnNode(trim, trimNode, resolve), info = info)
      if (trimNode != nTip + 1L || !resolve) {
        # Resolving a polytomous root in place depends on node numbering
        expect_equal(RootOnNode(shuffled, renumber[[node]], resolve), rooted,
                     info = info)
      }
    }
  }
})

test_that("root_on_node() supports roots with a single child", {
  tree <- Preorder(ape::read.tree(text = "((((a:1,b:2):7,c:4,d:2):3):5);"))
  trim <- Preorder(ape::read.tree(text = "((a:1,b:2):7,c:4,d:2);"))
  # Nodes: 5, 6 removed; 7 becomes the root; 8 = (a, b)
  expect_equal(root_on_node(tree, 8), root_on_node(trim, 6))
  expect_equal(root_on_node(tree, 7), trim)
  expect_equal(root_on_node(tree, 6), trim)
  expect_equal(root_on_node(tree, 5), tree)
  tree[["edge.length"]] <- trim[["edge.length"]] <- NULL
  expect_equal(root_on_node(tree, 8), root_on_node(trim, 6))
  expect_equal(root_on_node(tree, 3), root_on_node(trim, 3))
})

test_that("Trees with two leaves keep both", {
  tree <- Preorder(ape::read.tree(text = "(a:1,b:2);"))
  for (node in 1:3) {
    expect_equal(RootOnNode(tree, node), tree)
    expect_equal(RootOnNode(tree, node, resolveRoot = TRUE), tree)
  }
  expect_equal(RootTree(tree, "b"), tree)
})

test_that("Trees with one leaf are returned", {
  single <- SingleTaxonTree("a")
  double <- single
  double[["edge"]] <- cbind(2:3, c(3L, 1L))
  double[["Nnode"]] <- 2L
  for (tree in list(single, double)) {
    tree[["edge.length"]] <- seq_len(tree[["Nnode"]])
    tree <- Preorder(tree)
    for (node in 1:2) for (resolve in c(FALSE, TRUE)) {
      expect_equal(RootOnNode(tree, node, resolve), tree)
    }
    expect_equal(RootTree(tree, 1), tree)
    expect_equal(RootTree(tree, c(1, 1)), tree)
    expect_equal(RootTree(tree[["edge"]], c(1, 1)), tree[["edge"]])
  }
})

test_that("RootOnNode() doesn't disguise edges that don't form a tree", {
  tree <- structure(list(
    edge = cbind(c(4L, 5L, 5L, 20L), c(5L, 1L, 2L, 3L)),
    Nnode = 2L, tip.label = letters[1:3]
  ), class = "phylo")
  expect_error(RootOnNode(tree, 1), "Invalid tree")
  tree[["edge"]] <- cbind(c(4L, 5L, 5L, 6L), c(5L, 6L, 1L, 5L))
  expect_error(RootOnNode(tree, 1), "Invalid tree")
})

test_that("RootTree() gives edge matrices the same root as trees", {
  for (text in c("((a,b),(c,d),e);", "((a,b),c,d);", "(a,b,c,d);", "(a,b,c);",
                 "(((a,b),c),(d,e));", "((((a,b),c),d,e));", "(a,b);")) {
    tree <- Preorder(ape::read.tree(text = text))
    nTip <- NTip(tree)
    for (size in seq_len(nTip)) {
      for (outgroup in combn(nTip, size, simplify = FALSE)) {
        for (fallback in list(NULL, outgroup, rev(outgroup))) {
          expect_equal(RootTree(tree[["edge"]], outgroup, fallback),
                       RootTree(tree, outgroup, fallback)[["edge"]],
                       info = paste(text, toString(outgroup)))
        }
      }
    }
  }
})
