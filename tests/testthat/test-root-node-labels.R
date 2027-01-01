# Rooting keeps each node label with the split that it marks

Rooted <- function(text) Preorder(ape::read.tree(text = text))

# Splits marked by each label, as the side of the split without the first leaf
LabelledSplits <- function(tree) {
  nTip <- NTip(tree)
  leaves <- sort(tree[["tip.label"]])
  labels <- tree[["node.label"]]
  expect_equal(length(labels), tree[["Nnode"]])
  parentOf <- integer(nTip + tree[["Nnode"]])
  parentOf[tree[["edge"]][, 2]] <- tree[["edge"]][, 1]
  below <- rep(list(character(0)), length(parentOf))
  for (tip in seq_len(nTip)) {
    v <- tip
    while (v != nTip + 1L) {
      v <- parentOf[[v]]
      below[[v]] <- c(below[[v]], tree[["tip.label"]][[tip]])
    }
  }
  splits <- vapply(below[-seq_len(nTip)], function(clade) {
    if (leaves[[1]] %in% clade) clade <- setdiff(leaves, clade)
    paste(sort(clade), collapse = " ")
  }, character(1))
  names(splits) <- labels
  splits[nzchar(labels) & splits != ""]
}

test_that("RootTree() moves support values with splits", {
  tree <- Rooted("((((a,b)90,c)60,d)75,(e,f)99);")
  rooted <- RootTree(tree, c("a", "b"))
  expect_equal(rooted, Rooted("((a,b)90,(c,(d,(e,f)99)60));"),
               ignore_attr = TRUE)
  # Labels of unrooted trees
  expect_equal(UnrootTree(tree)[["node.label"]], c("", "60", "90", "99"))
  expect_equal(RootTree(UnrootTree(tree), c("a", "b"))[["node.label"]],
               rooted[["node.label"]])
})

test_that("Labels mark the same splits wherever a tree is rooted", {
  text <- c("(((a,b)ab,(c,d)cd)abcd,((e,f)ef,(g,h)gh)efgh)root;",
            "((a,b)ab,(c,d)cd,((e,f)ef,(g,h)gh)efgh)root;",
            "((((a,b)ab,c)abc,d,e)abcde,(f,g)fg,h)root;",
            "((((a,b)ab,c)abc,d)abcd,e)root;")
  for (tree in lapply(text, Rooted)) {
    before <- LabelledSplits(tree)
    leaves <- tree[["tip.label"]]
    Check <- function(rooted, info) {
      after <- LabelledSplits(rooted)
      expect_equal(unname(after), unname(before[names(after)]), info = info)
      expect_false(anyDuplicated(names(after)) > 0, info = info)
      # Each split that had a label, and is still in the tree, retains one
      unlabelled <- rooted
      unlabelled[["node.label"]] <- rep("x", rooted[["Nnode"]])
      expect_true(all(intersect(before, LabelledSplits(unlabelled)) %in% after),
                  info = info)
      expect_equal(rooted[["node.label"]][[1]], "root", info = info)
    }
    for (input in list(tree, Postorder(tree), Cladewise(tree))) {
      for (leaf in leaves) {
        Check(RootTree(input, leaf), leaf)
        Check(root_on_node(input, match(leaf, leaves)), leaf)
      }
      for (pair in combn(leaves, 2, simplify = FALSE)) {
        Check(RootTree(input, pair), toString(pair))
      }
      Check(UnrootTree(input), "unroot")
    }
    for (node in seq_len(NTip(tree) + tree[["Nnode"]])) {
      Check(RootOnNode(tree, node), node)
      Check(RootOnNode(tree, node, TRUE), node)
      Check(root_on_node(tree, node), node)
      
      unlabelled <- tree
      unlabelled[["node.label"]] <- NULL
      expect_null(RootOnNode(unlabelled, node)[["node.label"]])
      expect_equal(RootOnNode(tree, node, TRUE)[["edge"]],
                   RootOnNode(unlabelled, node, TRUE)[["edge"]])
    }
  }
})

test_that("Either label at the root is used where one is missing", {
  expect_equal(UnrootTree(Rooted("((a,b)1,(c,d));"))[["node.label"]],
               c("", "1"))
  expect_equal(UnrootTree(Rooted("((a,b),(c,d)2);"))[["node.label"]],
               c("", "2"))
  expect_equal(RootTree(Rooted("(((a,b),c),(d,e)2);"), "a")[["node.label"]],
               c("", "", "", "2"))
  # The only node that marks `abc | de` now has a, b and c below it
  expect_equal(RootTree(Rooted("(((a,b),c),(d,e)2);"), "e")[["node.label"]],
               c("", "", "2", ""))
  expect_equal(RootTree(Rooted("(((a,b),c)1,(d,e)2);"), "e"
                        )[["node.label"]][[3]], "1")
})

test_that("Unusual node labels are supported", {
  # Numeric labels, and missing values
  tree <- Rooted("((((a,b),c),d),(e,f));")
  tree[["node.label"]] <- c(NA, 75, 60, 90, 99)
  expect_equal(RootTree(tree, c("a", "b"))[["node.label"]],
               c(NA, 90, NA, 60, 99))
  expect_equal(RootOnNode(tree, 9, TRUE)[["node.label"]],
               RootTree(tree, 1:3)[["node.label"]])
  expect_equal(UnrootTree(tree)[["node.label"]], c(NA, 60, 90, 99))
  
  # Too few labels
  tree[["node.label"]] <- c("", "75")
  expect_equal(length(RootTree(tree, "a")[["node.label"]]), 5)
  expect_equal(UnrootTree(tree)[["node.label"]], c("", "", "", "75"))
  tree[["node.label"]] <- c(NA, 75)
  expect_equal(UnrootTree(tree)[["node.label"]], c(NA, NA, NA, 75))
  
  # Factors
  tree[["node.label"]] <- factor(c("", "75", "60", "90", "99"))
  expect_equal(as.character(RootTree(tree, c("a", "b"))[["node.label"]]),
               c(NA, "90", NA, "60", "99"))
  expect_equal(as.character(UnrootTree(tree)[["node.label"]]),
               c("", "60", "90", "99"))
  
  # Nodes with one child
  tree <- Rooted("((((a,b)),c),(d));")
  tree[["node.label"]] <- c("r", "abc", "AB", "ab", "D")
  expect_setequal(RootTree(tree, "c")[["node.label"]],
                  c("ab", "AB", "", "D", "r"))
  
  # Root with one child
  tree <- Rooted("((((a,b),c),(d,e)));")
  tree[["node.label"]] <- c("root", "all", "abc", "ab", "de")
  expect_equal(RootTree(tree, "a")[["node.label"]], c("root", "", "ab", "de"))
  expect_equal(RootOnNode(tree, 1, TRUE)[["node.label"]],
               c("root", "", "ab", "de"))
  expect_equal(RootTree(tree, 1:2)[["node.label"]], c("root", "ab", "", "de"))
  expect_equal(RootTree(tree, 1:3)[["node.label"]], c("root", "abc", "ab", "de"))
  expect_equal(RootTree(tree, 1:5)[["node.label"]], c("root", "abc", "ab", "de"))
  
  # Lists
  tree <- Rooted("((((a,b)90,c)60,d)75,(e,f)99);")
  expect_equal(RootTree(c(tree, tree), 1)[[2]], RootTree(tree, 1))
  
  expect_error(split_label_order(cbind(3L, 1L), cbind(3L, 1L), 1, TRUE),
               "Invalid tree")
  expect_error(split_label_order(cbind(3L, 1L), cbind(3L, 1L), 2, TRUE),
               "`n_tip`")
  expect_error(split_label_order(cbind(3L, 1:2), cbind(3L, 1:2), 2, 1),
               "`labels` must be")
  # Node 5 has no children
  noChild <- cbind(c(4L, 4L, 4L, 4L), c(1:3, 5L))
  expect_error(split_label_order(noChild, noChild, 3, c("a", "b")),
               "Invalid tree")
})

test_that("Labels don't depend on the order of edges or numbering of nodes", {
  set.seed(1)
  for (nTip in c(5, 12, 40)) {
    tree <- CollapseNode(RandomTree(nTip, root = TRUE), nTip + 3)
    # CollapseNode() may retain this attribute when nodes are not in preorder
    attr(tree, "order") <- NULL
    tree <- Preorder(tree)
    nNode <- tree[["Nnode"]]
    tree[["node.label"]] <- paste0("n", seq_len(nNode))
    
    newNumber <- c(1L, 1L + sample(nNode - 1L))
    shuffled <- tree
    shuffled[["edge"]][] <- c(seq_len(nTip), nTip + newNumber)[tree[["edge"]]]
    shuffled[["edge"]] <- shuffled[["edge"]][sample(nrow(tree[["edge"]])), ]
    shuffled[["node.label"]][newNumber] <- tree[["node.label"]]
    attr(shuffled, "order") <- NULL
    
    for (tip in seq_len(nTip)) {
      rooted <- RootTree(tree, tip)
      expect_equal(RootTree(shuffled, tip), rooted)
      before <- LabelledSplits(tree)
      after <- LabelledSplits(rooted)
      expect_equal(unname(after), unname(before[names(after)]))
    }
    expect_equal(UnrootTree(shuffled), UnrootTree(tree))
  }
})
