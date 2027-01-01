#' Root or unroot a phylogenetic tree
#'
#' `RootTree()` roots a tree on the smallest clade containing the specified
#' tips;
#' `RootOnNode()` roots a tree on a specified internal node;
#' `UnrootTree()` collapses a root node, without the undefined behaviour
#' encountered when using \code{\link[ape:root]{ape::unroot}()} on trees in
#' preorder.
#'
#' @template tree(s)Param
#' @param outgroupTips Vector of type character, integer or logical, specifying
#' the names or indices of the tips to include in the outgroup.
#' If `outgroupTips` is a of type character, and a tree contains multiple tips
#' with a matching label, the first will be used.
#' @param fallback Vector corresponding to `outgroupTips` determining behaviour
#' when `outgroupTips` do not root a tree.
#'
#' Where the smallest clade that contains `outgroupTips` includes all taxa,
#' `RootTree()` will not change the topology of a tree.
#' If `fallback = NULL`, `RootTree()` will return `tree`.
#' Otherwise, taxa will be excluded from `outgroupTips` in the sequence
#' specified (`fallback[1]` first) by until the clade containing all outgroup
#' tips is smaller than `tree`.
#'
#' @return `RootTree()` returns a tree of class `phylo`, rooted on the smallest
#' clade that contains the specified tips, with edges and nodes numbered in
#' preorder.
#' If the tree has edge lengths, path lengths between leaves are unchanged:
#' the new root is placed at the outgroup end of the edge that leads to it.
#' If the root of `tree` has a single child, the root and the edge that leads
#' from it are removed before the tree is rooted.
#'
#' `RootTree()`, `RootOnNode()` and `UnrootTree()` keep each node label with the
#' split that it marks, as befits measures of split support.  Labels thus move
#' to a different node where the root has moved from one side of a split to the
#' other, so labels that name clades should be checked.
#' The label of the root stays at the root.
#' New nodes are unlabelled, as is one of the two nodes below a new root,
#' as both mark the same split. If both nodes below the original root
#' bear a label, but only one node now marks this split, then it retains
#' its own label.
#'
#' @examples
#' tree <- PectinateTree(8)
#' plot(tree)
#' ape::nodelabels()
#'
#' plot(RootTree(tree, c("t6", "t7")))
#'
#' plot(RootOnNode(tree, 12))
#' plot(RootOnNode(tree, 2))
#'
#' @seealso
#' - [`ape::root()`]
#'
#' @family tree manipulation
#'
#' @template MRS
#' @export
RootTree <- function(tree, outgroupTips, fallback = NULL) {
  UseMethod("RootTree")
}

.MatchTips <- function(tips, tipLabels) {
  if (is.character(tips)) {
    chosenTips <- match(tips, tipLabels)
    if (any(is.na(chosenTips))) {
      stop("Outgroup tips [",
           paste(tips[is.na(chosenTips)], collapse = ", "),
           "] not found in tree's tip labels.")
    }
    chosenTips
  } else if (is.logical(tips)) {
    which(tips)
  } else {
    tips
  }
}

# Number of nodes between the root and the first node with multiple children.
# `edge` must be in preorder: any such nodes thus correspond to its first edges.
# Assumes that a root with a single child has multiple leaves.
.RootStem <- function(edge) {
  parent <- edge[, 1]
  match(TRUE, tabulate(parent - parent[[1]] + 1L) > 1L) - 1L
}

# Remove the root of a tree, and the edge leading from it, until the root has
# multiple children. `tree` must be in preorder, with a root with one child.
.TrimRoot <- function(tree) {
  stem <- .RootStem(tree[["edge"]])
  edge <- tree[["edge"]][-seq_len(stem), , drop = FALSE]
  isNode <- edge > NTip(tree) + 1L
  edge[isNode] <- edge[isNode] - stem
  tree[["edge"]] <- edge
  tree[["Nnode"]] <- tree[["Nnode"]] - stem
  # Subsetting NULL returns NULL
  tree[["edge.length"]] <- tree[["edge.length"]][-seq_len(stem)]
  # Keep the label of the root
  tree[["node.label"]] <- tree[["node.label"]][-(1L + seq_len(stem))]
  tree
}

# Is each label something other than an empty string or NA?
.HasLabel <- function(labels) {
  !is.na(labels) & nzchar(as.character(labels))
}

# Labels for the nodes of `new`, produced by moving the root of `old`, such that
# each label marks the same split in each tree.
.SplitLabels <- function(new, old) {
  labels <- old[["node.label"]]
  oldEdge <- old[["edge"]]
  nTip <- dim(oldEdge)[[1]] + 1L - old[["Nnode"]]
  ret <- labels[split_label_order(
    new[["edge"]], oldEdge, nTip,
    if (is.character(labels)) labels else .HasLabel(labels)
  )]
  if (is.character(ret)) {
    ret[is.na(ret)] <- ""
  }
  ret
}

#' @export
RootTree.phylo <- function(tree, outgroupTips, fallback = NULL) {
  if (missing(outgroupTips) ||
      is.null(outgroupTips) ||
      length(outgroupTips) == 0) {
    return(tree)
  }
  tipLabels <- tree[["tip.label"]]
  outgroupTips <- .MatchTips(outgroupTips, tipLabels)
  nTip <- length(tipLabels)
  if (length(outgroupTips) == 1L
      && nTip > 2L
      && isTRUE(outgroupTips > 0 && outgroupTips <= nTip)
      && is.null(attr(tree, "suborder"))) {
    # root_on_node() will put edges into preorder
    return(root_on_node(tree, outgroupTips))
  }
  tree <- Preorder(tree)
  if (length(outgroupTips) == 0) {
    stop("No outgroup tips selected")
  } else if (length(outgroupTips) == 1L) {
    outgroup <- outgroupTips
  } else if (length(outgroupTips) == nTip - 1L) {
    outgroup <- setdiff(seq_len(nTip), outgroupTips)
  } else {
    ancestor <- outgroup_ancestor(tree[["edge"]], outgroupTips)
    if (ancestor[[3]] == 1L && nTip > 1L) {
      tree <- .TrimRoot(tree)
      ancestor <- outgroup_ancestor(tree[["edge"]], outgroupTips)
    }
    lca <- ancestor[[1]]
    rootNode <- nTip + 1L
    if (lca == rootNode) {
      if (tree[["Nnode"]] > 2L) {
        lca <- ancestor[[2]]
        if (lca > rootNode + nTip - 2L) {
          if (is.null(fallback) || length(fallback) == 0) {
            return(tree)
          } else {
            fallback <- .MatchTips(fallback, tipLabels)
            # TODO It might be more efficient to avoid a new call to RootTree
            return(RootTree(tree, setdiff(outgroupTips, fallback[[1]]),
                            fallback = fallback[-1]))
          }
        }
      } else {
        return(tree)
      }
    }
    outgroup <- lca
  }
  if (outgroup > nTip + tree[["Nnode"]]) {
    return(tree)
  }

  root_on_node(tree, outgroup)
}

#' @export
RootTree.matrix <- function(tree, outgroupTips, fallback = NULL) {
  tree <- Preorder(tree)
  if (missing(outgroupTips) ||
      is.null(outgroupTips) ||
      length(outgroupTips) == 0L) {
    return(tree)
  }
  nTip <- tree[[1]] - 1L
  phylo <- structure(list(edge = tree,
                          Nnode = dim(tree)[[1]] - nTip + 1L,
                          tip.label = as.character(seq_len(nTip))),
                     class = "phylo", order = "preorder")

  # Return:
  RootTree(phylo, outgroupTips, fallback)[["edge"]]
}

#' @export
RootTree.list <- function(tree, outgroupTips, fallback = NULL) {
  if (missing(outgroupTips)
      || is.null(outgroupTips)
      || length(outgroupTips) == 0) {
    return(tree)
  }
  lapply(tree, RootTree, outgroupTips, fallback)
}

#' @export
RootTree.multiPhylo <- function(tree, outgroupTips, fallback = NULL) {
  tree[] <- RootTree.list(tree, outgroupTips, fallback)
  tree
}

#' @export
RootTree.NULL <- function(tree, outgroupTips, fallback = NULL) NULL

#' @rdname RootTree
#' @param node Integer specifying node (internal or tip) to set as the root.
#' @param resolveRoot Logical specifying whether to resolve the root node.
#'
#' @return `RootOnNode()` returns a tree of class `phylo`, rooted on the
#' requested `node` and ordered in [`Preorder`].
#'
#' @export
RootOnNode <- function(tree, node, resolveRoot = FALSE) {
  UseMethod("RootOnNode", tree)
}

#' @export
RootOnNode.phylo <- function(tree, node, resolveRoot = FALSE) {
  if (is.null(tree[["node.label"]])) {
    .RootOnNode(tree, node, resolveRoot)
  } else {
    unlabelled <- tree
    unlabelled[["node.label"]] <- NULL
    rooted <- .RootOnNode(unlabelled, node, resolveRoot)
    rooted[["node.label"]] <- .SplitLabels(rooted, tree)
    rooted
  }
}

.RootOnNode <- function(tree, node, resolveRoot) {
  edge <- tree[["edge"]]
  parent <- edge[, 1]
  child <- edge[, 2]
  weight <- tree[["edge.length"]]
  hasWeight <- !is.null(weight)
  nodeParentEdge <- child == node
  rootEdges <- !parent %fin% child
  rootNode <- parent[rootEdges][1]
  if (!all(parent[rootEdges] == rootNode)) {
    stop("Invalid tree: more than one node has no parent")
  }
  nRootEdges <- sum(rootEdges)
  if (nRootEdges == 1L) {
    # Check that edges form a tree: removing one might hide that they don't
    RenumberTree(parent, child)
    # Remove the root, and the edge that leads from it: if the root moved
    # elsewhere, this node would be left with no children
    newRoot <- child[rootEdges]
    if (NTip(tree) < 2L) {
      # A single leaf can't be rooted elsewhere
      return(Preorder(tree))
    }
    Renumber <- function(x) {
      x[x == newRoot] <- rootNode
      x[x > newRoot] <- x[x > newRoot] - 1L
      x
    }
    tree[["edge"]] <- Renumber(edge[!rootEdges, , drop = FALSE])
    tree[["Nnode"]] <- tree[["Nnode"]] - 1L
    if (hasWeight) {
      tree[["edge.length"]] <- weight[!rootEdges]
    }
    attr(tree, "order") <- NULL
    return(.RootOnNode(tree, Renumber(node), resolveRoot))
  }
  rooted <- nRootEdges == 2L

  if (any(nodeParentEdge)) {
    if (rooted) {
      # Do before editing parent:
      ancestorEdges <- EdgeAncestry(which(nodeParentEdge), parent, child,
                                    stopAt = rootEdges)

      rootChildren <- child[rootEdges]
      if (node %fin% rootChildren) {
        if (!resolveRoot) {
          if (node <= NTip(tree)) {
            node <- rootChildren[rootChildren != node]
            if (node <= NTip(tree)) {
              # A tree with two leaves can't be unrooted
              return(Preorder(tree))
            }
          }
          deletedEdge  <- child == node
          if (hasWeight) {
            # The edges either side of the old root become a single edge
            weight[rootEdges] <- sum(weight[rootEdges])
            weight <- weight[!deletedEdge]
          }
          parent[parent == node] <- parent[deletedEdge]
          parent <- parent[!deletedEdge]
          child <- child[!deletedEdge]
          parent[parent > node] <- parent[parent > node] - 1L
          child[child > node] <- child[child > node] - 1L
          tree[["Nnode"]] <- tree[["Nnode"]] - 1L
        }
        inverters <- logical(length(parent))
      } else {
        spareRoot <- rootChildren == min(rootChildren) # Hit tip if present
        parent[rootEdges][!spareRoot] <- rootChildren[spareRoot]
        if (hasWeight) {
          # The edges either side of the old root become a single edge.
          # The other is deleted, or joins `node` to the new root.
          weight[rootEdges] <- ifelse(spareRoot, 0, sum(weight[rootEdges]))
        }

        inverters <- ancestorEdges | rootEdges
        if (!ancestorEdges[rootEdges][!spareRoot]) {
          inverters[which(rootEdges)[!spareRoot]] <- FALSE
        }
        if (resolveRoot) {
          inverters <- inverters | nodeParentEdge
          parent[rootEdges][spareRoot] <- node
          child[rootEdges][spareRoot] <- rootNode
          child[nodeParentEdge] <- rootNode
        } else {
          if (node > rootNode) inverters <- inverters | nodeParentEdge
          deletedEdge <- which(rootEdges)[spareRoot]

          parent <- parent[-deletedEdge]
          child <- child[-deletedEdge]
          inverters <- inverters[-deletedEdge]
          if (hasWeight) {
            weight <- weight[-deletedEdge]
          }

          parent[parent > rootNode] <- parent[parent > rootNode] - 1L
          child[child > rootNode] <- child[child > rootNode] - 1L

          tree[["Nnode"]] <- tree[["Nnode"]] - 1L
        }
      }
    } else {
      if (resolveRoot) {
        inverters <- c(EdgeAncestry(which(nodeParentEdge), parent, child), FALSE)
        splitEdge <- which(nodeParentEdge)
        newNode <- max(parent) + 1L
        child <- c(child, parent[[splitEdge]])
        parent <- c(parent, newNode)
        parent[[splitEdge]] <- newNode
        if (hasWeight) {
          # The new root is at the lower end of the edge that led to `node`
          weight <- c(weight, weight[[splitEdge]])
          weight[[splitEdge]] <- 0
        }
        tree[["Nnode"]] <- 1L + tree[["Nnode"]]
      } else {
        inverters <- EdgeAncestry(which(nodeParentEdge), parent, child,
                                  stopAt = rootEdges)
      }
    }
    newParent <- ifelse(inverters, child, parent)
    newChild <- ifelse(inverters, parent, child)
    if (hasWeight) {
      renumbered <- RenumberTree(newParent, newChild, weight)
      tree[["edge"]] <- renumbered[["edge"]]
      tree[["edge.length"]] <- renumbered[["edge.length"]]
    } else {
      tree[["edge"]] <- RenumberTree(newParent, newChild)
    }
    attr(tree, "order") <- "preorder"
    tree
  } else {
    # Root position is already correct
    if (rooted && !resolveRoot) {
      UnrootTree(tree)
    } else if (!rooted && resolveRoot) {
      .RootOnNode(tree, max(child[rootEdges]), resolveRoot = TRUE)
    } else {
      Preorder(tree)
    }
  }
}

#' @export
RootOnNode.list <- function(tree, node, resolveRoot = FALSE) {
  lapply(tree, RootOnNode, node, resolveRoot)
}

#' @export
RootOnNode.multiPhylo <- function(tree, node, resolveRoot = FALSE) {
  tree[] <- RootOnNode.list(tree, node, resolveRoot)
  tree
}

#' @export
RootOnNode.NULL <- function(tree, node, resolveRoot = FALSE) NULL

#' @rdname RootTree
#' @return `UnrootTree()` returns `tree`, in preorder,
#' having collapsed the first child of the root node in each tree.
#' @export
UnrootTree <- function(tree) UseMethod("UnrootTree")

#' @export
UnrootTree.phylo <- function(tree) {
  tree <- Preorder(tree)
  edge <- tree[["edge"]]
  if (dim(edge)[1] < 3) {
    return(tree)
  }

  parent <- edge[, 1]
  rootNode <- parent[1]
  rootEdge2 <- parent[-1] == rootNode
  if (sum(rootEdge2) > 1L) {
    return(tree)
  }

  if (edge[1, 2] < rootNode) {
    deleted <- 1L + which(rootEdge2)
    weightTo <- 1L
  } else {
    deleted <- 1L
    weightTo <- 1L + which(rootEdge2)
  }
  deletedNode <- edge[deleted, 2]
  keptNode <- edge[weightTo, 2]
  renumber <- edge > rootNode
  edge[renumber] <- edge[renumber] - 1L
  tree[["edge"]] <- edge[-deleted, ]
  tree[["Nnode"]] <- tree[["Nnode"]] - 1L
  weight <- tree[["edge.length"]]
  if (!is.null(weight)) {
    weight[weightTo] <- weight[weightTo] + weight[deleted]
    tree[["edge.length"]] <- weight[-deleted]
  }

  labels <- tree[["node.label"]]
  if (!is.null(labels)) {
    # The remaining node marks the same split as the node deleted
    nTip <- rootNode - 1L
    if (length(labels) <= tree[["Nnode"]]) {
      # Too few labels: treat other nodes as unlabelled
      isText <- is.character(labels)
      length(labels) <- tree[["Nnode"]] + 1L
      if (isText) {
        labels[is.na(labels)] <- ""
      }
    }
    lost <- labels[[deletedNode - nTip]]
    if (length(keptNode) && keptNode > nTip) {
      kept <- keptNode - nTip
      if (.HasLabel(lost) && !.HasLabel(labels[[kept]])) {
        labels[[kept]] <- lost
      }
    }
    tree[["node.label"]] <- labels[-(deletedNode - nTip)]
  }

  # Return:
  if (deleted == 1L) {
    # Children of the deleted node may belong after its sibling
    Preorder(tree)
  } else {
    tree
  }
}

#' @export
UnrootTree.list <- function(tree) lapply(tree, UnrootTree)

#' @export
UnrootTree.multiPhylo <- function(tree) {
  tree[] <- UnrootTree.list(tree)
  tree
}

#' @export
UnrootTree.NULL <- function(tree) NULL

#' Collapse nodes on a phylogenetic tree
#'
#' Collapses specified nodes or edges on a phylogenetic tree, resulting in
#' polytomies.
#'
#' @template treeParam
#' @param nodes,edges Integer vector specifying the nodes or edges in the tree
#'  to be dropped.
#' (Use \code{\link[ape]{nodelabels}()} or
#' \code{\link[ape:nodelabels]{edgelabels}()}
#' to view numbers on a plotted tree.)
#'
#' @return `CollapseNode()` and `CollapseEdge()` return a tree of class `phylo`,
#' corresponding to `tree` with the specified nodes or edges collapsed.
#' The length of each dropped edge will (naively) be added to each descendant
#' edge.
#' Use [`Preorder()`] to number nodes and edges consistently.
#'
#' @examples
#' oldPar <- par(mfrow = c(3, 1), mar = rep(0.5, 4))
#'
#' tree <- as.phylo(898, 7)
#' tree$edge.length <- 11:22
#' plot(tree)
#' nodelabels()
#' edgelabels()
#' edgelabels(round(tree$edge.length, 2),
#'            cex = 0.6, frame = "n", adj = c(1, -1))
#'
#' # Collapse by node number
#' newTree <- CollapseNode(tree, c(12, 13))
#' plot(newTree)
#' nodelabels()
#' edgelabels(round(newTree$edge.length, 2),
#'            cex = 0.6, frame = "n", adj = c(1, -1))
#'
#' # Collapse by edge number
#' newTree <- CollapseEdge(tree, c(2, 4))
#' plot(newTree)
#'
#' par(oldPar)
#'
#' @family tree manipulation
#' @author  Martin R. Smith
#' @export
CollapseNode <- function(tree, nodes) UseMethod("CollapseNode")

#' @rdname CollapseNode
#' @export
CollapseNode.phylo <- function(tree, nodes) {
  if (length(nodes) == 0) return(tree)

  edge <- tree[["edge"]]
  lengths <- tree[["edge.length"]]
  hasLengths <- !is.null(lengths)
  nodeLabels <- tree[["node.label"]]
  hasLabels <- !is.null(nodeLabels)
  parent <- edge[, 1]
  child <- edge[, 2]
  root <- RootNode(edge)
  nTip <- NTip(tree)
  maxNode <- max(parent)
  edgeBelow <- order(child, method = "radix") # a little faster than "auto"
  tips <- seq_len(nTip)
  preRoot <- seq_len(root - 1L)
  edgeBelow <- c(edgeBelow[preRoot], NA, edgeBelow[-preRoot])
  nodes <- unique(nodes)

  if (!all(nodes %fin% (nTip + 1L):maxNode)) {
    stop("nodes must be integers between ", nTip + 1L, " and ", maxNode)
  }
  if (any(nodes == root)) {
    warning("Cannot collapse root node")
    nodes <- nodes[nodes != root]
    if (length(nodes) == 0L) return(tree)
  }

  keptEdges <- -edgeBelow[nodes]
  depths <- NodeDepth(edge)[nodes]

  for (node in nodes[order(depths)]) {
    newParent <- parent[edgeBelow[node]]
    if (hasLengths) {
      lengths[parent == node] <- lengths[parent == node] + lengths[child == node]
    }
    parent[parent == node] <- newParent
  }

  newNumber <- c(seq_len(nTip), nTip + cumsum((nTip + 1L):maxNode %fin% parent))

  tree[["edge"]] <- cbind(newNumber[parent[keptEdges]],
                          newNumber[child[keptEdges]])
  tree[["edge.length"]] <- lengths[keptEdges]
  tree[["Nnode"]] <- tree[["Nnode"]] - length(nodes)
  if (hasLabels) {
    tree[["node.label"]] <- nodeLabels[-(nodes - nTip)]
  }

  # TODO Renumber nodes sequentially
  # TODO Re-write this in C++.
  .ForgetEdgeOrder(tree)
}

# Once nodes have been added or removed, each edge in a cladewise tree (or one
# marked as preorder) will still precede its descendants.
# Other edge orders may no longer hold, so should not be relied upon.
.ForgetEdgeOrder <- function(tree) {
  treeOrder <- attr(tree, "order")
  if (length(treeOrder) && !treeOrder[[1]] %in% c("preorder", "cladewise")) {
    attr(tree, "order") <- NULL
    attr(tree, "suborder") <- NULL
  }
  tree
}

#' @rdname CollapseNode
#' @export
CollapseEdge <- function(tree, edges) {
  nodesToCollapse <- tree[["edge"]][edges, 2]
  if (any(nodesToCollapse < NTip(tree))) {
    stop("Cannot collapse external edges: ",
         paste(edges[nodesToCollapse <= NTip(tree)], collapse = ", "))
  }
  CollapseNode(tree, nodesToCollapse)
}

#' Generate binary tree by collapsing polytomies
#'
#' `MakeTreeBinary()` resolves, at random, all polytomies in a tree or set of
#' trees, such that all trees compatible with the input topology are drawn
#' with equal probability. Edge lengths are not yet supported, so are removed.
#'
#' @seealso Since ape v5.5, this functionality is available through
#' [`ape::multi2di()`]; previous versions of "ape" did not return topologies
#' in equal frequencies.  `MakeTreeBinary()` is often somewhat faster;
#' `multi2di()` retains edge lengths.
#'
#' @return `MakeTreeBinary()` returns a rooted binary tree of class `phylo`,
#' corresponding to tree uniformly selected from all those compatible with
#' the input tree topologies.
#'
#' @examples
#' MakeTreeBinary(CollapseNode(PectinateTree(7), c(9, 11, 13)))
#' UnrootTree(MakeTreeBinary(StarTree(5)))
#' @template MRS
#' @template treeParam
#' @family tree manipulation
#' @export
MakeTreeBinary <- function(tree) {
  UseMethod("MakeTreeBinary")
}

#' @export
MakeTreeBinary.NULL <- function(tree) NULL

#' @export
MakeTreeBinary.phylo <- function(tree) {
  tree <- Preorder(`[[<-`(tree, "edge.length", NULL))
  degree <- NodeOrder(tree, internalOnly = TRUE)
  degree[[1]] <- degree[[1]] + 1L # Root node is degree 2
  polytomies <- degree > 3L
  if (!any(polytomies)) {
    return(tree)
  }
  edge <- tree[["edge"]]

  nTip <- edge[[1]] - 1L
  polytomyN <- which(polytomies) + nTip
  degree <- degree[polytomies]
  for (i in seq_len(sum(polytomies))) {
    n <- polytomyN[[i]]
    nKids <- degree[[i]] - 1L
    newParent <- .RandomParent(nKids + 1L) # Tip 1 is the "root"
    newEdges <- RenumberEdges(newParent, seq_len(nKids + nKids))

    nNewNodes <- nKids - 2L

    childEdges <- edge[, 1] == n

    keep <- edge[!childEdges, ]
    increase <- keep > n
    keep[increase] <- keep[increase] + nNewNodes

    children <- edge[childEdges, 2L]
    increase <- children > n
    children[increase] <- children[increase] + nNewNodes

    polytomyN <- polytomyN + nNewNodes

    newEdges2 <- newEdges[[2]][c(-1, -2)] - 1L
    decrease <- newEdges2 > nKids
    newEdges2[decrease] <- newEdges2[decrease] - 2L

    add <- cbind(newEdges[[1]][-(1:2)] + n - nKids - 3L,
                 c(children, n + seq_len(nNewNodes))[newEdges2])

    edge <- rbind(keep, add)
  }
  nodeLabel <- tree[["node.label"]]
  if (!is.null(nodeLabel)) {
    # Inefficient but pragmatic
    tree[["node.label"]] <- .UpdateNodeLabel.numeric(edge, tree, nodeLabel)
  }
  tree[["edge"]] <- edge
  tree[["Nnode"]] <- nTip - 1L
  attr(tree, "order") <- NULL
  tree
}

#' @export
MakeTreeBinary.list <- function(tree) lapply(tree, MakeTreeBinary)

#' @export
MakeTreeBinary.multiPhylo <- function(tree) {
  structure(MakeTreeBinary.list(tree), class = "multiPhylo")
}


#' Leaf label interchange
#'
#' `LeafLabelInterchange()` exchanges the position of leaves within a tree.
#'
#' Modifies a tree by switching the positions of _n_ leaves.  To avoid
#' later swaps undoing earlier exchanges, all _n_ leaves are guaranteed
#' to change position.  Note, however, that no attempt is made to avoid
#' swapping equivalent leaves, for example, a pair that are each others'
#' closest relatives.  As such, the relationships within a tree are not
#' guaranteed to be changed.
#'
#' @template treeParam
#' @param n Integer specifying number of leaves whose positions should be
#' exchanged.
#'
#' @return `LeafLabelInterchange()` returns a tree of class `phylo` on which
#' the position of `n` leaves have been exchanged.
#' The tree's internal topology will not change.
#'
#' @examples
#' tree <- PectinateTree(8)
#' plot(LeafLabelInterchange(tree, 3L))
#'
#' @template MRS
#' @family tree manipulation
#' @export
LeafLabelInterchange <- function(tree, n = 2L) {

  if (n < 2L) return(tree)
  tipLabel <- tree[["tip.label"]]
  nTip <- length(tipLabel)
  if (n > nTip) {
    stop("`n` cannot exceed number of tips in tree (", nTip, ")")
  }

  from <- sample.int(nTip, n)
  # We need to ensure that a tip's new position is different from its old one.
  # A simple way would be to shift each moved tip to the next one in turn:
  # 1, 2, 3, 4 -> 2, 3, 4, 1
  # But this cyclicity is non-random: we may wish to introduce some smaller
  # cycles, e.g.
  # 1, 2, 3, 4 -> 2, 1, 4, 3.

  cycles <- integer(n / 2L)
  remaining <- n
  i <- 1L
  while (remaining > 0L) {
    if (remaining == 2L) {
      cycles[i] <- 2L
      break
    }
    thisCycle <- SampleOne(1L + seq_len(remaining - 2L))
    if (thisCycle == remaining - 1L) thisCycle <- remaining
    remaining <- remaining - thisCycle
    cycles[i] <- thisCycle
    i <- i + 1L
  }
  cycles <- cycles[cycles > 0L]
  nCycles <- length(cycles)
  start <- cumsum(c(0L, cycles[-nCycles]))
  to <- unlist(lapply(seq_along(cycles), function(i) {
     c(seq_len(cycles[i] - 1L) + 1L, 1L) + start[i]
  }))

  tree[["tip.label"]][from] <- tipLabel[from[to]]
  
  # Return:
  tree
}
