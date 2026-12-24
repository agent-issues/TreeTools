#ifndef TreeTools_root_tree_
#define TreeTools_root_tree_

#include <Rcpp/Lightest>
#include <memory> /* for std::unique_ptr, make_unique */
#include <stdexcept> /* for errors */
#include <vector>
#include "assert.h" /* for ASSERT */
#include "renumber_tree.h"
#include "types.h"

namespace TreeTools {
  extern inline Rcpp::IntegerMatrix preorder_edges_and_nodes(
      const Rcpp::IntegerVector parent,
      const Rcpp::IntegerVector child);

  extern inline std::pair<Rcpp::IntegerMatrix, Rcpp::NumericVector> preorder_weighted_pair(
    const Rcpp::IntegerVector& parent,
    const Rcpp::IntegerVector& child,
    const Rcpp::DoubleVector& weights);

  // Follow edges rootwards from edge `i`; stop if they don't lead to the root.
  // `steps_left` starts at the number of edges: no path visits an edge twice.
  inline void step_rootwards(intx& i, intx& steps_left,
                             const std::unique_ptr<intx[]>& edge_above,
                             const Rcpp::IntegerMatrix& edge) {
    if (!steps_left--) {
      Rcpp::stop("Invalid tree: no path from `outgroup` to root");
    }
    i = edge_above[edge(i, 0)];
  }

  // edge must be BINARY
  // edge must be in preorder
  // 
  // Benchmarking at 2024-02-23 established that this is consistently twice
  // as fast as root_on_node, so is worth retaining,
  // despite some overlap in code.
  // 
  // #TODO Write test cases
  // 
  // [[Rcpp::export]]
  inline Rcpp::IntegerMatrix root_binary(const Rcpp::IntegerMatrix edge,
                                         const int outgroup) {

    const intx n_edge = edge.nrow(),
      n_node = n_edge / 2,
      n_tip = n_node + 1,
      root_node = n_tip + 1,
      max_node = n_node + n_tip;
    
    if (!n_edge || !n_node || n_tip < 2) return edge;
    if (edge(0, 1) == outgroup) return edge;
    if (outgroup < 1) {
      Rcpp::stop("`outgroup` must be a positive integer");
    }
    if (outgroup > max_node) {
      Rcpp::stop("`outgroup` exceeds number of nodes");
    }
    if (outgroup == root_node) {
      return edge;
    }
    

    std::unique_ptr<intx[]> edge_above = std::make_unique<intx[]>(max_node + 1);
    intx root_edges[2] = {0, 0};

    for (intx i = n_edge; i--; ) {

      if (!is_vertex(edge(i, 0), max_node + 1) ||
          !is_vertex(edge(i, 1), max_node + 1)) {
        Rcpp::stop("`edge` must describe a binary tree with vertices numbered "
                   "consecutively from 1");
      }
      edge_above[edge(i, 1)] = i;

      if (edge(i, 0) == root_node) {
        if (edge(i, 1) == outgroup) {
          return edge;
        }
        root_edges[root_edges[1] ? 0 : 1] = i;
      }

    }

    Rcpp::IntegerMatrix ret = Rcpp::clone(edge);
    intx invert_next = edge_above[outgroup];
    intx steps_left = n_edge;

    // We'll later add an edge from the now-unallocated root node to the outgroup.
    ret(invert_next, 0) = root_node;
    ret(invert_next, 1) = edge(invert_next, 0);

    do {
      step_rootwards(invert_next, steps_left, edge_above, edge);
      ret(invert_next, 0) = edge(invert_next, 1);
      ret(invert_next, 1) = edge(invert_next, 0);
    } while (edge(invert_next, 0) != root_node);

    // second root i.e. 16 -- 24 must be replaced with root -> outgroup.
    intx spare_edge = (ret(root_edges[0], 0) == root_node ? 0 : 1);
    ret(invert_next, 1) = edge(root_edges[spare_edge], 1);
    ret(root_edges[spare_edge], 1) = outgroup;

    return preorder_edges_and_nodes(ret(Rcpp::_, 0), ret(Rcpp::_, 1));
  }

  // Root a tree on `outgroup`, adding the root edge before putting edges into
  // preorder, so that the latter is only done once.
  //
  // Preordering changes the numbers of internal nodes, but not leaves. Hence
  // `outgroup` must be a leaf unless nodes already have their preorder numbers.
  //
  // Returns false if `edge` doesn't number its root as `root_node`, leaving
  // the caller to renumber nodes and try again; or if the root has one child.
  inline bool root_then_preorder(const Rcpp::List& phy, const intx outgroup,
                           const Rcpp::IntegerMatrix& edge,
                           const intx root_node, Rcpp::List& ret) {
    const intx n_edge = edge.nrow();
    const intx max_node = n_edge + 1;
    const int* parent = edge.begin();
    const int* child = parent + n_edge;

    constexpr int32 none = -1;
    std::vector<int32> edge_above(max_node + 1, none);
    intx root_edges[] = {0, 0};
    intx root_edges_found = 0;
    for (intx i = n_edge; i--; ) {
      if (!is_vertex(parent[i], max_node + 1) ||
          !is_vertex(child[i], max_node + 1)) {
        stop_bad_vertex();
      }
      if (edge_above[child[i]] != none) {
        stop_two_parents(child[i]);
      }
      edge_above[child[i]] = static_cast<int32>(i);
      if (parent[i] == root_node) {
        if (root_edges_found < 2) {
          root_edges[root_edges_found] = i;
        }
        ++root_edges_found;
      }
    }
    if (edge_above[root_node] != none || edge_above[outgroup] == none ||
        root_edges_found == 1) {
      return false;
    }

    intx above = edge_above[outgroup];
    const bool reuse_root = root_edges_found == 2;
    const bool unchanged = reuse_root && parent[above] == root_node;
    const bool weighted = phy.containsElementNamed("edge.length");
    const intx new_edges = n_edge + (reuse_root ? 0 : 1);
    Rcpp::IntegerVector new_parent(new_edges);
    Rcpp::IntegerVector new_child(new_edges);
    std::copy(parent, parent + n_edge, new_parent.begin());
    std::copy(child, child + n_edge, new_child.begin());
    int* to_parent = new_parent.begin();
    int* to_child = new_child.begin();

    if (!unchanged) {
      const intx new_root = reuse_root ? root_node : max_node + 1;
      to_parent[above] = new_root;
      to_child[above] = parent[above];
      intx steps_left = n_edge;
      while (parent[above] != root_node) {
        // Only the root lacks a parent, so `above` can't become `none`
        if (!steps_left--) {
          Rcpp::stop("Invalid tree: no path from `outgroup` to root");
        }
        above = edge_above[parent[above]];
        to_parent[above] = child[above];
        to_child[above] = parent[above];
      }
      if (reuse_root) {
        const intx spare_edge = root_edges[above == root_edges[0] ? 1 : 0];
        to_child[above] = child[spare_edge];
        to_child[spare_edge] = outgroup;
      } else {
        to_parent[n_edge] = new_root;
        to_child[n_edge] = outgroup;
      }
    }

    // A shallow copy suffices, as elements are replaced rather than modified
    ret = Rcpp::List(Rf_shallow_duplicate(phy));
    if (weighted) {
      const Rcpp::NumericVector old_weight = phy["edge.length"];
      if (old_weight.length() != n_edge) {
        Rcpp::stop("Length mismatch");
      }
      Rcpp::NumericVector new_weight(new_edges);
      std::copy(old_weight.begin(), old_weight.end(), new_weight.begin());
      if (reuse_root && !unchanged) {
        // The edges either side of the old root become a single edge.
        // The spare edge now joins the new root to the outgroup, and so has
        // length zero, as it does when a new root node is added.
        const intx spare_edge = root_edges[above == root_edges[0] ? 1 : 0];
        new_weight[above] += new_weight[spare_edge];
        new_weight[spare_edge] = 0;
      }
      auto result = preorder_weighted_pair(new_parent, new_child, new_weight);
      ret["edge"] = result.first;
      ret["edge.length"] = result.second;
    } else {
      ret["edge"] = preorder_edges_and_nodes(new_parent, new_child);
    }
    if (!reuse_root) {
      const intx n_node = phy["Nnode"];
      ret["Nnode"] = n_node + 1;
    }
    ret.attr("order") = "preorder";
    return true;
  }

  // Remove the root of a tree, and the edge leading from it, until the root has
  // more than one child. `edge` must be in preorder, such that the edge leading
  // from the ith single-child node is edge i, and leads to the (i+1)th node.
  // Sets `outgroup` to its number in the new tree; if it was one of the nodes
  // removed, it becomes the root.
  inline Rcpp::List remove_root_stem(const Rcpp::List& phy,
                                     const Rcpp::IntegerMatrix& edge,
                                     const Rcpp::NumericVector& weight,
                                     const bool weighted,
                                     const intx root_node, intx& outgroup) {
    const intx n_edge = edge.nrow();
    std::vector<int32> n_children(n_edge + 2);
    for (intx i = n_edge; i--; ) {
      ++n_children[edge(i, 0)];
    }
    intx stem = 0;
    while (n_children[root_node + stem] == 1) {
      ++stem;
    }
    if (outgroup >= root_node) {
      outgroup = outgroup > root_node + stem ? outgroup - stem : root_node;
    }

    const intx kept = n_edge - stem;
    Rcpp::IntegerMatrix new_edge(kept, 2);
    for (intx i = kept; i--; ) {
      const intx child = edge(i + stem, 1);
      new_edge(i, 0) = edge(i + stem, 0) - stem;
      new_edge(i, 1) = child < root_node ? child : child - stem;
    }

    // A shallow copy suffices, as elements are replaced rather than modified
    Rcpp::List ret(Rf_shallow_duplicate(phy));
    ret["edge"] = new_edge;
    const intx n_node = phy["Nnode"];
    ret["Nnode"] = n_node - stem;
    if (weighted) {
      ret["edge.length"] = Rcpp::NumericVector(weight.begin() + stem,
                                               weight.end());
    }
    ret.attr("order") = "preorder";
    return ret;
  }

  // Input `phy` may be in ANY valid edge order: it is preordered internally
  // (preorder_edges_and_nodes), so callers need not preorder first.
  // The result is ALWAYS returned in preorder, on every path including the
  // already-rooted-on-outgroup fast path. ClusterTable and other consumers rely
  // on this: their backward edge loop treats the result as a postorder sequence
  // (= reversed preorder), so a non-preorder return would silently corrupt them
  // (#168). Preordering here is free anyway -- the preorder is computed above
  // regardless of which return path is taken.
  // NB: node numbers are reassigned by the preorder, so a node specified by
  // number refers to the input numbering, not the output's.
  // NB: input must follow the phylo convention root_node == n_tip + 1.
  // A root with a single child is removed before moving the root elsewhere:
  // left in place, it would become a node with no children.
  // Tests in tests/testthat/test-root_tree.h.R.
  //
  //  [[Rcpp::export]]
  inline Rcpp::List root_on_node(const Rcpp::List phy, const int outgroup) {

    Rcpp::IntegerMatrix edge = phy["edge"];
    Rcpp::NumericVector weight;

    const intx n_edge = edge.nrow();
    const intx n_node = phy["Nnode"];
    const intx max_node = n_edge + 1;
    const intx n_tip = max_node - n_node;
    const intx root_node = n_tip + 1;
    
    if (!n_edge || !n_node || n_tip < 2) return phy;

    // The "order" attribute may be wrong: ape::unroot() leaves it in place.
    // Edges are validated regardless.
    const bool nodes_in_preorder = phy.hasAttribute("order") &&
      Rcpp::as<Rcpp::CharacterVector>(phy.attr("order"))[0] == "preorder";
    if (outgroup > 0 && root_node <= max_node && outgroup != root_node &&
        (outgroup <= n_tip || (nodes_in_preorder && outgroup <= max_node))) {
      Rcpp::List rooted;
      if (root_then_preorder(phy, outgroup, edge, root_node, rooted)) {
        return rooted;
      }
    }

    const bool weighted = phy.containsElementNamed("edge.length");
    if (weighted) {
      
      Rcpp::IntegerVector parent_col(edge(Rcpp::_, 0));
      Rcpp::IntegerVector child_col(edge(Rcpp::_, 1));
      Rcpp::NumericVector edge_len = phy["edge.length"];
      std::tie(edge, weight) = preorder_weighted_pair(
        parent_col,
        child_col,
        edge_len
      );
    } else {
      edge = preorder_edges_and_nodes(edge(Rcpp::_, 0), edge(Rcpp::_, 1));
    }
    if (outgroup < 1) {
      Rcpp::stop("`outgroup` must be a positive integer");
    }
    if (outgroup > max_node) {
      Rcpp::stop("`outgroup` exceeds number of nodes");
    }
    Rcpp::List ret = Rcpp::clone(phy);
    if (outgroup == root_node) {
      ret.attr("order") = "preorder"; /* by preorder_weighted or _edges_&_nodes */
      ret["edge"] = edge;
      if (weighted) {
        ret["edge.length"] = weight;
      }
      return ret;
    }


    auto edge_above = std::make_unique<intx[]>(max_node + 1);
    intx root_edges[] = {0, 0};
    intx root_edges_found = 0;

    for (intx i = n_edge; i--; ) {
      edge_above[edge(i, 1)] = i;
      if (edge(i, 0) == root_node) {
        if (root_edges_found < 2) {
          root_edges[root_edges_found] = i;
        }
        ++root_edges_found;
      }
    }

    if (root_edges_found == 1) {
      intx new_outgroup = outgroup;
      const Rcpp::List trimmed = remove_root_stem(phy, edge, weight, weighted,
                                                  root_node, new_outgroup);
      return root_on_node(trimmed, new_outgroup);
    }

    intx invert_next = edge_above[outgroup];
    intx steps_left = n_edge;
    
    
    if (root_edges_found == 2) { // Root node is vapour, and can be repurposed
      
      if (edge(root_edges[0], 1) == outgroup ||
          edge(root_edges[1], 1) == outgroup) {
        // outgroup is already a direct child of the root; tree structure is
        // unchanged but we must return the canonically preordered form so
        // ClusterTable's backward edge loop sees a valid postorder sequence.
        ret["edge"] = edge;
        if (weighted) ret["edge.length"] = weight;
        ret.attr("order") = "preorder";
        return ret;
      }
      
      Rcpp::IntegerVector new_parent = edge(Rcpp::_, 0);
      Rcpp::IntegerVector new_child = edge(Rcpp::_, 1);
      
      // We'll later add an edge from the now-unallocated root node to the outgroup.
      new_parent[invert_next] = root_node;
      new_child[invert_next] = edge(invert_next, 0);
      
      do {
        step_rootwards(invert_next, steps_left, edge_above, edge);
        new_parent[invert_next] = edge(invert_next, 1);
        new_child[invert_next] = edge(invert_next, 0);
      } while (edge(invert_next, 0) != root_node);
      
      // Further root edges must be replaced with root -> outgroup
      intx spare_edge = (new_parent[root_edges[0]] == root_node ? 0 : 1);
      new_child[invert_next] = edge(root_edges[spare_edge], 1);
      new_child[root_edges[spare_edge]] = outgroup;
      
      if (weighted) {
        // The edges either side of the old root become a single edge.
        weight[invert_next] += weight[root_edges[spare_edge]];
        weight[root_edges[spare_edge]] = 0;
        std::tie(edge, weight) = preorder_weighted_pair(new_parent, new_child, weight);
        ret["edge"] = edge;
        ret["edge.length"] = weight;
      } else {
        ret["edge"] = preorder_edges_and_nodes(new_parent, new_child);
      }
    } else { // Root node will be retained; we need a new root edge
      
      Rcpp::IntegerVector new_parent = edge(Rcpp::_, 0);
      Rcpp::IntegerVector new_child = edge(Rcpp::_, 1);
      
      const intx new_root = max_node + 1;
      
      new_parent.push_back(new_root);
      new_child.push_back(outgroup);

      new_parent[invert_next] = new_root;
      new_child[invert_next] = edge(invert_next, 0);

      while (edge(invert_next, 0) != root_node) {
        step_rootwards(invert_next, steps_left, edge_above, edge);
        new_parent[invert_next] = edge(invert_next, 1);
        new_child[invert_next] = edge(invert_next, 0);
      }

      ret["Nnode"] = n_node + 1;
      if (weighted) {
        Rcpp::NumericVector new_wt(n_edge + 1);
        std::copy(weight.begin(), weight.end(), new_wt.begin());
        new_wt[n_edge] = 0;
        std::tie(edge, weight) = preorder_weighted_pair(new_parent, new_child, new_wt);
        ret["edge"] = edge;
        ret["edge.length"] = weight;
      } else {
        ret["edge"] = preorder_edges_and_nodes(new_parent, new_child);
      }
      
    }
    ret.attr("order") = "preorder"; /* by preorder_weighted or _edges_&_nodes */
    // #TODO there is probably a clever way to avoid doing a full preorder rewriting.
    return ret;
  }
}

#endif
