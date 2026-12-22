#include <Rcpp/Lightest>
#include <vector>
#include "ape_reorder.h"
using namespace Rcpp;

// ape's algorithms assume that edges form a tree whose root is numbered
// n_tip + 1, and may crash or loop forever if they do not.
static void check_tree(const IntegerVector& n_tips, const IntegerVector& parent,
                       const IntegerVector& child, const IntegerVector& n_edges) {
  if (n_tips.size() != 1 || n_edges.size() != 1 ||
      parent.size() != n_edges[0] || child.size() != n_edges[0]) {
    stop("`nEdge` must match the length of `parent` and `child`");
  }
  const int n_edge = n_edges[0];
  const int n_vert = n_edge + 1;
  const int n_tip = n_tips[0];
  const int root = n_tip + 1;
  
  std::vector<int> parent_of(n_vert + 1);
  for (int i = 0; i != n_edge; ++i) {
    if (parent[i] <= n_tip || parent[i] > n_vert ||
        child[i] < 1 || child[i] > n_vert) {
      stop("Invalid tree: vertices must be numbered from 1 to "
           "(number of edges + 1), with leaves first");
    }
    if (child[i] == root || parent_of[child[i]]) {
      stop("Invalid tree: vertex %d has too many parents", child[i]);
    }
    parent_of[child[i]] = parent[i];
  }
  
  // Follow each path rootwards until it meets a vertex known to reach the root
  std::vector<int> seen_from(n_vert + 1);
  for (int vert = 1; vert <= n_vert; ++vert) {
    int v = vert;
    while (v != root && !seen_from[v]) {
      seen_from[v] = vert;
      v = parent_of[v];
    }
    if (v != root && seen_from[v] == vert) {
      stop("Invalid tree: edges form a cycle");
    }
  }
}

// [[Rcpp::export]]
IntegerVector ape_neworder_phylo(IntegerVector n_tips, IntegerVector parent,
                                 IntegerVector child, IntegerVector n_edges,
                                 IntegerVector order) {
  check_tree(n_tips, parent, child, n_edges);
  IntegerVector neworder(parent.size() * 2);
  
  ape_neworder_phylo(
    reinterpret_cast<int*>(n_tips.begin()),
    reinterpret_cast<int*>(parent.begin()),
    reinterpret_cast<int*>(child.begin()),
    reinterpret_cast<int*>(n_edges.begin()),
    reinterpret_cast<int*>(neworder.begin()),
    reinterpret_cast<int*>(order.begin())
  );
  
  return neworder;
}
  
// [[Rcpp::export]]
IntegerVector ape_neworder_pruningwise(
    IntegerVector n_tips, IntegerVector n_node, 
    IntegerVector parent, IntegerVector child,
    IntegerVector n_edges) {
  check_tree(n_tips, parent, child, n_edges);
  IntegerVector neworder(parent.size() * 2);
  
  ape_neworder_pruningwise(
    reinterpret_cast<int*>(n_tips.begin()),
    reinterpret_cast<int*>(n_node.begin()),
    reinterpret_cast<int*>(parent.begin()),
    reinterpret_cast<int*>(child.begin()),
    reinterpret_cast<int*>(n_edges.begin()),
    reinterpret_cast<int*>(neworder.begin())
  );
  
  return neworder;
}
