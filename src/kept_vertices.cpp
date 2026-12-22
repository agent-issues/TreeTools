#include <Rcpp/Lightest>
#include <memory> /* for make_unique */
#include "../inst/include/TreeTools/types.h"
using namespace Rcpp;

#define PARENT(i) edge(i, 0)
#define CHILD(i) edge(i, 1)

// edge must be a two-column edge matrix in preorder
// [[Rcpp::export]]
IntegerVector kept_vertices(const IntegerMatrix edge,
                            const LogicalVector kept) {
  const int
    start_edge = edge.nrow(),
    n_tip = kept.length(),
    root_node = n_tip + 1,
    all_nodes = start_edge + 2
  ;
  
  IntegerVector ret(edge.nrow() + 2);
  // Initialize leaves
  for (intx i = kept.length(); i--; ) {
    if (kept[i]) {
      ret[i + 1] = 2;
    }
  }
  
  int root_edges = 0; 
  auto one_child = std::make_unique<int[]>(all_nodes);
  // Traverse in postorder
  for (intx i = edge.nrow(); i--; ) {
    const int 
      edge_child = CHILD(i),
      edge_parent = PARENT(i),
      downstream = ret[edge_child]
    ;
    if (edge_parent == root_node) {
      ++root_edges;
    }
    if (downstream) {
      ++ret[edge_parent];
      if (downstream == 1) {
        one_child[edge_parent] = one_child[edge_child];
      } else {
        one_child[edge_parent] = edge_child;
      }
    }
  }
  
  // Collapse root if necessary
  int new_root = root_node;
  if (ret[root_node] == 1) {
    // We've deleted one side of the tree entirely, creating a trailing root
    new_root = one_child[root_node];
  }
  const bool rooted = root_edges == 2;
  if (!rooted && ret[new_root] == 2) {
    // In preorder, the first node after root is its descendant, 
    // which is redundant -- we need to zap it.
    for (int i = new_root + 1; i != ret.length(); ++i) {
      if (ret[i] > 1) {
        ret[i] = -1;
        break;
      }
    }
  }
  
  return ret;
}

// Lengths of the edges that lead to each vertex once leaves have been dropped.
//
// `edge` must be a two-column edge matrix in preorder;
// `kept` is the output of `kept_vertices()`.
// Entry `i` of the return value gives the distance from vertex `i + 1` of the
// original tree to its closest retained ancestor; it is only meaningful where
// vertex `i + 1` is retained and is not the root of the reduced tree.
// [[Rcpp::export]]
NumericVector kept_lengths(const IntegerMatrix edge,
                           const NumericVector weight,
                           const IntegerVector kept) {
  const intx n_edge = edge.nrow();
  if (weight.length() != n_edge) {
    stop("`edge.length` must specify a length for each edge");
  }
  if (kept.length() != n_edge + 2) {
    stop("`kept` must contain an entry for each vertex");
  }
  
  NumericVector ret(n_edge + 1); // Initialized to zero
  // Closest retained ancestor; zero if none
  auto ancestor = std::make_unique<int[]>(n_edge + 2);
  
  int merged_root = 0;
  double merged_length = 0;
  
  for (intx i = 0; i != n_edge; ++i) {
    const int edge_parent = PARENT(i);
    const int edge_child = CHILD(i);
    
    if (kept[edge_parent] > 1) {
      ancestor[edge_child] = edge_parent;
      ret[edge_child - 1] = weight[i];
    } else {
      ancestor[edge_child] = ancestor[edge_parent];
      ret[edge_child - 1] = ret[edge_parent - 1] + weight[i];
    }
    
    if (kept[edge_child] == -1) {
      // This node will be merged with the root, to keep the tree unrooted.
      // Its children will thus attach directly to the root; the length of the
      // edge that is lost belongs to the root's other child.
      merged_root = ancestor[edge_child];
      merged_length = ret[edge_child - 1];
      ret[edge_child - 1] = 0;
      ancestor[edge_child] = 0; // Distinguish its children from its sibling
    }
  }
  
  if (merged_root) {
    for (int i = 1; i != n_edge + 2; ++i) {
      if (kept[i] > 1 && ancestor[i] == merged_root) {
        ret[i - 1] += merged_length;
        break;
      }
    }
  }
  
  return ret;
}
