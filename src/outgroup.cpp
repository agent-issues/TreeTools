#include <Rcpp/Lightest>
#include <vector>
using namespace Rcpp;

// Find the node on which to root a tree so that `outgroup` forms a clade.
//
// `edge` must be in preorder, so each parent is numbered below its children.
// A single pass over the edges then counts the members of `outgroup` below
// each node, and ends whether or not `edge` describes a tree.
//
// Returns the last common ancestor of `outgroup`; and the first node, counting
// from the root, that has no member of `outgroup` below it; and the number of
// children of the root.
// [[Rcpp::export]]
IntegerVector outgroup_ancestor(const IntegerMatrix edge,
                                const IntegerVector outgroup) {
  const int n_edge = edge.nrow();
  const int n_vert = n_edge + 1;
  const int n_out = outgroup.length();
  const int* parent = edge.begin();
  const int* child = parent + n_edge;
  if (!n_edge) {
    stop("Tree has no edges");
  }
  
  std::vector<int> is_out(n_vert + 2);
  std::vector<int> n_below(n_vert + 2);
  for (int i = 0; i != n_out; ++i) {
    if (outgroup[i] < 1 || outgroup[i] > n_vert) {
      stop("Outgroup tips must be numbered from 1 to the number of leaves");
    }
    ++is_out[outgroup[i]];
  }
  int root_children = 0;
  for (int i = n_edge; i--; ) {
    if (parent[i] < 1 || parent[i] > n_vert ||
        child[i] < 1 || child[i] > n_vert) {
      stop("Invalid tree: vertices must be numbered from 1 to "
           "(number of edges + 1)");
    }
    if (parent[i] == parent[0]) {
      ++root_children;
    }
    n_below[parent[i]] += n_below[child[i]] + is_out[child[i]];
  }
  
  int ancestor = n_vert;
  while (ancestor && n_below[ancestor] != n_out) {
    --ancestor;
  }
  if (!ancestor) {
    stop("Invalid tree: outgroup tips have no common ancestor");
  }
  int unrelated = parent[0];
  while (n_below[unrelated]) {
    ++unrelated;
  }
  
  return IntegerVector::create(ancestor, unrelated, root_children);
}
