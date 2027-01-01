#include <Rcpp/Lightest>
#include <algorithm> /* for std::min, min_element */
#include <vector>
#include "ape_reorder.h"
using namespace Rcpp;

static void check_lengths(const IntegerVector& n_tips,
                          const IntegerVector& parent,
                          const IntegerVector& child,
                          const IntegerVector& n_edges) {
  if (n_tips.size() != 1 || n_edges.size() != 1 || n_edges[0] < 0 ||
      parent.size() != n_edges[0] || child.size() != n_edges[0]) {
    stop("`nEdge` must match the length of `parent` and `child`");
  }
  if (n_tips[0] < 1 || n_tips[0] > n_edges[0]) {
    stop("`nTip` must be between 1 and the number of edges");
  }
}

static inline void check_vertices(const int parent, const int child,
                                  const int n_tip, const int n_edge) {
  if (parent <= n_tip || parent > n_edge + 1 ||
      child < 1 || child > n_edge + 1) {
    stop("Invalid tree: vertices must be numbered from 1 to "
         "(number of edges + 1), with leaves first");
  }
}

[[noreturn]] static void stop_too_many_parents(const int vertex) {
  stop("Invalid tree: vertex %d has too many parents", vertex);
}

// ape's pruningwise algorithm assumes that edges form a tree whose root is
// numbered n_tip + 1, and may crash or loop forever if they do not.
static void check_tree(const IntegerVector& n_tips, const IntegerVector& parent,
                       const IntegerVector& child, const IntegerVector& n_edges) {
  check_lengths(n_tips, parent, child, n_edges);
  const int n_edge = n_edges[0];
  const int n_vert = n_edge + 1;
  const int n_tip = n_tips[0];
  const int root = n_tip + 1;
  
  std::vector<int> parent_of(n_vert + 1);
  for (int i = 0; i != n_edge; ++i) {
    check_vertices(parent[i], child[i], n_tip, n_edge);
    if (child[i] == root || parent_of[child[i]]) {
      stop_too_many_parents(child[i]);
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

// Edge order in which ape::reorder.phylo() would list the edges of a tree.
// Written without recursion, which overflows the C stack on deep trees, and with
// storage linear in the number of edges.
//
// Edges are only followed from the root, and no vertex is entered twice, so
// this ends whatever the input; it visits every edge only if they form a tree.
// [[Rcpp::export]]
IntegerVector ape_neworder_phylo(IntegerVector n_tips, IntegerVector parent,
                                 IntegerVector child, IntegerVector n_edges,
                                 IntegerVector order) {
  check_lengths(n_tips, parent, child, n_edges);
  if (order.size() != 1 || (order[0] != 1 && order[0] != 2)) {
    stop("`whichwise` must be 1 (cladewise) or 2 (postorder)");
  }
  const int n_edge = n_edges[0];
  const int n_tip = n_tips[0];
  const int root = n_tip + 1;
  const int* parent_of = parent.begin();
  const int* child_of = child.begin();
  
  // Edges leading from `node` are linked in order: first[node], next[edge]...
  constexpr int none = -1;
  std::vector<int> first(n_edge + 2, none);
  std::vector<int> next(n_edge);
  std::vector<char> has_parent(n_edge + 2);
  for (int i = n_edge; i--; ) {
    const int pa = parent_of[i];
    const int ch = child_of[i];
    check_vertices(pa, ch, n_tip, n_edge);
    if (has_parent[ch] || ch == root) {
      stop_too_many_parents(ch);
    }
    has_parent[ch] = 1;
    next[i] = first[pa];
    first[pa] = i;
  }
  
  IntegerVector ret(n_edge);
  int* neworder = ret.begin();
  int visited = 0;
  std::vector<int> todo; // Edges whose later siblings are yet to be visited
  todo.reserve(64);
  
  if (order[0] == 1) {
    for (int edge = first[root]; ; ) {
      if (edge == none) {
        if (todo.empty()) break;
        edge = next[todo.back()];
        todo.pop_back();
        continue;
      }
      neworder[visited++] = edge + 1;
      const int below = first[child_of[edge]];
      if (below == none) {
        edge = next[edge];
      } else {
        todo.push_back(edge);
        edge = below;
      }
    }
  } else {
    // List nodes in cladewise order, filling the result from its end
    int node = root;
    int edge = none;
    for (;;) {
      if (node) {
        int n_child = 0;
        for (int i = first[node]; i != none; i = next[i]) {
          ++n_child;
        }
        visited += n_child;
        int position = n_edge - visited;
        for (int i = first[node]; i != none; i = next[i]) {
          neworder[position++] = i + 1;
        }
        edge = first[node];
        node = 0;
      }
      while (edge != none && first[child_of[edge]] == none) {
        edge = next[edge];
      }
      if (edge != none) {
        node = child_of[edge];
        todo.push_back(edge);
      } else if (todo.empty()) {
        break;
      } else {
        edge = next[todo.back()];
        todo.pop_back();
      }
    }
  }
  
  if (visited != n_edge) {
    stop("Invalid tree: edges form a cycle");
  }
  return ret;
}

// [[Rcpp::export]]
IntegerVector ape_neworder_pruningwise(
    IntegerVector n_tips, IntegerVector n_node, 
    IntegerVector parent, IntegerVector child,
    IntegerVector n_edges) {
  check_tree(n_tips, parent, child, n_edges);
  if (n_node.size() != 1 || n_node[0] != n_edges[0] - n_tips[0] + 1) {
    stop("`nNode` must match the number of internal nodes");
  }
  IntegerVector neworder(n_edges[0]);
  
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

// Quickly recognize a tree in which each node has a higher number than its
// parent, as in trees numbered by TreeTools or ape. Edges may be in any order,
// but the root must be the parent in the first edge (as in preorder) or the
// last (as in postorder).
//
// If no vertex has two parents, none leads to the root, and paths rootwards
// always reach a lower-numbered node, then each path must end at the root.
//
// Returns false if `edge` may or may not be a tree.
static bool is_ascending_tree(const IntegerMatrix& edge) {
  const int n_edge = edge.nrow();
  const int n_vert = n_edge + 1;
  const int* parent = edge.begin();
  const int* child = parent + n_edge;
  const int root = std::min(parent[0], parent[n_edge - 1]);
  if (root < 2) {
    return false;
  }
  
  std::vector<char> has_parent(n_vert + 1);
  for (int i = 0; i != n_edge; ++i) {
    const int pa = parent[i];
    const int ch = child[i];
    if (pa < root || pa > n_vert || ch < 1 || ch > n_vert || has_parent[ch] ||
        (ch >= root && ch <= pa)) {
      return false;
    }
    has_parent[ch] = 1;
  }
  return true;
}

// Give an error if `edge` does not describe a tree. For use where edges are
// not to be rearranged, because a tree claims to be in the requested order.
// Accepts any order, and any numbering in which the root is the first node after
// the leaves.
// [[Rcpp::export(rng = false)]]
void check_edges(const IntegerMatrix edge) {
  const int n_edge = edge.nrow();
  if (edge.ncol() != 2) {
    stop("`edge` must have two columns");
  }
  if (!n_edge || is_ascending_tree(edge)) {
    return;
  }
  const IntegerVector parent = edge(_, 0);
  const IntegerVector child = edge(_, 1);
  const int n_tip = *std::min_element(parent.begin(), parent.end()) - 1;
  check_tree(IntegerVector::create(n_tip), parent, child,
             IntegerVector::create(n_edge));
}

// Are edges and nodes numbered exactly as preorder_edges_and_nodes() would
// number them?  Trees may be marked as being in preorder when they are not: if
// a tree is modified without being renumbered, for example, edges will still
// precede their descendants, but siblings may not be listed in sequence.
//
// Returns true only if `edge` is a valid tree.
// [[Rcpp::export(rng = false)]]
bool is_preorder(const IntegerMatrix edge) {
  const int n_edge = edge.nrow();
  if (edge.ncol() != 2) {
    stop("`edge` must have two columns");
  }
  if (!n_edge) {
    return true;
  }
  const int* parent = edge.begin();
  const int* child = parent + n_edge;
  const int root = parent[0];
  const int n_tip = root - 1;
  if (n_tip < 1 || n_tip > n_edge) {
    return false;
  }
  const int n_node = n_edge + 1 - n_tip;
  
  // Nodes are numbered from zero at the root; leaves, from one.
  std::vector<int> parent_of(n_node);
  std::vector<char> seen(n_tip + 1);
  int last_node = 0;
  int at = 0; // Node whose children are being listed
  for (int i = 0; i != n_edge; ++i) {
    const int pa = parent[i] - root;
    const int ch = child[i];
    if (pa != at) {
      // `at` has no more children: return to an ancestor.
      // A node with no children must not be left behind.
      if (pa < 0 || child[i - 1] >= root) {
        return false;
      }
      while (at > pa) {
        at = parent_of[at];
      }
      if (at != pa) {
        return false;
      }
    }
    if (ch >= root) {
      if (ch - root != ++last_node || last_node == n_node) {
        return false;
      }
      parent_of[last_node] = at;
      at = last_node;
    } else {
      if (ch < 1 || seen[ch]) {
        return false;
      }
      seen[ch] = 1;
    }
  }
  if (last_node != n_node - 1 || child[n_edge - 1] >= root) {
    return false;
  }
  
  // Siblings must be listed in order of their lowest-numbered leaf.
  // In reverse, each must therefore contain a lower leaf than those before it.
  std::vector<int>& lowest = parent_of;
  std::fill(lowest.begin(), lowest.end(), root);
  for (int i = n_edge; i--; ) {
    const int ch = child[i];
    const int leaf = ch < root ? ch : lowest[ch - root];
    int& lowest_sibling = lowest[parent[i] - root];
    if (leaf >= lowest_sibling) {
      return false;
    }
    lowest_sibling = leaf;
  }
  return true;
}
