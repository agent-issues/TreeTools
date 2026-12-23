#ifndef TreeTools_renumber_tree_
#define TreeTools_renumber_tree_

#include <array>
#include <cstdint> /* for uint32_t */
#include <cstdio>
#include <cstdlib> /* for calloc */
#include <memory> /* for unique_ptr */
#include <stack> /* for stack */
#include <stdexcept> /* for errors */
#include <utility> /* for pair */
#include <vector>
#include <Rcpp/Lightest>
#include "assert.h" /* for ASSERT */
#include "types.h"

namespace TreeTools {

inline void swap(int32 *a, int32 *b) {
  const int32 temp = *a;
  *a = *b;
  *b = temp;
}

inline void insertion_sort_by_smallest(int32* arr, const int32 arr_len,
                                       const int32* sort_by) {
  ASSERT(arr_len > 0);
  switch (arr_len) {
  case 1: return;
  case 2:
    if (sort_by[arr[0]] > sort_by[arr[1]]) {
      swap(&arr[0], &arr[1]);
    }
    return;
  }
  std::sort(arr, arr + arr_len, [&](int32 a, int32 b) {
    return sort_by[a] < sort_by[b];
  });
}

struct TreeData {
  int32 n_edge;
  int32 node_limit;
  
  std::vector<int32> memory_block;
  
  int32* parent_of;
  int32* n_children;
  int32* smallest_desc;
  int32* children_start_idx;
  int32* children_data;
  
  TreeData(int32 num_edges)
    : n_edge(num_edges),
      node_limit(num_edges + 2),
      memory_block(
        node_limit + // parent_of
          node_limit + // n_children
          node_limit + // smallest_desc
          node_limit + // children_start_idx
          n_edge,      // children_data
          0)
  {
    auto it = memory_block.begin();
    parent_of = &*it; it += node_limit;
    n_children = &*it; it += node_limit;
    smallest_desc = &*it; it += node_limit;
    children_start_idx = &*it; it += node_limit;
    children_data = &*it;
  }
};

// Kept out of line so that error handling doesn't slow the loops that check edges
[[noreturn]] inline void stop_bad_vertex() {
  Rcpp::stop("Invalid tree: vertices must be numbered from 1 to "
             "(number of edges + 1)");
}

[[noreturn]] inline void stop_two_parents(const int32 child) {
  Rcpp::stop("Invalid tree: vertex %d has more than one parent", child);
}

inline bool is_vertex(const int32 i, const int32 node_limit) {
  // Subtract as unsigned: zero and negative values wrap to large numbers
  return static_cast<uint32_t>(i) - 1U < static_cast<uint32_t>(node_limit) - 1U;
}

// A tree with n edges has n + 1 vertices, all but the root with one parent.
// If any vertex has two parents, then more than one must have none.
// Together with check_connected(), this establishes that the edges form a tree.
inline void check_single_root(const int32 n_root, const int* child,
                              const int32 n_edge) {
  if (n_root == 1) {
    return;
  }
  std::vector<char> seen(n_edge + 2);
  for (int32 i = 0; i < n_edge; ++i) {
    if (seen[child[i]]) {
      stop_two_parents(child[i]);
    }
    seen[child[i]] = 1;
  }
}

// Edges that a traversal from the root doesn't reach must form a cycle.
inline void check_connected(const TreeData& data, const int32 edges_visited) {
  if (edges_visited != data.n_edge) {
    Rcpp::stop("Invalid tree: not all edges are connected to the root");
  }
}

struct Frame {
  int32 node;
  int32 parent_label;
  int32 child_index;
  int32 child_count;
  const int32* node_children;
};

struct PreorderState {
  TreeData& data;
  int32 next_edge;
  int32 next_label;
  int32 n_tip;
  int32 root_node;
  int* ret_parent;
  int* ret_child;
  
  PreorderState(TreeData& d, int32 nt, int32 rn, Rcpp::IntegerMatrix& edges)
    : data(d), next_edge(0), next_label(nt + 2), n_tip(nt),
      root_node(rn), ret_parent(edges.begin()),
      ret_child(edges.begin() + d.n_edge) {}
};

template<bool HasWeights>
inline void traverse_preorder(PreorderState& state,
                              const double* wt_above = nullptr,
                              double* ret_weights = nullptr) {
  // Use a fixed-size stack for most trees to avoid heap allocation
  constexpr size_t STACK_SIZE = 128;
  std::array<Frame, STACK_SIZE> fast_stack;
  std::vector<Frame> heap_stack;
  
  size_t stack_pos = 0;
  bool use_heap = false;
  
  auto push_frame = [&](const Frame& f) {
    if (stack_pos < STACK_SIZE && !use_heap) {
      fast_stack[stack_pos++] = f;
    } else {
      if (!use_heap) {
        // Migrate to heap
        heap_stack.reserve(STACK_SIZE * 2);
        for (size_t i = 0; i < stack_pos; ++i) {
          heap_stack.push_back(fast_stack[i]);
        }
        use_heap = true;
      }
      heap_stack.push_back(f);
    }
  };
  
  auto pop_frame = [&]() -> Frame& {
    return use_heap ? heap_stack.back() : fast_stack[stack_pos - 1];
  };
  
  auto pop = [&]() {
    if (use_heap) {
      heap_stack.pop_back();
    } else {
      --stack_pos;
    }
  };
  
  auto empty = [&]() {
    return use_heap ? heap_stack.empty() : stack_pos == 0;
  };
  
  // Local copies spare the compiler from reloading members after each write
  const int32* const n_children = state.data.n_children;
  const int32* const children_start_idx = state.data.children_start_idx;
  const int32* const children_data = state.data.children_data;
  int* const ret_parent = state.ret_parent;
  int* const ret_child = state.ret_child;
  int32 next_edge = state.next_edge;
  int32 next_label = state.next_label;
  
  // Initialize with root
  int32 child_count = n_children[state.root_node];
  if (child_count > 0) {
    push_frame({state.root_node, state.n_tip + 1, 0, child_count,
               children_data + 
                 children_start_idx[state.root_node]});
  }
  
  while (!empty()) {
    Frame& top = pop_frame();
    
    if (top.child_index == top.child_count) {
      pop();
      continue;
    }
    
    int32 child_node = top.node_children[top.child_index];
    
    ret_parent[next_edge] = top.parent_label;
    
    if constexpr (HasWeights) {
      ret_weights[next_edge] = wt_above[child_node];
    }
    
    if (n_children[child_node] == 0) {
      // Leaf node
      ret_child[next_edge] = child_node;
      ++next_edge;
      ++top.child_index;
    } else {
      // Internal node
      int32 child_label = next_label++;
      ret_child[next_edge] = child_label;
      ++next_edge;
      ++top.child_index;
      
      push_frame({child_node, child_label, 0, n_children[child_node],
                 children_data + children_start_idx[child_node]});
    }
  }
  
  state.next_edge = next_edge;
  state.next_label = next_label;
}

// Separate functions to avoid template bloat in the setup code
// There's scope for less repetition, but not, it seems, without incurring
// a slowdown -- see https://github.com/ms609/TreeTools/pull/205
inline Rcpp::IntegerMatrix preorder_unweighted_impl(
    const Rcpp::IntegerVector& parent,
    const Rcpp::IntegerVector& child) {
  
  const int32 n_edge = parent.length();
  if (child.length() != n_edge) {
    Rcpp::stop("Length of parent and child must match");
  }
  
  const int* parent_ptr = parent.begin();
  const int* child_ptr = child.begin();
  TreeData data(n_edge);
  // Local copies spare the compiler from reloading members after each write
  const int32 node_limit = data.node_limit;
  int32* const parent_of = data.parent_of;
  int32* const n_children = data.n_children;
  int32* const smallest_desc = data.smallest_desc;
  int32* const children_start_idx = data.children_start_idx;
  int32* const children_data = data.children_data;
  int32 root_node = 0;
  int32 n_tip = 0;
  
  for (int32 i = n_edge; i--; ) {
    const int32 child_i = child_ptr[i];
    const int32 parent_i = parent_ptr[i];
    if (!is_vertex(parent_i, node_limit) || !is_vertex(child_i, node_limit)) {
      stop_bad_vertex();
    }
    parent_of[child_i] = parent_i;
    ++n_children[parent_i];
  }
  
  int32 n_root = 0;
  int32 current_idx = 0;
  for (int32 i = 1; i < node_limit; i++) {
    if (!parent_of[i]) {
      root_node = i;
      ++n_root;
    }
    if (!n_children[i]) {
      ++n_tip;
    } else {
      children_start_idx[i] = current_idx;
      current_idx += n_children[i];
    }
  }
  
  check_single_root(n_root, child_ptr, n_edge);
  
  for (int32 tip = 1; tip < n_tip + 1; ++tip) {
    smallest_desc[tip] = tip;
    int32 parent_node = parent_of[tip];
    while (parent_node && !smallest_desc[parent_node]) {
      smallest_desc[parent_node] = tip;
      parent_node = parent_of[parent_node];
    }
  }
  
  std::fill(n_children, n_children + node_limit, 0);
  for (int32 i = 0; i < n_edge; ++i) {
    int32 p = parent_ptr[i];
    int32 insert_pos = children_start_idx[p] + n_children[p];
    children_data[insert_pos] = child_ptr[i];
    ++n_children[p];
  }
  
  for (int32 node = n_tip + 1; node < node_limit; ++node) {
    int32* node_children = children_data + children_start_idx[node];
    insertion_sort_by_smallest(node_children, n_children[node],
                               smallest_desc);
  }
  
  Rcpp::IntegerMatrix ret_edges(n_edge, 2);
  PreorderState state(data, n_tip, root_node, ret_edges);
  
  traverse_preorder<false>(state);
  check_connected(data, state.next_edge);
  
  return ret_edges;
}

inline std::pair<Rcpp::IntegerMatrix, Rcpp::NumericVector> preorder_weighted_impl(
    const Rcpp::IntegerVector& parent,
    const Rcpp::IntegerVector& child,
    const Rcpp::DoubleVector& weights) {
  
  const int32 n_edge = parent.length();
  if (child.length() != n_edge || weights.length() != n_edge) {
    Rcpp::stop("Length mismatch");
  }
  
  const int* parent_ptr = parent.begin();
  const int* child_ptr = child.begin();
  const double* weight_ptr = weights.begin();
  TreeData data(n_edge);
  // Local copies spare the compiler from reloading members after each write
  const int32 node_limit = data.node_limit;
  int32* const parent_of = data.parent_of;
  int32* const n_children = data.n_children;
  int32* const smallest_desc = data.smallest_desc;
  int32* const children_start_idx = data.children_start_idx;
  int32* const children_data = data.children_data;
  std::vector<double> wt_above_storage(node_limit);
  int32 root_node = 0;
  int32 n_tip = 0;
  
  // Setup with weights
  for (int32 i = n_edge; i--; ) {
    const int32 child_i = child_ptr[i];
    const int32 parent_i = parent_ptr[i];
    if (!is_vertex(parent_i, node_limit) || !is_vertex(child_i, node_limit)) {
      stop_bad_vertex();
    }
    parent_of[child_i] = parent_i;
    ++n_children[parent_i];
    wt_above_storage[child_i] = weight_ptr[i];
  }
  
  // ... rest of setup same as unweighted ...
  int32 n_root = 0;
  int32 current_idx = 0;
  for (int32 i = 1; i < node_limit; i++) {
    if (!parent_of[i]) {
      root_node = i;
      ++n_root;
    }
    if (!n_children[i]) {
      ++n_tip;
    } else {
      children_start_idx[i] = current_idx;
      current_idx += n_children[i];
    }
  }
  
  check_single_root(n_root, child_ptr, n_edge);
  
  for (int32 tip = 1; tip < n_tip + 1; ++tip) {
    smallest_desc[tip] = tip;
    int32 parent_node = parent_of[tip];
    while (parent_node && !smallest_desc[parent_node]) {
      smallest_desc[parent_node] = tip;
      parent_node = parent_of[parent_node];
    }
  }
  
  std::fill(n_children, n_children + node_limit, 0);
  for (int32 i = 0; i < n_edge; ++i) {
    int32 p = parent_ptr[i];
    int32 insert_pos = children_start_idx[p] + n_children[p];
    children_data[insert_pos] = child_ptr[i];
    ++n_children[p];
  }
  
  for (int32 node = n_tip + 1; node < node_limit; ++node) {
    int32* node_children = children_data + children_start_idx[node];
    insertion_sort_by_smallest(node_children, n_children[node],
                               smallest_desc);
  }
  
  Rcpp::IntegerMatrix ret_edges(n_edge, 2);
  Rcpp::NumericVector ret_weights(n_edge);
  PreorderState state(data, n_tip, root_node, ret_edges);
  
  traverse_preorder<true>(state, wt_above_storage.data(), ret_weights.begin());
  check_connected(data, state.next_edge);
  
  return std::make_pair(ret_edges, ret_weights);
}

// [[Rcpp::export]]
inline Rcpp::IntegerMatrix preorder_edges_and_nodes(
    const Rcpp::IntegerVector parent,
    const Rcpp::IntegerVector child) {
  return preorder_unweighted_impl(parent, child);
}

// [[Rcpp::export]]
inline Rcpp::List preorder_weighted(
    const Rcpp::IntegerVector& parent,
    const Rcpp::IntegerVector& child,
    const Rcpp::DoubleVector& weight) {
  
  auto result = preorder_weighted_impl(parent, child, weight);
  return Rcpp::List::create(
    Rcpp::Named("edge") = result.first,
    Rcpp::Named("edge.length") = result.second
  );
}

inline std::pair<Rcpp::IntegerMatrix, Rcpp::NumericVector> preorder_weighted_pair(
    const Rcpp::IntegerVector& parent,
    const Rcpp::IntegerVector& child,
    const Rcpp::DoubleVector& weights) {
  
  return preorder_weighted_impl(parent, child, weights);
}


  
  template <typename T, std::size_t StackSize>
  struct SmallBuffer {
    static_assert(std::is_trivial<T>::value,
                  "SmallBuffer requires a trivial type T");
    
    bool use_stack;
    std::array<T, StackSize> stack;
    T* heap;

    SmallBuffer(std::size_t needed)
      : use_stack(needed <= StackSize), heap(nullptr)
    {
      if (use_stack) {
        // zero only the number of elements we'll actually use
        std::memset(stack.data(), 0, needed * sizeof(T));
      } else {
        heap = static_cast<T*>(std::calloc(needed, sizeof(T)));
        if (!heap) throw std::bad_alloc{};
      }
    }
    
    ~SmallBuffer() {
      if (!use_stack) std::free(heap);
    }
    
    inline T* data() noexcept {
      return use_stack ? stack.data() : heap;
    }
  };
  
  // [[Rcpp::export]]
  inline Rcpp::IntegerVector postorder_order(const Rcpp::IntegerMatrix edge)
  {
    const int32 n_edge = edge.nrow();
    const int32 node_limit = n_edge + 1;
    
    if (long(6 * node_limit * sizeof(int32)) > 0.9999L * INTPTR_MAX) {
      Rcpp::stop("Tree too large for postorder_order. Try running 64-bit R?");
    }
    
    constexpr int32 STACK_THRESHOLD = 2048;
    SmallBuffer<int32, STACK_THRESHOLD> missing_children(node_limit + 1);
    
    const int* parent_of = edge.begin();
    const int* child_of = parent_of + n_edge;
    
    // Count children
    int32* mc = missing_children.data();
    for (int32 i = 0; i < n_edge; ++i) {
      const int32 parent = parent_of[i];
      if (!is_vertex(parent, node_limit + 1) ||
          !is_vertex(child_of[i], node_limit + 1)) {
        stop_bad_vertex();
      }
      ++mc[parent];
    }
    
    int32 found = 0;
    Rcpp::IntegerVector ret(n_edge);
    int* const order = ret.begin();
    
    // First pass. Edges whose child isn't yet ready are held, still in
    // decreasing sequence, at the start of `waiting`.
    SmallBuffer<int32, STACK_THRESHOLD> waiting_edges(n_edge);
    int32* const waiting = waiting_edges.data();
    int32 n_waiting = 0;
    for (int32 i = n_edge; i--;) {
      if (mc[child_of[i]]) {
        waiting[n_waiting++] = i;
      } else {
        --mc[parent_of[i]];
        order[found++] = i + 1;
      }
    }
    
    // Later passes visit only the edges that are still waiting
    while (n_waiting) {
      int32 still_waiting = 0;
      for (int32 j = 0; j < n_waiting; ++j) {
        const int32 i = waiting[j];
        if (mc[child_of[i]]) {
          waiting[still_waiting++] = i;
        } else {
          --mc[parent_of[i]];
          order[found++] = i + 1;
        }
      }
      if (still_waiting == n_waiting) {
        Rcpp::stop("Invalid tree: edges form a cycle");
      }
      n_waiting = still_waiting;
    }
    
    return ret;
  }
}

#endif
