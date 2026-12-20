#pragma once
#include <algorithm>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <queue>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace graph
{
using Weight = long long;
using List = std::vector<int>;
using Matrix = std::vector<std::vector<Weight>>;
inline constexpr Weight INF = std::numeric_limits<Weight>::max() / 4;
struct Edge
{
    int u, v;
    Weight w;
};
struct Arc
{
    int to, id;
};
struct Block
{
    List vertices, edges;
};
struct Cuts
{
    List points, bridges;
    std::vector<Block> blocks;
};
struct Trail
{
    List vertices, edges;
};
struct Route
{
    Weight cost;
    Trail trail;
};
struct Matching
{
    int size;
    List mate;
};
struct Forest
{
    Weight cost;
    List edges;
    int components;
};
struct Paths
{
    std::vector<Weight> dist;
    List parent, edge;
};
struct Flow
{
    Weight value;
    std::vector<Weight> flow;
    List source_side;
};

class Graph
{
    int n;
    bool directed;
    std::vector<Edge> es;
    std::vector<std::vector<Arc>> adj;
    void check(int u) const
    {
        if (u < 1 || u > n)
            throw std::out_of_range("vertex outside 1..n");
    }
    void undirected() const
    {
        if (directed)
            throw std::invalid_argument("requires undirected graph");
    }
    void nonnegative() const
    {
        for (auto e : es)
            if (e.w < 0)
                throw std::invalid_argument("negative weight");
    }
    void loopless() const
    {
        undirected();
        for (auto e : es)
            if (e.u == e.v)
                throw std::invalid_argument("loop");
    }
    List partition() const;
    int euler_start() const;
    Flow max_flow(int s, int t, bool layered) const;
    Paths heap_paths(int s, const std::vector<Weight> &potential) const;

  public:
    explicit Graph(int vertices, bool is_directed = false) : n(vertices), directed(is_directed)
    {
        if (n < 0)
            throw std::invalid_argument("negative order");
        adj.resize(static_cast<std::size_t>(n) + 1);
    }
    int order() const
    {
        return n;
    }
    int size() const
    {
        return static_cast<int>(es.size());
    }
    const std::vector<Edge> &edges() const
    {
        return es;
    }
    const std::vector<Arc> &neighbors(int u) const
    {
        check(u);
        return adj[u];
    }
    int add_edge(int u, int v, Weight w = 1)
    {
        check(u);
        check(v);
        if (w <= -INF || w >= INF)
            throw std::out_of_range("edge weight");
        int id = size();
        es.push_back({u, v, w});
        adj[u].push_back({v, id});
        if (!directed)
            adj[v].push_back({u, id});
        return id;
    }
    Cuts tarjan() const;
    std::vector<List> scc() const;
    bool is_tree() const;
    bool is_forest() const;
    bool is_bipartite() const;
    std::optional<std::vector<std::pair<int, int>>> strong_orientation() const;
    bool has_euler_trail() const
    {
        return euler_start() >= 0;
    }
    std::optional<Trail> fleury() const;
    std::optional<Trail> hierholzer() const;
    std::optional<Route> edmonds_johnson() const;
    Matching hungarian() const;
    Matching hopcroft_karp() const;
    Matching blossom() const;
    Forest prim() const;
    Forest kruskal() const;
    Paths bfs(int s) const;
    std::optional<Paths> bellman_ford(int s) const;
    Paths dijkstra(int s) const;
    std::optional<Matrix> floyd_warshall() const;
    std::optional<Matrix> johnson() const;
    Flow ford_fulkerson(int s, int t) const
    {
        return max_flow(s, t, false);
    }
    Flow dinic(int s, int t) const
    {
        return max_flow(s, t, true);
    }
    std::optional<List> min_edge_cover() const;
    List approx_edge_dominating_set() const;
    List approx_vertex_cover() const;
    List approx_independent_set() const;
    List approx_dominating_set() const;
    List bipartite_edge_coloring() const;
    List misra_gries() const;
    bool dmp() const;
};
namespace detail
{
inline Weight sum(Weight a, Weight b)
{
    if (a + b >= INF || a + b <= -INF)
        throw std::overflow_error("graph weight outside (-INF,INF)");
    return a + b;
}
struct DSU
{
    List p;
    explicit DSU(int n) : p(n + 1, -1)
    {
    }
    int find(int x)
    {
        return p[x] < 0 ? x : p[x] = find(p[x]);
    }
    bool join(int x, int y)
    {
        x = find(x);
        y = find(y);
        if (x == y)
            return false;
        if (p[x] > p[y])
            std::swap(x, y);
        p[x] += p[y];
        p[y] = x;
        return true;
    }
};
} // namespace detail
} // namespace graph
#include "graph/coloring.hpp"
#include "graph/connectivity.hpp"
#include "graph/flow.hpp"
#include "graph/matching.hpp"
#include "graph/paths.hpp"
#include "graph/planarity.hpp"
#include "graph/routes.hpp"
