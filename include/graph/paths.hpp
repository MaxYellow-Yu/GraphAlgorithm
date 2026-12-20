#pragma once
#include "../graph.hpp"

namespace graph
{
inline Forest Graph::kruskal() const
{
    undirected();
    detail::DSU d(n);
    Forest f{0, {}, n};
    List ids(size());
    std::iota(ids.begin(), ids.end(), 0);
    std::sort(ids.begin(), ids.end(), [&](int a, int b) { return es[a].w < es[b].w; });
    for (int i : ids)
        if (d.join(es[i].u, es[i].v))
        {
            f.cost = detail::sum(f.cost, es[i].w);
            f.edges.push_back(i);
            --f.components;
        }
    return f;
}

inline Forest Graph::prim() const
{
    undirected();
    Forest f{0, {}, 0};
    List seen(n + 1);
    using Item = std::tuple<Weight, int, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
    for (int s = 1; s <= n; ++s)
        if (!seen[s])
        {
            ++f.components;
            q.emplace(0, s, -1);
            while (!q.empty())
            {
                auto [w, u, id] = q.top();
                q.pop();
                if (seen[u])
                    continue;
                seen[u] = 1;
                f.cost = detail::sum(f.cost, w);
                if (id >= 0)
                    f.edges.push_back(id);
                for (auto a : adj[u])
                    if (!seen[a.to])
                        q.emplace(es[a.id].w, a.to, a.id);
            }
        }
    return f;
}

namespace detail
{
inline Paths initial(int n, int s)
{
    Paths p{std::vector<Weight>(n + 1, INF), List(n + 1), List(n + 1, -1)};
    p.dist[s] = 0;
    return p;
}
inline bool relax(Paths &p, int u, Arc a, Weight w)
{
    Weight d = sum(p.dist[u], w);
    int v = a.to;
    if (d >= p.dist[v])
        return false;
    p.dist[v] = d;
    p.parent[v] = u;
    p.edge[v] = a.id;
    return true;
}
} // namespace detail

inline Paths Graph::bfs(int s) const
{
    check(s);
    auto p = detail::initial(n, s);
    std::queue<int> q;
    q.push(s);
    while (!q.empty())
    {
        int u = q.front();
        q.pop();
        for (auto a : adj[u])
            if (detail::relax(p, u, a, 1))
                q.push(a.to);
    }
    return p;
}

inline std::optional<Paths> Graph::bellman_ford(int s) const
{
    check(s);
    auto p = detail::initial(n, s);
    for (int i = 1; i <= n; ++i)
    {
        bool changed = false;
        for (int u = 1; u <= n; ++u)
            if (p.dist[u] != INF)
                for (auto a : adj[u])
                    if (detail::relax(p, u, a, es[a.id].w))
                        changed = true;
        if (!changed)
            break;
        if (i == n)
            return std::nullopt;
    }
    return p;
}

inline Paths Graph::heap_paths(int s, const std::vector<Weight> &h) const
{
    auto p = detail::initial(n, s);
    using Item = std::pair<Weight, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> q;
    q.emplace(0, s);
    while (!q.empty())
    {
        auto [d, u] = q.top();
        q.pop();
        if (d != p.dist[u])
            continue;
        for (auto a : adj[u])
        {
            Weight w = detail::sum(es[a.id].w, h[u] - h[a.to]);
            if (detail::relax(p, u, a, w))
                q.emplace(p.dist[a.to], a.to);
        }
    }
    return p;
}
inline Paths Graph::dijkstra(int s) const
{
    check(s);
    nonnegative();
    return heap_paths(s, std::vector<Weight>(n + 1));
}
inline std::optional<Matrix> Graph::floyd_warshall() const
{
    Matrix d(n + 1, std::vector<Weight>(n + 1, INF));
    for (int u = 1; u <= n; ++u)
    {
        d[u][u] = 0;
        for (auto a : adj[u])
            d[u][a.to] = std::min(d[u][a.to], es[a.id].w);
    }
    for (int k = 1; k <= n; ++k)
    {
        if (d[k][k] < 0)
            return std::nullopt;
        for (int u = 1; u <= n; ++u)
            if (d[u][k] != INF)
                for (int v = 1; v <= n; ++v)
                    if (d[k][v] != INF)
                        d[u][v] = std::min(d[u][v], detail::sum(d[u][k], d[k][v]));
    }
    return d;
}
inline std::optional<Matrix> Graph::johnson() const
{
    // A zero-cost super-source reaches every component.
    Graph g(n + 1, true);
    for (int u = 1; u <= n; ++u)
    {
        g.add_edge(n + 1, u, 0);
        for (auto a : adj[u])
            g.add_edge(u, a.to, es[a.id].w);
    }
    auto potential = g.bellman_ford(n + 1);
    if (!potential)
        return std::nullopt;
    const auto &h = potential->dist;
    Matrix d(n + 1);
    d[0].assign(n + 1, INF);
    for (int u = 1; u <= n; ++u)
    {
        d[u] = heap_paths(u, h).dist;
        for (int v = 1; v <= n; ++v)
            if (d[u][v] != INF)
                d[u][v] = detail::sum(d[u][v], h[v] - h[u]);
    }
    return d;
}
} // namespace graph
