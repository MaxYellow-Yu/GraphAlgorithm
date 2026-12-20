#pragma once
#include "../graph.hpp"

namespace graph
{
inline int Graph::euler_start() const
{
    if (es.empty())
        return n ? 1 : 0;
    detail::DSU d(n);
    List balance(n + 1);
    for (auto e : es)
    {
        d.join(e.u, e.v);
        ++balance[e.u];
        --balance[e.v];
    }
    int start = es.front().u, plus = 0, minus = 0, odd = 0;
    for (auto e : es)
        if (d.find(e.u) != d.find(start))
            return -1;
    for (int u = 1; u <= n; ++u)
    {
        if (directed)
        {
            if (balance[u] == 1)
            {
                start = u;
                ++plus;
            }
            else if (balance[u] == -1)
                ++minus;
            else if (balance[u])
                return -1;
        }
        else if (adj[u].size() % 2)
        {
            ++odd;
            start = u;
        }
    }
    return plus > 1 || minus > 1 || odd > 2 ? -1 : start;
}
inline std::optional<Trail> Graph::hierholzer() const
{
    int s = euler_start();
    if (s < 0)
        return std::nullopt;
    Trail t;
    List used(size()), next(n + 1);
    std::vector<Arc> stack;
    if (s)
        stack.push_back({s, -1});
    while (!stack.empty())
    {
        auto [u, id] = stack.back();
        int &i = next[u];
        while (i < int(adj[u].size()) && used[adj[u][i].id])
            ++i;
        if (i < int(adj[u].size()))
        {
            Arc a = adj[u][i++];
            used[a.id] = 1;
            stack.push_back(a);
        }
        else
        {
            t.vertices.push_back(u);
            if (id >= 0)
                t.edges.push_back(id);
            stack.pop_back();
        }
    }
    std::reverse(t.vertices.begin(), t.vertices.end());
    std::reverse(t.edges.begin(), t.edges.end());
    return t;
}
inline std::optional<Trail> Graph::fleury() const
{
    undirected();
    int u = euler_start();
    if (u < 0)
        return std::nullopt;
    Trail t;
    if (u)
        t.vertices.push_back(u);
    List used(size());
    for (int step = 0; step < size(); ++step)
    {
        Graph remaining(n);
        List original, bridge(size());
        for (int i = 0; i < size(); ++i)
            if (!used[i])
            {
                remaining.add_edge(es[i].u, es[i].v);
                original.push_back(i);
            }
        for (int i : remaining.tarjan().bridges)
            bridge[original[i]] = 1;
        Arc take{0, -1};
        for (auto a : adj[u])
            if (!used[a.id])
            {
                take = a;
                if (!bridge[a.id])
                    break;
            }
        used[take.id] = 1;
        u = take.to;
        t.edges.push_back(take.id);
        t.vertices.push_back(u);
    }
    return t;
}

#include "weighted_matching.inc"

inline std::optional<Route> Graph::edmonds_johnson() const
{
    undirected();
    nonnegative();
    Graph augmented = *this;
    List original(size()), odd;
    std::iota(original.begin(), original.end(), 0);
    Weight cost = 0;
    for (auto e : es)
        cost = detail::sum(cost, e.w);
    for (int u = 1; u <= n; ++u)
        if (adj[u].size() % 2)
            odd.push_back(u);
    int k = odd.size();
    if (k)
    {
        Matrix metric(k, std::vector<Weight>(k));
        for (int i = 0; i < k; ++i)
        {
            auto p = dijkstra(odd[i]);
            for (int j = 0; j < k; ++j)
            {
                metric[i][j] = p.dist[odd[j]];
                if (metric[i][j] == INF)
                    return std::nullopt;
            }
        }
        auto mate = detail::WeightedMatching(metric).solve();
        for (int i = 0; i < k; ++i)
            if (i < mate[i])
            {
                auto p = dijkstra(odd[i]);
                for (int v = odd[mate[i]]; v != odd[i]; v = p.parent[v])
                {
                    int id = p.edge[v];
                    auto e = es[id];
                    cost = detail::sum(cost, e.w);
                    augmented.add_edge(e.u, e.v, e.w);
                    original.push_back(id);
                }
            }
    }
    auto trail = augmented.hierholzer();
    if (!trail)
        return std::nullopt;
    for (int &id : trail->edges)
        id = original[id];
    return Route{cost, std::move(*trail)};
}
} // namespace graph
