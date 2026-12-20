#pragma once
#include "../graph.hpp"

namespace graph
{
inline bool Graph::is_forest() const
{
    undirected();
    detail::DSU d(n);
    for (auto e : es)
        if (!d.join(e.u, e.v))
            return false;
    return true;
}
inline bool Graph::is_tree() const
{
    undirected();
    return size() == n - 1 && is_forest();
}

inline List Graph::partition() const
{
    undirected();
    List side(n + 1, -1);
    for (int s = 1; s <= n; ++s)
        if (side[s] < 0)
        {
            std::queue<int> q;
            q.push(s);
            side[s] = 0;
            while (!q.empty())
            {
                int u = q.front();
                q.pop();
                for (auto a : adj[u])
                {
                    if (side[a.to] == side[u])
                        return {};
                    if (side[a.to] < 0)
                    {
                        side[a.to] = 1 - side[u];
                        q.push(a.to);
                    }
                }
            }
        }
    return side;
}
inline bool Graph::is_bipartite() const
{
    return !partition().empty();
}

inline Cuts Graph::tarjan() const
{
    undirected();
    Cuts result;
    List tin(n + 1), low(n + 1), stack, stamp(n + 1, -1);
    int time = 0;
    auto emit = [&](int stop) {
        Block b;
        int tag = result.blocks.size();
        do
        {
            int id = stack.back();
            stack.pop_back();
            b.edges.push_back(id);
            for (int v : {es[id].u, es[id].v})
                if (stamp[v] != tag)
                {
                    stamp[v] = tag;
                    b.vertices.push_back(v);
                }
        } while (b.edges.back() != stop);
        result.blocks.push_back(std::move(b));
    };
    for (int i = 0; i < size(); ++i)
        if (es[i].u == es[i].v)
            result.blocks.push_back({{es[i].u}, {i}});
    std::function<void(int, int)> dfs = [&](int u, int parent_edge) {
        tin[u] = low[u] = ++time;
        int children = 0;
        bool cut = false;
        for (auto [v, id] : adj[u])
        {
            // Skip only the tree edge. A parallel edge is a valid back edge.
            if (id == parent_edge || tin[v] >= tin[u])
                continue;
            stack.push_back(id);
            if (tin[v])
                low[u] = std::min(low[u], tin[v]);
            else
            {
                ++children;
                dfs(v, id);
                low[u] = std::min(low[u], low[v]);
                if (low[v] > tin[u])
                    result.bridges.push_back(id);
                if (low[v] >= tin[u])
                {
                    cut = parent_edge != -1 || children > 1;
                    emit(id);
                }
            }
        }
        if (cut)
            result.points.push_back(u);
        if (adj[u].empty())
            result.blocks.push_back({{u}, {}});
    };
    for (int i = 1; i <= n; ++i)
        if (!tin[i])
            dfs(i, -1);
    return result;
}

inline std::vector<List> Graph::scc() const
{
    std::vector<List> result;
    List tin(n + 1), low(n + 1), active(n + 1), stack;
    int time = 0;
    std::function<void(int)> dfs = [&](int u) {
        tin[u] = low[u] = ++time;
        stack.push_back(u);
        active[u] = 1;
        for (auto a : adj[u])
        {
            int v = a.to;
            if (!tin[v])
            {
                dfs(v);
                low[u] = std::min(low[u], low[v]);
            }
            else if (active[v])
                low[u] = std::min(low[u], tin[v]);
        }
        if (low[u] == tin[u])
        {
            List component;
            do
            {
                int v = stack.back();
                stack.pop_back();
                active[v] = 0;
                component.push_back(v);
            } while (component.back() != u);
            result.push_back(std::move(component));
        }
    };
    for (int u = 1; u <= n; ++u)
        if (!tin[u])
            dfs(u);
    return result;
}

inline std::optional<std::vector<std::pair<int, int>>> Graph::strong_orientation() const
{
    undirected();
    if (!n || !tarjan().bridges.empty())
        return std::nullopt;
    std::vector<std::pair<int, int>> dir(size());
    List seen(n + 1);
    // Tree edges go down, every other edge goes back to an ancestor.
    std::function<void(int)> dfs = [&](int u) {
        seen[u] = 1;
        for (auto [v, id] : adj[u])
            if (!dir[id].first)
            {
                dir[id] = {u, v};
                if (!seen[v])
                    dfs(v);
            }
    };
    dfs(1);
    if (std::count(seen.begin(), seen.end(), 1) != n)
        return std::nullopt;
    return dir;
}
} // namespace graph
