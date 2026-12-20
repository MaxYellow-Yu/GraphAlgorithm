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

// Both operations use the same DFS. Orientation does not need the block stack.
inline bool Connectivity::lowlink(const GraphView &g, Cuts *cuts, Orientation *directions)
{
    if (g.is_directed())
        throw std::invalid_argument("requires undirected graph");
    const int n = g.order();
    List tin(n + 1), low(n + 1), stack, stamp;
    int time = 0;
    auto emit = [&](int stop) {
        Block b;
        int tag = static_cast<int>(cuts->blocks.size());
        do
        {
            int id = stack.back();
            stack.pop_back();
            b.edges.push_back(id);
            auto e = g.edge(id);
            for (int v : {e.u, e.v})
                if (stamp[v] != tag)
                {
                    stamp[v] = tag;
                    b.vertices.push_back(v);
                }
        } while (b.edges.back() != stop);
        cuts->blocks.push_back(std::move(b));
    };
    if (cuts)
    {
        stamp.assign(n + 1, -1);
        for (int i = 0; i < g.size(); ++i)
        {
            auto e = g.edge(i);
            if (e.u == e.v)
                cuts->blocks.push_back({{e.u}, {i}});
        }
    }
    struct Frame
    {
        int u, incoming;
        int next = 0, children = 0;
        bool cut = false;
    };
    std::vector<Frame> dfs;
    for (int root = 1; root <= n; ++root)
    {
        if (tin[root])
            continue;
        if (directions && root != 1)
            return false;
        tin[root] = low[root] = ++time;
        dfs.push_back({root, -1});
        while (!dfs.empty())
        {
            auto &f = dfs.back();
            int u = f.u;
            if (f.next < g.degree(u))
            {
                auto [v, id] = g.arc(u, f.next++);
                if (directions && !(*directions)[id].first)
                    (*directions)[id] = {u, v};
                // Skip the incoming edge, but retain parallel back edges.
                if (id == f.incoming || tin[v] >= tin[u])
                    continue;
                if (cuts)
                    stack.push_back(id);
                if (tin[v])
                    low[u] = std::min(low[u], tin[v]);
                else
                {
                    ++f.children;
                    tin[v] = low[v] = ++time;
                    dfs.push_back({v, id});
                }
                continue;
            }
            // Finish the child before propagating its lowlink to the parent.
            if (cuts && f.cut)
                cuts->points.push_back(u);
            if (cuts && !g.degree(u))
                cuts->blocks.push_back({{u}, {}});
            int id = f.incoming;
            dfs.pop_back();
            if (dfs.empty())
                continue;
            auto &parent = dfs.back();
            int p = parent.u;
            low[p] = std::min(low[p], low[u]);
            if (low[u] > tin[p])
            {
                if (directions)
                    return false;
                cuts->bridges.push_back(id);
            }
            if (cuts && low[u] >= tin[p])
            {
                parent.cut = parent.incoming != -1 || parent.children > 1;
                emit(id);
            }
        }
    }
    return n != 0;
}

inline Cuts Connectivity::tarjan(const GraphView &g)
{
    Cuts result;
    lowlink(g, &result, nullptr);
    return result;
}

inline std::optional<Orientation> Connectivity::strong_orientation(const GraphView &g)
{
    Orientation result(g.size());
    if (!lowlink(g, nullptr, &result))
        return std::nullopt;
    return result;
}

inline std::vector<List> Connectivity::scc(const GraphView &g)
{
    const int n = g.order();
    std::vector<List> result;
    // A finished DFS frame may still belong to an open component.
    List tin(n + 1), low(n + 1), active(n + 1), stack, next(n + 1), dfs;
    int time = 0;
    auto enter = [&](int u) {
        tin[u] = low[u] = ++time;
        stack.push_back(u);
        active[u] = 1;
        dfs.push_back(u);
    };
    for (int root = 1; root <= n; ++root)
    {
        if (tin[root])
            continue;
        enter(root);
        while (!dfs.empty())
        {
            int u = dfs.back();
            if (next[u] < g.degree(u))
            {
                int v = g.arc(u, next[u]++).to;
                if (!tin[v])
                    enter(v);
                else if (active[v])
                    low[u] = std::min(low[u], tin[v]);
                continue;
            }
            dfs.pop_back();
            if (!dfs.empty())
            {
                int p = dfs.back();
                low[p] = std::min(low[p], low[u]);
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
        }
    }
    return result;
}

inline Cuts Graph::tarjan() const
{
    return Connectivity::tarjan(*this);
}
inline std::vector<List> Graph::scc() const
{
    return Connectivity::scc(*this);
}
inline std::optional<Orientation> Graph::strong_orientation() const
{
    return Connectivity::strong_orientation(*this);
}
} // namespace graph
