#pragma once
#include "../graph.hpp"

namespace graph
{
namespace detail
{
// Store only left vertices. Their previous mates recover the intervening
// right vertices when we flip the path from the free endpoint back to root.
class AlternatingPath
{
    struct Frame
    {
        int u, next;
    };
    std::vector<Frame> stack;

  public:
    template <class Accept, class Exhausted>
    bool augment(const GraphView &g, int root, List &mate, Accept accept, Exhausted exhausted)
    {
        stack.clear();
        stack.push_back({root, 0});
        while (!stack.empty())
        {
            auto &f = stack.back();
            if (f.next == g.degree(f.u))
            {
                exhausted(f.u);
                stack.pop_back();
                continue;
            }
            int v = g.arc(f.u, f.next++).to;
            if (!accept(f.u, v))
                continue;
            if (mate[v])
            {
                stack.push_back({mate[v], 0});
                continue;
            }
            for (auto it = stack.rbegin(); it != stack.rend(); ++it)
            {
                int u = it->u;
                int previous = mate[u];
                mate[u] = v;
                mate[v] = u;
                v = previous;
            }
            return true;
        }
        return false;
    }
};
} // namespace detail

inline Matching Graph::hungarian() const
{
    auto side = partition();
    if (side.empty())
        throw std::invalid_argument("not bipartite");
    Matching result{0, List(n + 1)};
    auto &mate = result.mate;
    List seen(n + 1);
    int stamp = 0;
    detail::AlternatingPath path;
    auto accept = [&](int, int v) {
        if (seen[v] == stamp)
            return false;
        seen[v] = stamp;
        return true;
    };
    for (int u = 1; u <= n; ++u)
        if (!side[u])
        {
            ++stamp;
            if (path.augment(*this, u, mate, accept, [](int) {}))
                ++result.size;
        }
    return result;
}

inline Matching Graph::hopcroft_karp() const
{
    auto side = partition();
    if (side.empty())
        throw std::invalid_argument("not bipartite");
    Matching result{0, List(n + 1)};
    auto &mate = result.mate;
    List dist(n + 1);
    // Vertex zero stands for the free right endpoint of an augmenting path.
    auto layer = [&]() {
        std::queue<int> q;
        std::fill(dist.begin(), dist.end(), n + 1);
        for (int u = 1; u <= n; ++u)
            if (!side[u] && !mate[u])
            {
                dist[u] = 0;
                q.push(u);
            }
        while (!q.empty())
        {
            int u = q.front();
            q.pop();
            if (dist[u] >= dist[0])
                continue;
            for (auto a : adj[u])
            {
                int w = mate[a.to];
                if (dist[w] == n + 1)
                {
                    dist[w] = dist[u] + 1;
                    q.push(w);
                }
            }
        }
        return dist[0] <= n;
    };
    detail::AlternatingPath path;
    auto accept = [&](int u, int v) { return dist[mate[v]] == dist[u] + 1; };
    auto exhausted = [&](int u) { dist[u] = n + 1; };
    while (layer())
        for (int u = 1; u <= n; ++u)
            if (!side[u] && !mate[u] && path.augment(*this, u, mate, accept, exhausted))
                ++result.size;
    return result;
}

inline Matching Graph::blossom() const
{
    undirected();
    Matching result{0, List(n + 1)};
    auto &mate = result.mate;
    auto search = [&](int root) {
        List base(n + 1), parent(n + 1), outer(n + 1);
        std::iota(base.begin(), base.end(), 0);
        std::queue<int> q;
        q.push(root);
        outer[root] = 1;
        auto contract = [&](int x, int y) {
            List ancestors(n + 1), inside(n + 1);
            int b = base[x];
            while (true)
            {
                ancestors[b] = 1;
                if (!mate[b])
                    break;
                b = base[parent[mate[b]]];
            }
            b = base[y];
            while (!ancestors[b])
                b = base[parent[mate[b]]];
            // Reverse forest links on both arms so augmentation can lift the cycle.
            auto mark = [&](int u, int child) {
                while (base[u] != b)
                {
                    inside[base[u]] = inside[base[mate[u]]] = 1;
                    parent[u] = child;
                    child = mate[u];
                    u = parent[child];
                }
            };
            mark(x, y);
            mark(y, x);
            for (int u = 1; u <= n; ++u)
                if (inside[base[u]])
                {
                    base[u] = b;
                    if (!outer[u])
                    {
                        outer[u] = 1;
                        q.push(u);
                    }
                }
        };
        while (!q.empty())
        {
            int u = q.front();
            q.pop();
            for (auto a : adj[u])
            {
                int v = a.to;
                if (base[u] == base[v] || mate[u] == v)
                    continue;
                if (outer[v])
                    contract(u, v);
                else if (!parent[v])
                {
                    parent[v] = u;
                    if (!mate[v])
                    {
                        while (v)
                        {
                            int p = parent[v], next = mate[p];
                            mate[v] = p;
                            mate[p] = v;
                            v = next;
                        }
                        return true;
                    }
                    outer[mate[v]] = 1;
                    q.push(mate[v]);
                }
            }
        }
        return false;
    };
    for (int u = 1; u <= n; ++u)
        if (!mate[u] && search(u))
            ++result.size;
    return result;
}

inline std::optional<List> Graph::min_edge_cover() const
{
    undirected();
    List cover;
    auto mate = blossom().mate;
    for (int u = 1; u <= n; ++u)
    {
        if (adj[u].empty())
            return std::nullopt;
        if (!mate[u])
            cover.push_back(adj[u].front().id);
        else if (u < mate[u])
            for (auto a : adj[u])
                if (a.to == mate[u])
                {
                    cover.push_back(a.id);
                    break;
                }
    }
    return cover;
}
inline List Graph::approx_edge_dominating_set() const
{
    loopless();
    List used(n + 1), ids;
    for (int i = 0; i < size(); ++i)
    {
        auto e = es[i];
        if (!used[e.u] && !used[e.v])
        {
            used[e.u] = used[e.v] = 1;
            ids.push_back(i);
        }
    }
    return ids;
}
inline List Graph::approx_vertex_cover() const
{
    List cover;
    for (int i : approx_edge_dominating_set())
    {
        cover.push_back(es[i].u);
        cover.push_back(es[i].v);
    }
    return cover;
}
inline List Graph::approx_independent_set() const
{
    loopless();
    List chosen, removed(n + 1), degree(n + 1);
    for (int u = 1; u <= n; ++u)
        degree[u] = adj[u].size();
    auto remove = [&](int u) {
        if (removed[u])
            return;
        removed[u] = 1;
        for (auto a : adj[u])
            --degree[a.to];
    };
    while (true)
    {
        int best = 0;
        for (int u = 1; u <= n; ++u)
            if (!removed[u] && (!best || degree[u] < degree[best]))
                best = u;
        if (!best)
            return chosen;
        chosen.push_back(best);
        remove(best);
        for (auto a : adj[best])
            remove(a.to);
    }
}
inline List Graph::approx_dominating_set() const
{
    loopless();
    List chosen, covered(n + 1), stamp(n + 1);
    std::vector<List> closed(n + 1);
    for (int u = 1; u <= n; ++u)
    {
        closed[u].push_back(u);
        for (auto a : adj[u])
            if (stamp[a.to] != u)
            {
                stamp[a.to] = u;
                closed[u].push_back(a.to);
            }
    }
    while (true)
    {
        int best = 0, gain = 0;
        for (int u = 1; u <= n; ++u)
        {
            int count = 0;
            for (int v : closed[u])
                count += !covered[v];
            if (count > gain)
            {
                gain = count;
                best = u;
            }
        }
        if (!best)
            return chosen;
        chosen.push_back(best);
        for (int v : closed[best])
            covered[v] = 1;
    }
}
} // namespace graph
