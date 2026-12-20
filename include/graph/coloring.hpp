#pragma once
#include "../graph.hpp"

namespace graph
{
inline List Graph::bipartite_edge_coloring() const
{
    auto side = partition();
    if (side.empty())
        throw std::invalid_argument("not bipartite");
    if (!size())
        return {};
    // Complete both shores to a regular multigraph. Dummy edges get ids >= m.
    int delta = 0;
    List shore[2], degree(1), group(n + 1);
    for (int u = 1; u <= n; ++u)
        delta = std::max(delta, int(adj[u].size()));
    // Pack vertices on the same side before padding. Two consecutive
    // groups have total degree > delta, keeping the padded graph O(m).
    int order = 0;
    for (int u = 1; u <= n; ++u)
        if (!adj[u].empty())
        {
            auto &bins = shore[side[u]];
            if (bins.empty() || degree[bins.back()] + int(adj[u].size()) > delta)
            {
                bins.push_back(++order);
                degree.push_back(0);
            }
            group[u] = bins.back();
            degree[group[u]] += adj[u].size();
        }
    for (int i = 0; i < 2; ++i)
        while (shore[i].size() < shore[1 - i].size())
        {
            shore[i].push_back(++order);
            degree.push_back(0);
        }
    List side_of_vertex(order + 1);
    for (int u : shore[1])
        side_of_vertex[u] = 1;
    auto edges = es;
    int j = 0;
    for (auto &e : edges)
    {
        e.u = group[e.u];
        e.v = group[e.v];
    }
    for (int u : shore[0])
        while (degree[u] < delta)
        {
            while (degree[shore[1][j]] == delta)
                ++j;
            int v = shore[1][j];
            ++degree[u];
            ++degree[v];
            edges.push_back({u, v, 1});
        }
    List color(size());
    auto paint = [&](int id, int c) {
        if (id < size())
            color[id] = c;
    };
    std::function<void(const List &, int, int)> split = [&](const List &ids, int d, int first) {
        if (d == 1)
        {
            for (int id : ids)
                paint(id, first);
            return;
        }
        Graph sub(order);
        for (int id : ids)
            sub.add_edge(edges[id].u, edges[id].v);
        List left, right;
        if (d % 2)
        {
            auto mate = sub.hopcroft_karp().mate;
            for (int id : ids)
            {
                auto e = edges[id];
                if (mate[e.u] == e.v)
                {
                    paint(id, first);
                    mate[e.u] = mate[e.v] = 0;
                }
                else
                    left.push_back(id);
            }
            split(left, d - 1, first + 1);
        }
        else
        {
            // Each component has an even-length Euler circuit. Alternate its edges.
            List next(order + 1), used(ids.size()), stack;
            for (int s : shore[0])
            {
                stack.push_back(s);
                while (!stack.empty())
                {
                    int u = stack.back();
                    int &i = next[u];
                    while (i < int(sub.adj[u].size()) && used[sub.adj[u][i].id])
                        ++i;
                    if (i == int(sub.adj[u].size()))
                    {
                        stack.pop_back();
                        continue;
                    }
                    auto a = sub.adj[u][i++];
                    used[a.id] = 1;
                    stack.push_back(a.to);
                    (side_of_vertex[u] ? right : left).push_back(ids[a.id]);
                }
            }
            split(left, d / 2, first);
            split(right, d / 2, first + d / 2);
        }
    };
    List ids(edges.size());
    std::iota(ids.begin(), ids.end(), 0);
    split(ids, delta, 1);
    return color;
}

inline List Graph::misra_gries() const
{
    loopless();
    int delta = 0;
    std::set<std::pair<int, int>> pairs;
    for (auto e : es)
        if (!pairs.insert(std::minmax(e.u, e.v)).second)
            throw std::invalid_argument("parallel edge");
    for (int u = 1; u <= n; ++u)
        delta = std::max(delta, int(adj[u].size()));
    List color(size());
    std::vector<std::map<int, Arc>> at(n + 1);
    auto paint = [&](int id, int c) {
        auto e = es[id];
        at[e.u].erase(color[id]);
        at[e.v].erase(color[id]);
        color[id] = c;
        if (c)
        {
            at[e.u][c] = {e.v, id};
            at[e.v][c] = {e.u, id};
        }
    };
    auto missing = [&](int u) {
        for (int c = 1; c <= delta + 1; ++c)
            if (!at[u].count(c))
                return c;
        throw std::logic_error("palette exhausted");
    };
    for (int id = 0; id < size(); ++id)
    {
        int x = es[id].u;
        std::vector<Arc> fan{{es[id].v, id}};
        std::set<int> in_fan{id};
        while (true)
        {
            bool extended = false;
            for (auto a : adj[x])
                if (color[a.id] && !in_fan.count(a.id) && !at[fan.back().to].count(color[a.id]))
                {
                    fan.push_back(a);
                    in_fan.insert(a.id);
                    extended = true;
                    break;
                }
            if (!extended)
                break;
        }
        int c = missing(x), d = missing(fan.back().to);
        // Swap c and d along the maximal alternating path starting at x.
        List path;
        int u = x, wanted = d;
        while (at[u].count(wanted))
        {
            auto a = at[u].at(wanted);
            path.push_back(a.id);
            u = a.to;
            wanted = wanted == d ? c : d;
        }
        for (int e : path)
            paint(e, 0);
        wanted = c;
        for (int e : path)
        {
            paint(e, wanted);
            wanted = wanted == c ? d : c;
        }
        // Rotate only the prefix ending at the first vertex missing d.
        int k = 0;
        while (at[fan.at(k).to].count(d))
        {
            int e = fan.at(k + 1).id, old = color[e];
            paint(e, 0);
            paint(fan[k].id, old);
            ++k;
        }
        paint(fan[k].id, d);
    }
    return color;
}
} // namespace graph
