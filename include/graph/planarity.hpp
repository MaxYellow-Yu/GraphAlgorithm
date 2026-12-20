#pragma once
#include "../graph.hpp"

namespace graph
{
namespace detail
{
// Each block is simple and 2-connected. Face boundaries stay simple cycles.
inline bool planar_block(const Graph &g)
{
    int n = g.order(), m = g.size();
    if (m <= 8)
        return true;
    if (m > 3 * n - 6)
        return false;
    const auto &edges = g.edges();
    List placed(m), attached(n + 1);
    int remaining = m;
    auto place = [&](int id) {
        placed[id] = 1;
        --remaining;
        attached[edges[id].u] = attached[edges[id].v] = 1;
    };
    std::vector<List> faces;
    // Start with one edge and insert its alternative path to form the first cycle.
    place(0);
    faces.push_back({edges[0].u, edges[0].v});
    while (remaining)
    {
        // A fragment is either a chord or an outside component plus its incident edges.
        DSU parts(n);
        for (auto e : edges)
            if (!attached[e.u] && !attached[e.v])
                parts.join(e.u, e.v);
        std::vector<List> fragments(n + 1);
        for (int i = 0; i < m; ++i)
            if (!placed[i])
            {
                auto e = edges[i];
                if (attached[e.u] && attached[e.v])
                    fragments.push_back({i});
                else
                    fragments[parts.find(attached[e.u] ? e.v : e.u)].push_back(i);
            }
        std::vector<List> incident(n + 1);
        for (int f = 0; f < int(faces.size()); ++f)
            for (int u : faces[f])
                incident[u].push_back(f);
        int best = faces.size() + 1, target = -1, start = -1;
        const List *selected = nullptr;
        List count(faces.size()), seen(n + 1);
        int tag = 0;
        for (auto &fragment : fragments)
            if (!fragment.empty())
            {
                ++tag;
                List contacts;
                for (int id : fragment)
                    for (int u : {edges[id].u, edges[id].v})
                        if (attached[u] && seen[u] != tag)
                        {
                            seen[u] = tag;
                            contacts.push_back(u);
                        }
                if (contacts.size() < 2)
                    throw std::logic_error("invalid block");
                List touched;
                for (int u : contacts)
                    for (int f : incident[u])
                        if (!count[f]++)
                            touched.push_back(f);
                int choices = 0, face = -1;
                for (int f : touched)
                {
                    if (count[f] == int(contacts.size()))
                    {
                        ++choices;
                        face = f;
                    }
                    count[f] = 0;
                }
                if (!choices)
                    return false;
                if (choices < best)
                {
                    selected = &fragment;
                    best = choices;
                    target = face;
                    start = contacts.front();
                }
            }
        // Find an ear whose interior is disjoint from the current embedding.
        List allowed(m), parent(n + 1), via(n + 1);
        for (int i : *selected)
            allowed[i] = 1;
        std::queue<int> q;
        q.push(start);
        parent[start] = start;
        int end = 0;
        while (!q.empty() && !end)
        {
            int u = q.front();
            q.pop();
            for (auto [v, id] : g.neighbors(u))
                if (allowed[id] && !parent[v])
                {
                    parent[v] = u;
                    via[v] = id;
                    if (attached[v])
                    {
                        end = v;
                        break;
                    }
                    q.push(v);
                }
        }
        if (!end)
            throw std::logic_error("missing ear");
        List interior;
        for (int u = end; u != start; u = parent[u])
        {
            place(via[u]);
            if (u != end)
                interior.push_back(u);
        }
        auto &face = faces[target];
        std::rotate(face.begin(), std::find(face.begin(), face.end(), start), face.end());
        auto cut = std::find(face.begin(), face.end(), end);
        List one(face.begin(), cut + 1), two(cut, face.end());
        one.insert(one.end(), interior.begin(), interior.end());
        two.push_back(start);
        two.insert(two.end(), interior.rbegin(), interior.rend());
        face = std::move(one);
        faces.push_back(std::move(two));
    }
    return true;
}
} // namespace detail
inline bool Graph::dmp() const
{
    undirected();
    Graph simple(n);
    std::set<std::pair<int, int>> seen;
    for (auto e : es)
        if (e.u != e.v && seen.insert(std::minmax(e.u, e.v)).second)
            simple.add_edge(e.u, e.v);
    List index(n + 1);
    auto cuts = simple.tarjan();
    for (auto &b : cuts.blocks)
        if (b.edges.size() > 8)
        {
            int k = 0;
            for (int u : b.vertices)
                index[u] = ++k;
            Graph block(k);
            for (int i : b.edges)
            {
                auto e = simple.es[i];
                block.add_edge(index[e.u], index[e.v]);
            }
            if (!detail::planar_block(block))
                return false;
        }
    return true;
}
} // namespace graph
