#pragma once
#include "../graph.hpp"

namespace graph
{
inline Flow MaxFlow::solve(const GraphView &g, int s, int t, Method method)
{
    const int n = g.order();
    const bool layered = method == Method::Dinic;
    if (s < 1 || s > n || t < 1 || t > n)
        throw std::out_of_range("vertex outside 1..n");
    if (!g.is_directed() || s == t)
        throw std::invalid_argument("flow needs directed graph and distinct terminals");
    std::vector<std::vector<Arc>> out(n + 1);
    std::vector<Weight> residual;
    for (int id = 0; id < g.size(); ++id)
    {
        auto e = g.edge(id);
        if (e.w < 0)
            throw std::invalid_argument("negative capacity");
        int i = residual.size();
        out[e.u].push_back({e.v, i});
        out[e.v].push_back({e.u, i + 1});
        residual.push_back(e.w);
        residual.push_back(0);
    }
    List level(n + 1), next(n + 1), seen(n + 1);
    auto layers = [&]() {
        std::fill(level.begin(), level.end(), -1);
        level[s] = 0;
        std::queue<int> q;
        q.push(s);
        while (!q.empty())
        {
            int u = q.front();
            q.pop();
            for (auto [v, id] : out[u])
                if (residual[id] && level[v] < 0)
                {
                    level[v] = level[u] + 1;
                    q.push(v);
                }
        }
        return level[t] >= 0;
    };
    List path;
    auto push = [&]() -> Weight {
        path.clear();
        int u = s;
        seen[u] = 1;
        while (u != t)
        {
            int &i = next[u];
            while (i < int(out[u].size()))
            {
                auto [v, id] = out[u][i];
                if (residual[id] && (layered ? level[v] == level[u] + 1 : !seen[v]))
                    break;
                ++i;
            }
            if (i == int(out[u].size()))
            {
                if (path.empty())
                    return 0;
                u = path.back();
                path.pop_back();
                ++next[u];
                continue;
            }
            // Leave the current arc in place until it is exhausted.
            path.push_back(u);
            u = out[u][i].to;
            seen[u] = 1;
        }
        Weight sent = INF;
        for (int p : path)
            sent = std::min(sent, residual[out[p][next[p]].id]);
        for (int p : path)
        {
            int id = out[p][next[p]].id;
            residual[id] -= sent;
            residual[id ^ 1] += sent;
        }
        return sent;
    };
    Flow result{0, {}, {}};
    while (!layered || layers())
    {
        std::fill(next.begin(), next.end(), 0);
        std::fill(seen.begin(), seen.end(), 0);
        Weight sent = push();
        if (!sent)
            break;
        do
        {
            result.value = detail::sum(result.value, sent);
        } while (layered && (sent = push()) != 0);
    }
    for (int i = 0; i < g.size(); ++i)
        result.flow.push_back(residual[2 * i + 1]);
    for (int u = 1; u <= n; ++u)
        if (layered ? level[u] >= 0 : seen[u] != 0)
            result.source_side.push_back(u);
    return result;
}
} // namespace graph
