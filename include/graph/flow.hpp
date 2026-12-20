#pragma once
#include "../graph.hpp"

namespace graph
{
inline Flow Graph::max_flow(int s, int t, bool layered) const
{
    check(s);
    check(t);
    nonnegative();
    if (!directed || s == t)
        throw std::invalid_argument("flow needs directed graph and distinct terminals");
    std::vector<std::vector<Arc>> out(n + 1);
    std::vector<Weight> residual;
    for (auto e : es)
    {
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
    std::function<Weight(int, Weight)> push = [&](int u, Weight limit) -> Weight {
        if (u == t)
            return limit;
        seen[u] = 1;
        for (int &i = next[u]; i < int(out[u].size()); ++i)
        {
            auto [v, id] = out[u][i];
            if (!residual[id] || (layered ? level[v] != level[u] + 1 : seen[v]))
                continue;
            Weight sent = push(v, std::min(limit, residual[id]));
            if (sent)
            {
                residual[id] -= sent;
                residual[id ^ 1] += sent;
                return sent;
            }
        }
        return 0;
    };
    Flow result{0, {}, {}};
    while (!layered || layers())
    {
        std::fill(next.begin(), next.end(), 0);
        std::fill(seen.begin(), seen.end(), 0);
        Weight sent = push(s, INF);
        if (!sent)
            break;
        do
        {
            result.value = detail::sum(result.value, sent);
        } while (layered && (sent = push(s, INF)) != 0);
    }
    for (int i = 0; i < size(); ++i)
        result.flow.push_back(residual[2 * i + 1]);
    for (int u = 1; u <= n; ++u)
        if (layered ? level[u] >= 0 : seen[u] != 0)
            result.source_side.push_back(u);
    return result;
}
} // namespace graph
