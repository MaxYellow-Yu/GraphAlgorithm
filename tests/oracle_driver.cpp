#include "graph.hpp"
#include <cassert>
#include <iostream>
#include <random>
using namespace graph;
int main()
{
    std::mt19937 gen(182);
    for (int k = 2; k <= 14; k += 2)
        for (int t = 0; t < 2000; ++t)
        {
            Matrix a(k, std::vector<Weight>(k));
            for (int i = 0; i < k; i++)
                for (int j = 0; j < i; ++j)
                    a[i][j] = a[j][i] = gen() % (1 + t % 201);
            auto m = detail::WeightedMatching(a).solve();
            Weight cost = 0;
            for (int i = 0; i < k; i++)
            {
                assert(m.at(m.at(i)) == i && m[i] != i);
                cost += a[i][m[i]];
            }
            List memo(1 << k, -1);
            std::function<int(int)> rec = [&](int mask) {
                if (!mask)
                    return 0;
                int &v = memo[mask];
                if (v >= 0)
                    return v;
                v = 1000000;
                int i = 0;
                while (!(mask >> i & 1))
                    ++i;
                for (int j = i + 1; j < k; ++j)
                    if (mask >> j & 1)
                        v = std::min(v, int(a[i][j]) + rec(mask ^ (1 << i) ^ (1 << j)));
                return v;
            };
            assert(cost == 2 * rec((1 << k) - 1));
        }
    std::cerr << "weighted OK\n";
    int n, m;
    while (std::cin >> n >> m)
    {
        Graph g(n);
        for (int i = 0; i < m; ++i)
        {
            int x, y, w;
            std::cin >> x >> y >> w;
            g.add_edge(x, y, w);
        }
        auto check = [&](List c, int extra) {
            int d = 0;
            for (int i = 1; i <= n; ++i)
                d = std::max(d, int(g.neighbors(i).size()));
            for (int i = 1; i <= n; ++i)
            {
                std::set<int> used;
                for (auto a : g.neighbors(i))
                    assert(c[a.id] > 0 && c[a.id] <= d + extra && used.insert(c[a.id]).second);
            }
        };
        check(g.misra_gries(), 1);
        if (g.is_bipartite())
            check(g.bipartite_edge_coloring(), 0);
        auto p = g.edmonds_johnson();
        std::cout << g.dmp() << ' ' << g.blossom().size << ' ' << (p ? p->cost : -1) << std::endl;
    }
}
