#include "graph.hpp"
#include <iostream>
#include <random>
#include <string>
using namespace graph;
#define CHECK(expr)                                                                                                    \
    do                                                                                                                 \
    {                                                                                                                  \
        if (!(expr))                                                                                                   \
            throw std::runtime_error(std::string(__FILE__) + ":" + std::to_string(__LINE__) + " failed: " + #expr);    \
    } while (false)

Graph make(int n, std::initializer_list<Edge> edges, bool directed = false)
{
    Graph g(n, directed);
    for (auto e : edges)
        g.add_edge(e.u, e.v, e.w);
    return g;
}
List sorted(List a)
{
    std::sort(a.begin(), a.end());
    return a;
}
template <class F> void invalid(F f)
{
    try
    {
        f();
    }
    catch (const std::invalid_argument &)
    {
        return;
    }
    CHECK(false);
}

void connectivity()
{
    Graph g = make(6, {{1, 2, 1}, {2, 3, 1}, {3, 1, 1}, {3, 4, 1}, {4, 5, 1}, {4, 5, 1}, {5, 5, 1}});
    auto c = g.tarjan();
    CHECK(sorted(c.points) == List({3, 4}));
    CHECK(c.bridges == List{3});
    std::set<List> blocks;
    for (auto &b : c.blocks)
        blocks.insert(sorted(b.edges));
    CHECK(blocks == std::set<List>({{0, 1, 2}, {3}, {4, 5}, {6}, {}}));
    CHECK(!g.is_tree() && !g.is_forest() && !g.is_bipartite() && !g.strong_orientation());
    Graph h(4);
    h.add_edge(1, 2);
    h.add_edge(3, 4);
    CHECK(h.is_forest() && !h.is_tree() && h.is_bipartite());
    h.add_edge(2, 3);
    CHECK(h.is_tree());
    h.add_edge(4, 1);
    auto arcs = h.strong_orientation();
    CHECK(arcs && arcs->size() == 4);
    Graph d(4, true);
    int i = 0;
    for (auto [u, v] : *arcs)
    {
        auto e = h.edges()[i++];
        CHECK(std::minmax(u, v) == std::minmax(e.u, e.v));
        d.add_edge(u, v);
    }
    CHECK(d.scc().size() == 1);
    auto s = make(5, {{1, 2, 1}, {2, 1, 1}, {2, 3, 1}, {3, 4, 1}, {4, 3, 1}}, true).scc();
    std::set<List> parts;
    for (auto &p : s)
        parts.insert(sorted(p));
    CHECK(parts == std::set<List>({{1, 2}, {3, 4}, {5}}));
    CHECK(Graph(0).is_forest() && !Graph(0).is_tree() && Graph(1).is_tree());
    invalid([&] { d.tarjan(); });
}

Weight verify_trail(const Graph &g, const Trail &t, bool repeat = false, bool directed = false)
{
    CHECK(t.vertices.size() == t.edges.size() + 1);
    List count(g.size());
    Weight total = 0;
    for (int i = 0; i < int(t.edges.size()); ++i)
    {
        int id = t.edges[i], u = t.vertices[i], v = t.vertices[i + 1];
        auto e = g.edges().at(id);
        ++count[id];
        total += e.w;
        CHECK((u == e.u && v == e.v) || (!directed && u == e.v && v == e.u));
    }
    for (int x : count)
        CHECK(repeat ? x >= 1 : x == 1);
    return total;
}

void routes()
{
    auto g = make(5, {{1, 2, 2}, {1, 2, 4}, {2, 2, 1}, {2, 3, 5}, {3, 4, 3}});
    CHECK(g.has_euler_trail());
    verify_trail(g, g.fleury().value());
    verify_trail(g, g.hierholzer().value());
    auto p = g.edmonds_johnson().value();
    CHECK(p.cost == 23 && verify_trail(g, p.trail, true) == 23);
    auto d = make(3, {{1, 2, 1}, {2, 1, 1}, {1, 3, 1}}, true);
    verify_trail(d, d.hierholzer().value(), false, true);
    d.add_edge(1, 3);
    CHECK(!d.has_euler_trail());
    Graph star(31);
    for (int i = 2; i <= 31; ++i)
        star.add_edge(1, i);
    CHECK(!star.fleury() && !star.hierholzer());
    CHECK(star.edmonds_johnson()->cost == 60);
    Graph h(2);
    h.add_edge(1, 1);
    h.add_edge(2, 2);
    CHECK(!h.has_euler_trail() && !h.edmonds_johnson());
    CHECK(Graph(0).fleury()->vertices.empty());
}

void paths()
{
    auto g = make(5, {{1, 2, 6}, {1, 2, 2}, {2, 3, -4}, {1, 3, 1}, {3, 4, 3}}, true);
    CHECK(g.bfs(1).dist[4] == 2);
    invalid([&] { g.dijkstra(1); });
    auto b = g.bellman_ford(1).value();
    CHECK(b.dist[4] == 1 && b.dist[5] == INF && b.edge[2] == 1);
    CHECK(g.johnson().value() == g.floyd_warshall().value());
    CHECK(g.johnson()->at(1) == b.dist);
    g.add_edge(4, 2, 0);
    CHECK(!g.johnson() && !g.floyd_warshall() && !g.bellman_ford(1) && g.bellman_ford(5));
    auto h = make(5, {{1, 2, 7}, {1, 3, 2}, {3, 2, 1}, {2, 4, 3}, {3, 4, 8}});
    CHECK(h.dijkstra(1).dist[4] == 6);
    h.add_edge(1, 4, -1);
    for (auto f : {h.prim(), h.kruskal()})
        CHECK(f.cost == 2 && f.edges.size() == 3 && f.components == 2);
}

void flows()
{
    auto g = make(4, {{1, 2, 2}, {1, 2, 1}, {2, 1, 5}, {1, 3, 2}, {2, 3, 1}, {2, 4, 2}, {3, 4, 3}, {3, 3, 7}}, true);
    for (auto f : {g.dinic(1, 4), g.ford_fulkerson(1, 4)})
    {
        CHECK(f.value == 5 && f.source_side == List{1});
        std::vector<Weight> balance(5);
        for (int i = 0; i < g.size(); ++i)
        {
            auto e = g.edges()[i];
            CHECK(f.flow[i] >= 0 && f.flow[i] <= e.w);
            balance[e.u] -= f.flow[i];
            balance[e.v] += f.flow[i];
        }
        CHECK(balance == std::vector<Weight>({0, -5, 0, 0, 5}));
    }
    invalid([&] { g.dinic(1, 1); });
}

void coloring(const Graph &g, const List &colors, int extra)
{
    int d = 0;
    CHECK(int(colors.size()) == g.size());
    for (int u = 1; u <= g.order(); ++u)
        d = std::max(d, int(g.neighbors(u).size()));
    for (int u = 1; u <= g.order(); ++u)
    {
        std::set<int> used;
        for (auto a : g.neighbors(u))
        {
            int c = colors[a.id];
            CHECK(c > 0 && c <= d + extra && used.insert(c).second);
        }
    }
}
void covers(const Graph &g, int optimum)
{
    int n = g.order();
    List vc(n + 1), ind(n + 1), dom(n + 1), ed(n + 1), ec(n + 1);
    for (int u : g.approx_vertex_cover())
        vc[u] = 1;
    for (int u : g.approx_independent_set())
        ind[u] = 1;
    for (int u : g.approx_dominating_set())
    {
        dom[u] = 1;
        for (auto a : g.neighbors(u))
            dom[a.to] = 1;
    }
    for (int id : g.approx_edge_dominating_set())
    {
        auto e = g.edges()[id];
        ed[e.u] = ed[e.v] = 1;
    }
    for (auto e : g.edges())
    {
        CHECK(vc[e.u] || vc[e.v]);
        CHECK(!(ind[e.u] && ind[e.v]));
        CHECK(ed[e.u] || ed[e.v]);
    }
    auto cover = g.min_edge_cover();
    bool isolated = false;
    for (int u = 1; u <= n; ++u)
    {
        CHECK(dom[u]);
        if (g.neighbors(u).empty())
            isolated = true;
    }
    CHECK(bool(cover) == !isolated);
    if (cover)
    {
        CHECK(int(cover->size()) == n - optimum);
        for (int id : *cover)
        {
            auto e = g.edges()[id];
            ec[e.u] = ec[e.v] = 1;
        }
        for (int u = 1; u <= n; ++u)
            CHECK(ec[u]);
    }
}
void plane()
{
    Graph k5(5), k33(8), wheel(9);
    for (int i = 1; i <= 5; ++i)
        for (int j = 1; j < i; ++j)
            k5.add_edge(i, j);
    for (int i = 1; i <= 3; ++i)
        for (int j = 4; j <= 6; ++j)
            if (i != 1 || j != 4)
                k33.add_edge(i, j);
    k33.add_edge(1, 7);
    k33.add_edge(7, 4);
    k33.add_edge(7, 8);
    for (int i = 1; i <= 8; ++i)
    {
        wheel.add_edge(i, i % 8 + 1);
        wheel.add_edge(i, 9);
    }
    wheel.add_edge(1, 1);
    wheel.add_edge(2, 9);
    CHECK(!k5.dmp() && !k33.dmp() && wheel.dmp());
    Graph multi = make(4, {{1, 2, 1}, {1, 2, 1}, {2, 3, 1}, {4, 3, 1}});
    coloring(multi, multi.bipartite_edge_coloring(), 0);
    invalid([&] { multi.misra_gries(); });
    invalid([&] { k5.hopcroft_karp(); });
}

int brute_matching(const Graph &g, int mask)
{
    if (!mask)
        return 0;
    int u = 1;
    while (!(mask >> u & 1))
        ++u;
    mask ^= 1 << u;
    int best = brute_matching(g, mask);
    for (auto a : g.neighbors(u))
        if (mask >> a.to & 1)
            best = std::max(best, 1 + brute_matching(g, mask ^ (1 << a.to)));
    return best;
}
Weight brute_pairing(const Matrix &d, List odd)
{
    if (odd.empty())
        return 0;
    int u = odd.back();
    odd.pop_back();
    Weight best = INF;
    for (int i = 0; i < int(odd.size()); ++i)
    {
        List rest = odd;
        rest.erase(rest.begin() + i);
        best = std::min(best, d[u][odd[i]] + brute_pairing(d, rest));
    }
    return best;
}
void randomized()
{
    std::mt19937 rng(20261220);
    for (int rep = 0; rep < 400; ++rep)
    {
        int n = 2 + rng() % 8;
        Graph g(n);
        Weight base = 0;
        for (int u = 1; u <= n; ++u)
            for (int v = 1; v < u; ++v)
                if ((rep % 2 || u % 2 != v % 2) && rng() % 3)
                {
                    int w = rng() % 15;
                    g.add_edge(u, v, w);
                    base += w;
                }
        int best = brute_matching(g, (1 << (n + 1)) - 2);
        auto m = g.blossom();
        CHECK(m.size == best);
        int matched = 0;
        for (int u = 1; u <= n; ++u)
            if (m.mate[u])
            {
                ++matched;
                CHECK(m.mate.at(m.mate[u]) == u);
                CHECK(std::any_of(g.neighbors(u).begin(), g.neighbors(u).end(),
                                  [&](Arc a) { return a.to == m.mate[u]; }));
            }
        CHECK(matched == 2 * best);
        covers(g, best);
        coloring(g, g.misra_gries(), 1);
        if (g.is_bipartite())
        {
            CHECK(g.hungarian().size == best && g.hopcroft_karp().size == best);
            coloring(g, g.bipartite_edge_coloring(), 0);
        }
        auto f = g.prim();
        CHECK(f.cost == g.kruskal().cost);
        auto d = g.floyd_warshall().value();
        CHECK(g.johnson().value() == d);
        if (f.components == 1)
        {
            List odd;
            for (int u = 1; u <= n; ++u)
                if (g.neighbors(u).size() % 2)
                    odd.push_back(u);
            auto r = g.edmonds_johnson().value();
            CHECK(r.cost == base + brute_pairing(d, odd) && r.trail.vertices.front() == r.trail.vertices.back());
            CHECK(verify_trail(g, r.trail, true) == r.cost);
            CHECK(g.has_euler_trail() == (odd.size() <= 2));
            if (g.has_euler_trail())
            {
                verify_trail(g, g.fleury().value());
                verify_trail(g, g.hierholzer().value());
            }
        }
    }
}
// A graph with no stored adjacency list exercises the public polymorphic API.
class DirectedChain final : public GraphView
{
    int n;

  public:
    explicit DirectedChain(int count) : n(count) {}
    int order() const override { return n; }
    int size() const override { return n - 1; }
    bool is_directed() const override { return true; }
    Edge edge(int id) const override { return {id + 1, id + 2, 3}; }
    int degree(int u) const override { return u < n ? 1 : 0; }
    Arc arc(int u, int) const override { return {u + 1, u - 1}; }
};

void deep_graphs()
{
    constexpr int n = 100000;
    DirectedChain chain(n);
    CHECK(Connectivity::scc(chain).size() == n);
    CHECK(MaxFlow::solve(chain, 1, n).value == 3);
    CHECK(MaxFlow::solve(chain, 1, n, MaxFlow::Method::FordFulkerson).value == 3);
    invalid([&] { Connectivity::tarjan(chain); });
    {
        Graph g(n);
        for (int i = 1; i < n; ++i)
            g.add_edge(i, i + 1);
        {
            auto c = g.tarjan();
            CHECK(c.points.size() == n - 2 && c.bridges.size() == n - 1 && c.blocks.size() == n - 1);
        }
        CHECK(!g.strong_orientation());
        g.add_edge(n, 1);
        auto dir = g.strong_orientation().value();
        Graph oriented(n, true);
        for (auto [u, v] : dir)
            oriented.add_edge(u, v);
        CHECK(oriented.scc().size() == 1);
    }
    {
        // Only the final left vertex needs to displace all previous matches.
        constexpr int k = n / 2;
        Graph g(n);
        for (int i = 1; i < k; ++i)
        {
            g.add_edge(i, k + i);
            g.add_edge(i, k + i + 1);
        }
        g.add_edge(k, k + 1);
        for (const auto &m : {g.hungarian(), g.hopcroft_karp()})
        {
            CHECK(m.size == k && m.mate[k] == k + 1);
            for (int i = 1; i < k; ++i)
                CHECK(m.mate[i] == k + i + 1 && m.mate[k + i + 1] == i);
        }
    }
    // Random graphs with known answers: a spanning cycle plus random chords.
    std::mt19937 rng(712);
    constexpr int count = 20000;
    Graph g(count), d(count, true);
    for (int i = 1; i <= count; ++i)
    {
        g.add_edge(i, i % count + 1);
        d.add_edge(i, i % count + 1);
    }
    for (int i = 0; i < 2 * count; ++i)
    {
        int u = 1 + rng() % count, v = 1 + rng() % count;
        g.add_edge(u, v);
        d.add_edge(u, v);
    }
    auto c = g.tarjan();
    CHECK(c.points.empty() && c.bridges.empty() && d.scc().size() == 1);
}

// An exhaustive cut oracle checks residual backtracking and current arcs.
void random_flows()
{
    std::mt19937 rng(101);
    for (int rep = 0; rep < 300; ++rep)
    {
        int n = 2 + rng() % 7;
        Graph g(n, true);
        for (int i = 0; i < 4 * n; ++i)
        {
            int u = 1 + rng() % n, v = 1 + rng() % n;
            g.add_edge(u, v, rng() % 13);
        }
        auto capacity = [&](int mask) {
            Weight sum = 0;
            for (auto e : g.edges())
                if ((mask >> e.u & 1) && !(mask >> e.v & 1))
                    sum += e.w;
            return sum;
        };
        Weight best = INF;
        for (int mask = 2; mask < (1 << n); mask += 4)
            best = std::min(best, capacity(mask));
        for (const auto &f : {g.dinic(1, n), g.ford_fulkerson(1, n)})
        {
            int mask = 0;
            for (int u : f.source_side)
                mask |= 1 << u;
            CHECK((mask & 2) && !(mask >> n & 1) && capacity(mask) == best && f.value == best);
        }
    }
}

int main()
{
    try
    {
        connectivity();
        routes();
        paths();
        flows();
        plane();
        Graph loop(1);
        loop.add_edge(1, 1);
        CHECK(loop.min_edge_cover().value() == List{0});
        std::cout << "PASS fixed cases\n";
        deep_graphs();
        std::cout << "PASS deep graphs (100000 vertices)\n";
        random_flows();
        std::cout << "PASS 300 flow networks against exhaustive cuts\n";
        randomized();
        std::cout << "PASS 400 seeded graphs\n";
    }
    catch (const std::exception &e)
    {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
