#include "graph.hpp"
#include <iostream>
#include <string>
using namespace graph;

template <class T> void line(const char *label, const std::vector<T> &values, int first = 0)
{
    std::cout << label;
    for (int i = first; i < int(values.size()); ++i)
    {
        std::cout << ' ';
        if (values[i] == INF)
            std::cout << "INF";
        else
            std::cout << values[i];
    }
    std::cout << '\n';
}
void trail(const Trail &t)
{
    line("vertices", t.vertices);
    line("edges", t.edges);
}
void none()
{
    std::cout << "NONE\n";
}
void run(const Graph &g, const std::string &op, int s, int t)
{
    if (op == "tree" || op == "forest" || op == "bipartite" || op == "euler" || op == "dmp")
    {
        bool yes = op == "tree"        ? g.is_tree()
                   : op == "forest"    ? g.is_forest()
                   : op == "bipartite" ? g.is_bipartite()
                   : op == "euler"     ? g.has_euler_trail()
                                       : g.dmp();
        std::cout << (yes ? "YES" : "NO") << '\n';
    }
    else if (op == "tarjan")
    {
        auto r = g.tarjan();
        line("points", r.points);
        line("bridges", r.bridges);
        for (auto &b : r.blocks)
        {
            line("block", b.vertices);
            line("edges", b.edges);
        }
    }
    else if (op == "scc")
    {
        for (auto &c : g.scc())
            line("component", c);
    }
    else if (op == "orient")
    {
        auto r = g.strong_orientation();
        if (!r)
            return none();
        for (auto [u, v] : *r)
            std::cout << "arc " << u << ' ' << v << '\n';
    }
    else if (op == "fleury" || op == "hierholzer")
    {
        auto r = op == "fleury" ? g.fleury() : g.hierholzer();
        if (!r)
            return none();
        trail(*r);
    }
    else if (op == "postman")
    {
        auto r = g.edmonds_johnson();
        if (!r)
            return none();
        std::cout << "cost " << r->cost << '\n';
        trail(r->trail);
    }
    else if (op == "hungarian" || op == "hk" || op == "blossom")
    {
        auto r = op == "hungarian" ? g.hungarian() : op == "hk" ? g.hopcroft_karp() : g.blossom();
        std::cout << "size " << r.size << '\n';
        line("mate", r.mate, 1);
    }
    else if (op == "prim" || op == "kruskal")
    {
        auto r = op == "prim" ? g.prim() : g.kruskal();
        std::cout << "cost " << r.cost << "\ncomponents " << r.components << '\n';
        line("edges", r.edges);
    }
    else if (op == "bfs" || op == "dijkstra" || op == "bellman-ford")
    {
        std::optional<Paths> r;
        if (op == "bfs")
            r = g.bfs(s);
        else if (op == "dijkstra")
            r = g.dijkstra(s);
        else
            r = g.bellman_ford(s);
        if (!r)
        {
            std::cout << "NEGATIVE_CYCLE\n";
            return;
        }
        line("dist", r->dist, 1);
        line("parent", r->parent, 1);
        line("edge", r->edge, 1);
    }
    else if (op == "floyd-warshall" || op == "johnson")
    {
        auto r = op == "johnson" ? g.johnson() : g.floyd_warshall();
        if (!r)
        {
            std::cout << "NEGATIVE_CYCLE\n";
            return;
        }
        for (int i = 1; i <= g.order(); ++i)
            line("dist", (*r)[i], 1);
    }
    else if (op == "dinic" || op == "ford-fulkerson")
    {
        auto r = op == "dinic" ? g.dinic(s, t) : g.ford_fulkerson(s, t);
        std::cout << "value " << r.value << '\n';
        line("flow", r.flow);
        line("source_side", r.source_side);
    }
    else if (op == "edge-cover")
    {
        auto r = g.min_edge_cover();
        if (!r)
            return none();
        line("edges", *r);
    }
    else if (op == "edge-dom")
        line("edges", g.approx_edge_dominating_set());
    else if (op == "independent")
        line("vertices", g.approx_independent_set());
    else if (op == "vertex-cover")
        line("vertices", g.approx_vertex_cover());
    else if (op == "vertex-dom")
        line("vertices", g.approx_dominating_set());
    else if (op == "delta")
        line("colors", g.bipartite_edge_coloring());
    else if (op == "misra-gries")
        line("colors", g.misra_gries());
    else
        throw std::invalid_argument("unknown algorithm");
}

int main(int argc, char **argv)
{
    try
    {
        if (argc != 2)
            throw std::invalid_argument("usage: graph_cli ALGORITHM < graph.txt");
        int n, m, s, t;
        char kind;
        if (!(std::cin >> n >> m >> kind >> s >> t) || m < 0 || (kind != 'U' && kind != 'D'))
            throw std::invalid_argument("expected n m U|D s t");
        Graph g(n, kind == 'D');
        for (int i = 0; i < m; ++i)
        {
            int u, v;
            Weight w;
            if (!(std::cin >> u >> v >> w))
                throw std::invalid_argument("expected u v w");
            g.add_edge(u, v, w);
        }
        std::string extra;
        if (std::cin >> extra)
            throw std::invalid_argument("extra input");
        run(g, argv[1], s, t);
    }
    catch (const std::exception &e)
    {
        std::cerr << "error: " << e.what() << '\n';
        return 2;
    }
}
