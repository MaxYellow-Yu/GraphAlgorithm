"""Optional differential tests. Run from the project root with NetworkX installed."""
import os
from pathlib import Path
import random
import subprocess

import networkx as nx


def postman(g):
    cost = g.size(weight="weight")
    if not cost and not g.number_of_edges():
        return 0
    h = g.copy()
    h.remove_nodes_from(list(nx.isolates(g)))
    if not nx.is_connected(h):
        return -1
    odd = [v for v, degree in h.degree if degree % 2]
    metric = nx.Graph()
    for i in odd:
        dist = nx.single_source_dijkstra_path_length(h, i)
        for j in odd:
            if i < j:
                metric.add_edge(i, j, weight=dist[j])
    return cost + sum(metric[i][j]["weight"] for i, j in nx.min_weight_matching(metric))


def sample(t):
    if t < 1253:
        return nx.graph_atlas(t)
    n = random.randrange(2, 33)
    prob = random.choice([random.random(), min(1, random.uniform(1, 5) / n)])
    g = nx.gnp_random_graph(n, prob, seed=random.randrange(100000))
    if t % 4 == 0:
        g.remove_edges_from([(i, j) for i, j in g.edges if i % 2 == j % 2])
    return g


def main():
    random.seed(102)
    Path("build").mkdir(exist_ok=True)
    exe = "build/oracle_driver" + (".exe" if os.name == "nt" else "")
    subprocess.run([os.getenv("CXX", "g++"), "-std=c++17", "-O2", "-Iinclude",
                    "tests/oracle_driver.cpp", "-o", exe], check=True)
    with subprocess.Popen([exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as p:
        for t in range(6000):
            g = sample(t)
            edges = list(g.edges)
            random.shuffle(edges)
            print(len(g), len(edges), file=p.stdin)
            for i, j in edges:
                w = random.randrange(100)
                g[i][j]["weight"] = w
                print(i + 1, j + 1, w, file=p.stdin)
            p.stdin.flush()
            out = p.stdout.readline().strip()
            matching = nx.max_weight_matching(g, maxcardinality=True)
            expected = f"{int(nx.is_planar(g))} {len(matching)} {int(postman(g))}"
            if out != expected:
                raise AssertionError((t, out, expected, edges))
        p.stdin.close()
        if p.wait():
            raise RuntimeError("oracle driver failed")
    print("PASS 6000 graphs against NetworkX")


if __name__ == "__main__":
    main()
