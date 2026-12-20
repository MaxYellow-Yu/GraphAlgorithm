# 图论算法库 GraphAlgorithm

C++17 纯头文件库。默认使用 `graph::Graph` 保存图，通过 `const` 成员函数查询。连通性和最大流算法也可直接读取自定义图存储。算法不读写标准输入输出，CLI 负责解析样例和打印结果。默认构建只依赖 C++17 标准库和编译器。

## 1. 从干净目录开始评测

在包含本 README 的根目录执行。脚本默认用 `g++`，也可将环境变量 `CXX` 设置为支持 C++17 的编译器路径，例如 `clang++`。无需 CMake、Python、网络或预编译文件。

**Windows PowerShell**

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\run.ps1 test
```

**Linux、macOS 或 Git Bash**

```bash
bash run.sh test
```

脚本编译 `examples/graph_cli.cpp` 和 `tests/test.cpp`，先跑 C++ 回归测试，再用 6 个文件校验 CLI 输出。任意编译或检查失败都会返回非零退出码。成功输出应为

```text
PASS fixed cases
PASS deep graphs (100000 vertices)
PASS 300 flow networks against exhaustive cuts
PASS 400 seeded graphs
PASS prim cost 7
PASS hk size 3
PASS postman cost 18
PASS dinic value 5
PASS bellman-ford dist 0 2 -2 1 INF
PASS dmp NO
```

只编译 CLI 时把 `test` 换成 `build`。也可以用脚本直接跑一个算法，文件路径相对项目根目录，或使用绝对路径。

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\run.ps1 postman cases/postman.txt
```

```bash
bash run.sh postman cases/postman.txt
```

批量跑自定义用例时，先执行一次 `test` 或 `build`，然后直接调用可执行文件，避免重复编译。

```powershell
Get-Content cases/flow.txt | .\build\graph_cli.exe dinic
Get-Content cases/negative.txt | .\build\graph_cli.exe johnson
```

```bash
./build/graph_cli dinic < cases/flow.txt
./build/graph_cli johnson < cases/negative.txt
```

## 2. 在自己的 C++ 程序中使用

把整个 `include/` 加入头文件搜索路径。只需要包含 `graph.hpp`，无需链接其他目标文件。以下代码可保存为根目录的 `demo.cpp`，用 `g++ -std=c++17 -Iinclude demo.cpp -o demo` 编译。

```cpp
#include "graph.hpp"
#include <iostream>

int main() {
    graph::Graph g(4);             // 默认无向，Graph(4, true) 建有向图
    g.add_edge(1, 2, 2);           // 返回边编号 0
    g.add_edge(2, 3, 1);
    g.add_edge(3, 4, 2);
    g.add_edge(4, 1, 1);
    g.add_edge(1, 3, 9);

    auto paths = g.dijkstra(1);
    std::cout << paths.dist[3] << '\n';       // 3
    std::cout << g.kruskal().cost << '\n';    // 4
    if (auto route = g.edmonds_johnson()) {
        std::cout << route->cost << '\n';     // 18
        for (int id : route->trail.edges)
            std::cout << id << ' ';
    }
}
```

- `order()` 和 `size()` 返回顶点数与边数。顶点是 **1 到 n**，边按插入顺序从 **0 到 m−1** 编号。按顶点索引的数组保留位置 0，按边索引的数组没有占位。
- `add_edge(u,v,w=1)` 返回新边编号。无向边只加一次。允许自环、平行边和反向弧，各算法的额外限制见下表。
- `edges()[id]` 是原始 `Edge{u,v,w}`，`neighbors(u)` 返回出边 `Arc{to,id}` 列表。无向自环在邻接表出现两次，度数加 2。加边后请重新取得可能失效的引用和迭代器。
- `graph::List` 是 `std::vector<int>`，`Weight` 是 `long long`，`Matrix` 是二维权值数组。无穷大为 `graph::INF = LLONG_MAX / 4`。边权、有限距离、费用、流值及计算中的中间和应处于开区间 `(-INF, INF)`。过大的边权抛出 `std::out_of_range`，越界的路径和或费用抛出 `std::overflow_error`。
- 顶点越界抛出 `std::out_of_range`。错误的图类型、无效的参数或不满足算法前提时抛出 `std::invalid_argument`。返回值写成 `T?` 表示 `std::optional<T>`，无解或检测到负环时须先判断再解引用。

### 使用其他图存储

`GraphView` 是只读抽象基类。`Graph` 用邻接表实现它，`Connectivity` 和 `MaxFlow` 只依赖这个接口。例如，下面的函数接受任意实现了 `GraphView` 的有向网络，调用时不需要把图复制成 `Graph`。

```cpp
#include "graph.hpp"

graph::Flow solve_network(const graph::GraphView& network, int s, int t) {
    return graph::MaxFlow::solve(network, s, t, graph::MaxFlow::Method::Dinic);
}
```

| 通过 Graph 调用 | 通过 GraphView 调用（以下名称位于 graph 命名空间） |
|---|---|
| `g.tarjan()` | `Connectivity::tarjan(g)` |
| `g.scc()` | `Connectivity::scc(g)` |
| `g.strong_orientation()` | `Connectivity::strong_orientation(g)` |
| `g.dinic(s,t)` | `MaxFlow::solve(g,s,t)` |
| `g.ford_fulkerson(s,t)` | `MaxFlow::solve(g,s,t,MaxFlow::Method::FordFulkerson)` |

自定义存储需要实现以下六个只读方法。算法假定调用期间数据保持一致，索引和边权满足上文约定，不对视图内部的一致性做全图校验。

- `order()`、`size()`、`is_directed()` 分别给出顶点数、原始边数和方向标志。
- `edge(id)` 按原始边号返回 `Edge`。最大流只读取原始边，独立建立残量网络。
- `degree(u)` 返回顶点 u 的邻接项数，有向图取出度。`arc(u,i)` 返回编号从 0 开始的第 i 个邻接项 `Arc{to,id}`。无向边的两项共用同一边号，自环也要有两项。

`tests/test.cpp` 的 `DirectedChain` 按下标计算每条边，不存储邻接表，是一个可运行的自定义实现。其余算法仍由 `Graph` 提供。权值类型统一为 `long long`。

## 3. CLI 自定义输入与输出

命令为 `graph_cli 算法名`。每次从标准输入读一张图，字段用空白分隔。第一行固定 5 个字段，后面正好 m 条边，无测试组数、注释或额外字段。

```text
n m U或D s t
u1 v1 w1
...
um vm wm
```

`U` 表示无向，`D` 表示有向。单源最短路用 s，最大流用 s 和 t，其他算法忽略这两个字段，可填 0。无权算法仍须提供 w，可统一填 1。最大流将 w 解释为容量。

例如 `cases/postman.txt` 给出一个四边形和一条较贵的对角线。

```text
4 5 U 1 0
1 2 2
2 3 1
3 4 2
4 1 1
1 3 9
```

执行 `postman` 可得

```text
cost 18
vertices 1 2 3 4 1 3 4 1
edges 0 1 2 3 4 2 3
```

原边总权 15，奇度顶点为 1 和 3。重复经过 3→4→1 只需 3，闭合路线总费用为 18。经 2 的另一条最短路同样可行。

**判分约定**　布尔值输出 `YES` 或 `NO`。无可行解输出 `NONE`，最短路检测到负环输出 `NEGATIVE_CYCLE`，不可达距离输出 `INF`。这些都是有效答案，退出码为 0。非法输入或算法名会把错误写到标准错误并返回 2。列表的第一个词是字段名，空列表只有字段名。分量、块和定向按条输出，没有条目时对应部分为空。集合顺序、最短路前驱、匹配方案、遍历起点和颜色编号可能不唯一，评测应核对合法性和目标值。

## 4. 算法索引

下表第一列可直接作为 CLI 参数。U 表示仅无向，D 表示仅有向，U/D 表示两者均可。复杂度中 n 为顶点数，m 为边数，Δ 为最大度，k 为奇度点数。记 L 为 log(m+2)。

### 连通性、结构和欧拉迹

| CLI | Graph 方法及返回值 | 输入与结果 |
|---|---|---|
| `tarjan` | `tarjan() → Cuts` | U，割点 points、桥的边编号 bridges、点双连通块 blocks。每个块依次输出 block 顶点和 edges 边编号 |
| `scc` | `scc() → vector<List>` | U/D，Tarjan 强连通分量，每行 component。无向时得到连通分量 |
| `tree` | `is_tree() → bool` | U，非空、连通且无环 |
| `forest` | `is_forest() → bool` | U，并查集判环，空图为森林，自环或两条平行边构成环 |
| `bipartite` | `is_bipartite() → bool` | U，逐分量 BFS 二染色，自环使判定失败 |
| `orient` | `strong_orientation() → vector<pair<int,int>>?` | U，非空连通无桥图才有解。第 i 条 arc 给出第 i 条原边的方向 |
| `euler` | `has_euler_trail() → bool` | U/D，允许开放迹和闭合回路 |
| `fleury` | `fleury() → Trail?` | U，弗勒里算法，每步优先选剩余图的非桥 |
| `hierholzer` | `hierholzer() → Trail?` | U/D，希尔霍尔策算法，显式栈逆序拼接 |
| `postman` | `edmonds_johnson() → Route?` | U，非负权，最优闭合邮递路线，输出 cost 和 trail 的两个序列 |

Tarjan 以父边编号区分平行边。块采用点双连通块约定，桥独立成块，孤立点形成无边块，自环各自成块。强连通定向在同一次 DFS 中判桥、把树边向下定向、返祖边向上定向，省去构造块的空间。Tarjan、二分判定和定向为 O(n+m)，并查集判环和欧拉连通检查为 O((n+m)α(n))。

欧拉算法只要求非零度顶点在同一弱连通分量。U 需要 0 或 2 个奇度点，D 需要出入度全部相等，或恰有起终点的出度减入度分别为 +1、−1。无边时返回零条边，有顶点时从 1 开始，否则顶点序列也为空。`Trail.vertices[i]` 经 `Trail.edges[i]` 到达下一顶点。Fleury 每次重算桥，耗时 O(m(n+m)+n)。Hierholzer 在连通检查后线性遍历。

邮递路线采用 **无向中国邮递员问题**。非零度部分不连通时无解。先用 Dijkstra 求奇度点距离，再将距离转为正收益，用原始对偶带权花算法求最小权完美匹配，复制匹配路径并调用 Hierholzer。重复边仍输出原编号。时间主要为 O(k(n+mL)+k³+n+m)，匹配矩阵占 O(k²) 空间。

### 最大匹配、边覆盖和近似算法

| CLI | 方法 | 条件和结果 |
|---|---|---|
| `hungarian` | `hungarian()` | U 二分图，匈牙利增广路法，O(n(m+1)) |
| `hk` | `hopcroft_karp()` | U 二分图，Hopcroft–Karp 分层找增广路，O((n+m)√n) |
| `blossom` | `blossom()` | U 一般图，Edmonds 缩花，简单图 O(n³)，忽略自环 |
| `edge-cover` | `min_edge_cover() → List?` | U，精确最小边覆盖，返回 edges。存在孤立点时无解。自环可覆盖所在顶点 |
| `edge-dom` | `approx_edge_dominating_set()` | 无自环 U，极大匹配作为边支配集，返回 edges，2 近似 |
| `vertex-cover` | `approx_vertex_cover()` | 无自环 U，选择极大匹配所有端点，返回 vertices，2 近似 |
| `independent` | `approx_independent_set()` | 无自环 U，反复选剩余度最小的点并移除其闭邻域，返回极大独立集 vertices |
| `vertex-dom` | `approx_dominating_set()` | 无自环 U，贪心选能覆盖最多未支配点的闭邻域，返回 vertices，近似比 H(Δ+1) |

三种最大匹配均求**最大基数**，不使用 w。匈牙利和 HK 自动划分左右部。返回 `Matching{size,mate}`，未匹配点的 mate 为 0。最小边覆盖从最大匹配出发，为每个未匹配点补一条关联边，大小为 n−size。四种近似算法都返回 List，目标是集合大小，不能当作精确最优值。极大匹配耗时 O(n+m)，独立集 O(n²+m)，点支配集 O(n(n+m))。

### 生成树、最短路和最大流

| CLI | 方法 | 输入与时间 |
|---|---|---|
| `prim` | `prim() → Forest` | U，按分量堆扩展，O(n+mL) |
| `kruskal` | `kruskal() → Forest` | U，排序与并查集，O(n+mL) |
| `bfs` | `bfs(s) → Paths` | U/D，忽略权值，按边数计距离，O(n+m) |
| `bellman-ford` | `bellman_ford(s) → Paths?` | U/D，允许负边，仅检测从 s 可达的负环，O(n(n+m)) |
| `dijkstra` | `dijkstra(s) → Paths` | U/D，所有边必须非负，二叉堆，O(n+mL) |
| `floyd-warshall` | `floyd_warshall() → Matrix?` | U/D，允许负边，O(n³) |
| `johnson` | `johnson() → Matrix?` | U/D，超级源 Bellman–Ford 重赋权后逐点 Dijkstra，O(n(n+mL)) |
| `ford-fulkerson` | `ford_fulkerson(s,t) → Flow` | D，DFS 增广，流值为 F 时 O((F+1)(n+m)) |
| `dinic` | `dinic(s,t) → Flow` | D，分层网络、当前弧和阻塞流，O(n²m+n) |

- 两种最小生成树算法允许负权，返回 `Forest{cost,edges,components}`。不连通时给出最小生成森林，孤立点也计入分量数。
- 单源结果 `Paths{dist,parent,edge}` 分别为距离、前驱顶点和前驱边编号。源点及不可达点的前驱为 0、前驱边为 −1。恢复路径时先判断可达，再从目标沿 parent 回溯并反转。
- 两种全源算法检测任意分量中的负环。若无负环，矩阵第 u 行第 v 列为 u 到 v 的距离，CLI 按顶点顺序逐行打印 dist。无向负边可以往返形成负闭走。
- 最大流要求 s≠t，容量为非负整数。支持平行弧和相反方向的弧。`Flow{value,flow,source_side}` 给出总流量、每条原弧的流量和结束时残量网络中源点可达的顶点集，后者给出一组最小割的源侧。

### 边染色与平面性

| CLI | 方法 | 输入与结果 |
|---|---|---|
| `delta` | `bipartite_edge_coloring() → List` | U 二分多重图，使用 1 到 Δ |
| `misra-gries` | `misra_gries() → List` | U 简单图，至多 Δ+1 色，拒绝平行边和自环 |
| `dmp` | `dmp() → bool` | U，Demoucron–Malgrange–Pertuiset 平面性判定 |

染色输出 colors，按原边编号排列，同一顶点关联边的颜色两两不同。二分图先合并同侧度数之和不超过 Δ 的顶点，补虚边得到 Δ 正则图。奇数度时用 HK 取出完美匹配，偶数度时沿欧拉回路交替分边，再递归使用互不相交的色区间。Misra–Gries 逐边构造极大扇，交换双色交替路径，再旋转扇前缀。

DMP 先忽略自环并合并平行边，用 Tarjan 拆成块。每个非平凡块从初始环开始，重建未嵌入片段，优先选可容纳面最少的片段。若没有面能容纳其全部附着点则返回 NO，否则插入一条内部路径，把原面分成两个面，直到所有边嵌入。仅输出判定结果。此实现每轮重建片段和面关联，适合课程规模的图。

## 5. 用例与代码位置

| 文件 | 建议检查 |
|---|---|
| `cases/undirected.txt` | 两个共用顶点 3 的三角形。唯一割点 3，无桥，两个块，存在欧拉回路及强连通定向，MST 权值 7 |
| `cases/bipartite.txt` | 三种最大匹配均为 3，Δ 边染色使用 3 色 |
| `cases/postman.txt` | 开放欧拉迹存在，最优闭合邮递费用 18 |
| `cases/negative.txt` | 有负边、平行弧和不可达点。源点 1 距离为 0、2、−2、1、INF |
| `cases/flow.txt` | 两种最大流值均为 5 |
| `cases/k33.txt` | 完全二分图 K₃,₃，DMP 返回 NO |

- `include/graph.hpp` 定义公开接口和返回类型。实现按主题放在 `include/graph/`，其中 `weighted_matching.inc` 是邮递算法内部的带权完美匹配实现，复制库时须一起保留。
- `tests/test.cpp` 含固定反例、异常检查、400 张固定种子小图。对小图穷举匹配和奇点配对，逐边验证路线、染色、覆盖及支配性质，并比较不同算法的结果。
- 可选的 `python tests/compare.py` 需要 Python 和 NetworkX，开发时使用 NetworkX 3.7。它编译 `tests/oracle_driver.cpp`，先用子集动态规划核对 14,000 组带权配对，再对 6,000 张图核对平面性、最大匹配数和邮递费用，同时检查染色。默认脚本不执行这一步。
- 原来的 `src/` 为独立 OJ 练习，未参与库构建，部分文件含各自的 main。请按脚本分别编译入口文件，避免把全部 cpp 链接到同一程序。

## 6. 深度与规模测试

Tarjan 割点、桥和块、SCC、强连通定向、两种最大流、匈牙利和 HK 都用堆上的显式栈或路径数组。一般图花算法用队列和循环增广。邮递路线内部的带权花算法也用显式栈遍历嵌套花。二分图边染色仍递归分治，递归深度为 O(log(Δ+1))，与 DFS 路径长度无关。

默认测试包含以下压力用例，无需调大系统栈。

- 100,000 点链检查割点、桥、块、SCC 和两种最大流。闭合成环后验证定向结果强连通。
- 100,000 点二分图的最后一次增广需要翻转先前的 49,999 对匹配，分别验证匈牙利和 HK 的完整配对。
- 20,000 点、60,000 边的有向和无向图，在生成环上加入随机边以保留已知答案。
- 300 张小型随机流网络，枚举源汇割，比较两种最大流的流值和源侧所确定的割容量。

在 Windows MinGW-w64 GCC 15.2 上，默认测试程序的栈保留量为 2 MiB。以下命令把栈限制到 1 MiB，也通过了上述测试。该链接参数适用于 Windows MinGW，常规使用无需添加。

```powershell
New-Item -ItemType Directory -Force build | Out-Null
g++ -std=c++17 -Iinclude tests/test.cpp '-Wl,--stack,1048576' -o build/smallstack.exe
.\build\smallstack.exe
```

压力测试规模不代表所有算法的容量上限。Floyd–Warshall 和 Johnson 返回完整矩阵，占 O(n²) 空间。邮递路线的带权花算法对奇度点数 k 需要 O(k²) 空间。Fleury、DMP 和一般图匹配在大图上开销较高。大规模欧拉遍历优先选 Hierholzer，二分图最大匹配优先选 HK，最大流优先选 Dinic。
