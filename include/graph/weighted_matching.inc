// Included inside namespace graph. Edmonds' primal-dual algorithm on a
// complete even-order graph. Indices above n represent contracted blossoms.
namespace detail
{
class WeightedMatching
{
    struct Link
    {
        int u = 0, v = 0;
        Weight w = 0;
    };
    int n, last;
    std::vector<std::vector<Link>> g;
    std::vector<List> child, owner;
    List mate, base, parent, state, slack, seen;
    std::vector<Weight> dual;
    std::queue<int> q;
    int stamp = 0;
    static constexpr int outer = 0, inner = 1, free_node = -1;
    Weight gap(Link e) const
    {
        return dual[e.u] + dual[e.v] - 2 * e.w;
    }
    void update(int u, int b)
    {
        if (!slack[b] || gap(g[u][b]) < gap(g[slack[b]][b]))
            slack[b] = u;
    }
    void recompute(int b)
    {
        slack[b] = 0;
        for (int u = 1; u <= n; ++u)
            if (g[u][b].w && base[u] != b && state[base[u]] == outer)
                update(u, b);
    }
    // Nested blossoms form a tree. Reuse heap storage across traversals.
    List pending;
    std::vector<std::pair<int, int>> pairs;
    template <class Visit> void traverse(int root, Visit visit)
    {
        pending.push_back(root);
        while (!pending.empty())
        {
            int b = pending.back();
            pending.pop_back();
            visit(b);
            if (b > n)
                pending.insert(pending.end(), child[b].rbegin(), child[b].rend());
        }
    }
    void enqueue(int b)
    {
        traverse(b, [&](int x) {
            if (x <= n)
                q.push(x);
        });
    }
    void assign(int b, int top)
    {
        traverse(b, [&](int x) { base[x] = top; });
    }
    // Orient the odd cycle so that the prefix before entry is even.
    int prefix(int b, int entry)
    {
        auto &cycle = child[b];
        int i = std::find(cycle.begin(), cycle.end(), entry) - cycle.begin();
        if (i % 2)
        {
            std::reverse(cycle.begin() + 1, cycle.end());
            i = int(cycle.size()) - i;
        }
        return i;
    }
    void pair_to(int from, int to)
    {
        pairs.emplace_back(from, to);
        while (!pairs.empty())
        {
            auto [u, v] = pairs.back();
            pairs.pop_back();
            Link e = g[u][v];
            mate[u] = e.v;
            if (u <= n)
                continue;
            int entry = owner[u][e.u], k = prefix(u, entry);
            auto &cycle = child[u];
            // Save child IDs before rotating the parent cycle.
            pairs.emplace_back(entry, v);
            for (int i = k - 1; i >= 0; --i)
                pairs.emplace_back(cycle[i], cycle[i ^ 1]);
            std::rotate(cycle.begin(), cycle.begin() + k, cycle.end());
        }
    }
    void augment(int u, int v)
    {
        while (u)
        {
            int next = base[mate[u]];
            pair_to(u, v);
            if (!next)
                break;
            v = next;
            u = base[parent[next]];
            pair_to(next, u);
        }
    }
    int ancestor(int u, int v)
    {
        ++stamp;
        while (u || v)
        {
            if (u)
            {
                if (seen[u] == stamp)
                    return u;
                seen[u] = stamp;
                u = base[mate[u]];
                if (u)
                    u = base[parent[u]];
            }
            std::swap(u, v);
        }
        return 0;
    }
    void contract(int u, int v, int root)
    {
        int b = n + 1;
        while (b <= last && base[b])
            ++b;
        last = std::max(last, b);
        dual[b] = 0;
        state[b] = outer;
        mate[b] = mate[root];
        auto &cycle = child[b];
        cycle = {root};
        auto arm = [&](int x) {
            while (x != root)
            {
                cycle.push_back(x);
                int y = base[mate[x]];
                cycle.push_back(y);
                enqueue(y);
                x = base[parent[y]];
            }
        };
        arm(u);
        std::reverse(cycle.begin() + 1, cycle.end());
        arm(v);
        assign(b, b);
        for (int x = 1; x <= last; ++x)
            g[b][x] = g[x][b] = Link{};
        std::fill(owner[b].begin(), owner[b].end(), 0);
        for (int c : cycle)
        {
            for (int x = 1; x <= last; ++x)
                if (g[c][x].w && (!g[b][x].w || gap(g[c][x]) < gap(g[b][x])))
                {
                    g[b][x] = g[c][x];
                    g[x][b] = g[x][c];
                }
            for (int x = 1; x <= n; ++x)
                if (owner[c][x])
                    owner[b][x] = c;
        }
        recompute(b);
    }
    void expand(int b)
    {
        auto &cycle = child[b];
        for (int c : cycle)
            assign(c, c);
        int entry = owner[b][g[b][parent[b]].u], k = prefix(b, entry);
        for (int i = 0; i < k; i += 2)
        {
            int x = cycle[i], y = cycle[i + 1];
            parent[x] = g[y][x].u;
            state[x] = inner;
            state[y] = outer;
            slack[x] = 0;
            recompute(y);
            enqueue(y);
        }
        state[entry] = inner;
        parent[entry] = parent[b];
        for (int i = k + 1; i < int(cycle.size()); ++i)
        {
            int x = cycle[i];
            state[x] = free_node;
            recompute(x);
        }
        base[b] = 0;
    }
    bool tight(Link e)
    {
        int u = base[e.u], v = base[e.v];
        if (state[v] == free_node)
        {
            parent[v] = e.u;
            state[v] = inner;
            int x = base[mate[v]];
            slack[v] = slack[x] = 0;
            state[x] = outer;
            enqueue(x);
        }
        else if (state[v] == outer)
        {
            int root = ancestor(u, v);
            if (!root)
            {
                augment(u, v);
                augment(v, u);
                return true;
            }
            contract(u, v, root);
        }
        return false;
    }
    void phase()
    {
        std::fill(state.begin(), state.end(), free_node);
        std::fill(slack.begin(), slack.end(), 0);
        q = {};
        for (int b = 1; b <= last; ++b)
            if (base[b] == b && !mate[b])
            {
                state[b] = outer;
                parent[b] = 0;
                enqueue(b);
            }
        while (true)
        {
            while (!q.empty())
            {
                int u = q.front();
                q.pop();
                if (state[base[u]] == inner)
                    continue;
                for (int v = 1; v <= n; ++v)
                    if (base[u] != base[v])
                    {
                        if (!gap(g[u][v]))
                        {
                            if (tight(g[u][v]))
                                return;
                        }
                        else
                            update(u, base[v]);
                    }
            }
            // Move duals to the next tight edge or zero-dual inner blossom.
            Weight d = std::numeric_limits<Weight>::max();
            for (int b = 1; b <= last; ++b)
                if (base[b] == b)
                {
                    if (b > n && state[b] == inner)
                        d = std::min(d, dual[b] / 2);
                    if (slack[b] && state[b] != inner)
                        d = std::min(d, gap(g[slack[b]][b]) / (state[b] == outer ? 2 : 1));
                }
            if (d == std::numeric_limits<Weight>::max())
                throw std::logic_error("no perfect matching");
            for (int u = 1; u <= n; ++u)
            {
                if (state[base[u]] == outer)
                    dual[u] -= d;
                if (state[base[u]] == inner)
                    dual[u] += d;
            }
            for (int b = n + 1; b <= last; ++b)
                if (base[b] == b)
                {
                    if (state[b] == outer)
                        dual[b] += 2 * d;
                    if (state[b] == inner)
                        dual[b] -= 2 * d;
                }
            for (int b = 1; b <= last; ++b)
                if (base[b] == b && slack[b] && base[slack[b]] != b && !gap(g[slack[b]][b]))
                    if (tight(g[slack[b]][b]))
                        return;
            for (int b = n + 1; b <= last; ++b)
                if (base[b] == b && state[b] == inner && !dual[b])
                    expand(b);
        }
    }

  public:
    explicit WeightedMatching(const Matrix &cost)
        : n(cost.size()), last(n), g(2 * n + 1, std::vector<Link>(2 * n + 1)), child(g.size()),
          owner(g.size(), List(n + 1)), mate(g.size()), base(g.size()), parent(g.size()), state(g.size()),
          slack(g.size()), seen(g.size()), dual(g.size())
    {
        Weight cap = 1;
        for (auto &row : cost)
            for (auto w : row)
                cap = std::max(cap, w + 1);
        for (int u = 1; u <= n; ++u)
        {
            base[u] = owner[u][u] = u;
            dual[u] = cap;
            for (int v = 1; v <= n; ++v)
                if (u != v)
                    g[u][v] = {u, v, cap - cost[u - 1][v - 1]};
        }
    }
    List solve()
    {
        for (int i = 0; i < n / 2; ++i)
            phase();
        List result;
        for (int i = 1; i <= n; ++i)
            result.push_back(mate[i] - 1);
        return result;
    }
};
} // namespace detail
