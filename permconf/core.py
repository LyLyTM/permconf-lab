"""Conformal prediction sets for permutations as bipartite matching graphs.

Exact small-scale reconstruction of the mechanism in arXiv:2612.34712
(abstract only): a bottleneck score assigns a permutation the nonconformity
of its worst selected edge, so at every threshold the accepted permutations
are exactly the perfect matchings of a bipartite graph with at most n^2
edges.  Split conformal calibration picks the threshold and gives
finite-sample marginal coverage under exchangeability.  The abstract also
characterises the scope: every threshold set of a permutation score is
graph-representable iff the score has bottleneck form.

Everything here is exact: ``Fraction`` scores/probabilities, bitmask DP
(permanent) counting, brute-force permutation enumeration as oracle, and
the Dulmage-Mendelsohn / SCC characterisation of allowed edges checked
against that oracle.
"""

from fractions import Fraction
from itertools import combinations, permutations
from math import ceil, factorial

F = Fraction


# ------------------------------------------------------------------ scores
def bottleneck_score(s, perm):
    """Worst selected edge: max_i s[i][perm[i]]."""
    return max(s[i][perm[i]] for i in range(len(perm)))


def sum_score(s, perm):
    return sum((s[i][perm[i]] for i in range(len(perm))), F(0))


def kth_score(s, perm, k=2):
    """k-th largest selected edge (k=1 is bottleneck, k=n is the minimum)."""
    vals = sorted((s[i][perm[i]] for i in range(len(perm))), reverse=True)
    return vals[k - 1]


SCORE_FNS = {
    "bottleneck": bottleneck_score,
    "sum": sum_score,
    "second_max": lambda s, p: kth_score(s, p, 2),
    "min_edge": lambda s, p: kth_score(s, p, len(p)),
}


def threshold_set_bruteforce(s, t, score_fn=bottleneck_score):
    """Oracle: every permutation whose score is <= t, by enumeration."""
    n = len(s)
    return {p for p in permutations(range(n)) if score_fn(s, p) <= t}


# ------------------------------------------------------------- graph form
def threshold_graph(s, t):
    """Adjacency bitmasks of admissible edges s[i][j] <= t (t=None: complete)."""
    n = len(s)
    if t is None:
        return [(1 << n) - 1] * n
    adj = []
    for i in range(n):
        mask = 0
        for j in range(n):
            if s[i][j] <= t:
                mask |= 1 << j
        adj.append(mask)
    return adj


def edge_count(adj):
    return sum(bin(m).count("1") for m in adj)


def count_matchings(adj):
    """Number of perfect matchings by bitmask DP over column subsets."""
    n = len(adj)
    dp = [0] * (1 << n)
    dp[0] = 1
    for mask in range(1 << n):
        i = bin(mask).count("1")  # next row to assign
        if i >= n or dp[mask] == 0:
            continue
        avail = adj[i] & ~mask
        while avail:
            bit = avail & -avail
            dp[mask | bit] += dp[mask]
            avail ^= bit
    return dp[(1 << n) - 1]


def find_matching(adj):
    """One perfect matching (tuple perm) or None, by augmenting paths."""
    n = len(adj)
    match_col = [-1] * n  # column -> row

    def augment(i, seen):
        avail = adj[i]
        while avail:
            bit = avail & -avail
            j = bit.bit_length() - 1
            avail ^= bit
            if seen[j]:
                continue
            seen[j] = True
            if match_col[j] == -1 or augment(match_col[j], seen):
                match_col[j] = i
                return True
        return False

    for i in range(n):
        if not augment(i, [False] * n):
            return None
    perm = [0] * n
    for j, i in enumerate(match_col):
        perm[i] = j
    return tuple(perm)


def matchings_bruteforce(adj):
    n = len(adj)
    return {p for p in permutations(range(n))
            if all((adj[i] >> p[i]) & 1 for i in range(n))}


def allowed_edges(adj):
    """Edges belonging to at least one perfect matching.

    Dulmage-Mendelsohn: fix a perfect matching, orient unmatched edges
    row->column and matched edges column->row; an unmatched edge is allowed
    iff its endpoints lie in one strongly connected component.  Returns a
    set of (i, j); empty when no perfect matching exists.
    """
    n = len(adj)
    perm = find_matching(adj)
    if perm is None:
        return set()
    matched = {(i, perm[i]) for i in range(n)}
    # vertices 0..n-1 rows, n..2n-1 columns
    graph = [[] for _ in range(2 * n)]
    rgraph = [[] for _ in range(2 * n)]
    for i in range(n):
        avail = adj[i]
        while avail:
            bit = avail & -avail
            j = bit.bit_length() - 1
            avail ^= bit
            if (i, j) in matched:
                u, v = n + j, i
            else:
                u, v = i, n + j
            graph[u].append(v)
            rgraph[v].append(u)
    # Kosaraju
    order, seen = [], [False] * (2 * n)

    def dfs(u):
        seen[u] = True
        for v in graph[u]:
            if not seen[v]:
                dfs(v)
        order.append(u)

    for u in range(2 * n):
        if not seen[u]:
            dfs(u)
    comp = [-1] * (2 * n)

    def rdfs(u, c):
        comp[u] = c
        for v in rgraph[u]:
            if comp[v] == -1:
                rdfs(v, c)

    c = 0
    for u in reversed(order):
        if comp[u] == -1:
            rdfs(u, c)
            c += 1
    out = set(matched)
    for i in range(n):
        avail = adj[i]
        while avail:
            bit = avail & -avail
            j = bit.bit_length() - 1
            avail ^= bit
            if comp[i] == comp[n + j]:
                out.add((i, j))
    return out


def feasible_partners(adj):
    """Per-row set of columns that occur in some perfect matching."""
    n = len(adj)
    partners = [set() for _ in range(n)]
    for i, j in allowed_edges(adj):
        partners[i].add(j)
    return partners


def pruned_graph(adj):
    """Adjacency keeping only allowed edges (same perfect matchings)."""
    n = len(adj)
    out = [0] * n
    for i, j in allowed_edges(adj):
        out[i] |= 1 << j
    return out


def partner_marginals(adj):
    """Exact P(edge in a uniform random perfect matching), as Fractions.

    Forward/backward subset DP: f[mask] counts assignments of the first
    popcount(mask) rows onto columns mask; g[mask] counts completions of
    the remaining rows given used columns mask.
    """
    n = len(adj)
    size = 1 << n
    f = [0] * size
    f[0] = 1
    for mask in range(size):
        i = bin(mask).count("1")
        if i >= n or f[mask] == 0:
            continue
        avail = adj[i] & ~mask
        while avail:
            bit = avail & -avail
            f[mask | bit] += f[mask]
            avail ^= bit
    total = f[size - 1]
    if total == 0:
        return {}
    g = [0] * size
    g[size - 1] = 1
    for mask in range(size - 1, -1, -1):
        i = bin(mask).count("1")
        if i >= n:
            continue
        avail = adj[i] & ~mask
        s = 0
        while avail:
            bit = avail & -avail
            s += g[mask | bit]
            avail ^= bit
        g[mask] = s
    out = {}
    for i in range(n):
        avail = adj[i]
        while avail:
            bit = avail & -avail
            j = bit.bit_length() - 1
            avail ^= bit
            cnt = 0
            for mask in range(size):
                if bin(mask).count("1") != i or (mask >> j) & 1:
                    continue
                cnt += f[mask] * g[mask | bit]
            if cnt:
                out[(i, j)] = F(cnt, total)
    return out


def hall_violator(adj):
    """Row subset S with |N(S)| < |S| of maximum deficiency, or None."""
    n = len(adj)
    best, best_def = None, 0
    for r in range(1, n + 1):
        for rows in combinations(range(n), r):
            neigh = 0
            for i in rows:
                neigh |= adj[i]
            deficiency = r - bin(neigh).count("1")
            if deficiency > best_def:
                best, best_def = rows, deficiency
    return best


def min_bottleneck(s):
    """Smallest threshold whose graph has a perfect matching."""
    vals = sorted({s[i][j] for i in range(len(s)) for j in range(len(s))})
    lo, hi = 0, len(vals) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if find_matching(threshold_graph(s, vals[mid])) is not None:
            hi = mid
        else:
            lo = mid + 1
    return vals[lo]


# ------------------------------------------------------- representability
def is_graph_representable(perm_set, n):
    """True iff perm_set equals the perfect matchings of its union graph.

    Necessary and sufficient recombination property: any perfect matching
    assembled from edges of accepted permutations must itself be accepted.
    """
    if not perm_set:
        return True  # empty graph (a row with no edges) represents it
    adj = [0] * n
    for p in perm_set:
        for i in range(n):
            adj[i] |= 1 << p[i]
    return matchings_bruteforce(adj) == set(perm_set)


def representability_census(matrices, score_fn):
    """Over all distinct score thresholds: (representable, total) counts."""
    rep = tot = 0
    for s in matrices:
        n = len(s)
        scores = sorted({score_fn(s, p) for p in permutations(range(n))})
        for t in scores:
            tot += 1
            if is_graph_representable(threshold_set_bruteforce(s, t, score_fn), n):
                rep += 1
    return rep, tot


# ------------------------------------------------------------ conformal
def conformal_threshold(cal_scores, alpha):
    """Split-conformal threshold: k-th smallest, k=ceil((m+1)(1-alpha)).

    Returns None for +infinity (k > m): the prediction graph is complete.
    """
    m = len(cal_scores)
    k = ceil((m + 1) * (1 - alpha))
    if k > m:
        return None
    if k < 1:
        k = 1
    return sorted(cal_scores)[k - 1]


def _compositions(m, parts):
    if parts == 1:
        yield (m,)
        return
    for first in range(m + 1):
        for rest in _compositions(m - first, parts - 1):
            yield (first,) + rest


def exact_coverage(dist, m, alpha, test_dist=None):
    """Exact P(test score <= conformal threshold) for iid calibration.

    ``dist`` maps score -> Fraction probability (calibration law);
    ``test_dist`` defaults to ``dist`` (exchangeability).  Enumerates all
    calibration count vectors with multinomial weights -- ties included,
    so discreteness shows up as conservativeness above 1-alpha.
    """
    if test_dist is None:
        test_dist = dist
    vals = sorted(dist)
    probs = [dist[v] for v in vals]
    k = ceil((m + 1) * (1 - alpha))
    total = F(0)
    for counts in _compositions(m, len(vals)):
        # multinomial weight
        weight = F(factorial(m))
        for c, p in zip(counts, probs):
            weight *= p ** c / factorial(c)
        if weight == 0:
            continue
        if k > m:
            cover = F(1)
        else:
            # k-th smallest calibration score
            acc = 0
            thr = vals[-1]
            for c, v in zip(counts, vals):
                acc += c
                if acc >= k:
                    thr = v
                    break
            cover = sum((p for v, p in test_dist.items() if v <= thr), F(0))
        total += weight * cover
    return total


def count_sum_le(s, cap):
    """Number of permutations with sum score <= cap, by subset DP over sums."""
    n = len(s)
    dp = [dict() for _ in range(1 << n)]
    dp[0][F(0)] = 1
    for mask in range(1 << n):
        i = bin(mask).count("1")
        if i >= n or not dp[mask]:
            continue
        for j in range(n):
            if (mask >> j) & 1:
                continue
            nxt = dp[mask | (1 << j)]
            w = s[i][j]
            for tot, cnt in dp[mask].items():
                new = tot + w
                if new <= cap:
                    nxt[new] = nxt.get(new, 0) + cnt
    return sum(dp[(1 << n) - 1].values())


# ------------------------------------------------------------- builders
def band_graph(n, w):
    """Sorting band: row i may take columns within w of i."""
    adj = []
    for i in range(n):
        mask = 0
        for j in range(max(0, i - w), min(n, i + w + 1)):
            mask |= 1 << j
        adj.append(mask)
    return adj


def block_graph(block_sizes):
    """Disjoint complete bipartite blocks along the diagonal."""
    n = sum(block_sizes)
    adj = [0] * n
    start = 0
    for b in block_sizes:
        mask = 0
        for j in range(start, start + b):
            mask |= 1 << j
        for i in range(start, start + b):
            adj[i] = mask
        start += b
    return adj


def sorting_matrix(n, eps):
    """Score s[i][j] = |j - (i + eps[i])|: displacement from predicted rank."""
    return [[F(abs(j - (i + eps[i]))) for j in range(n)] for i in range(n)]


def random_matrix(n, rng, hi=9):
    return [[F(rng.randrange(hi + 1)) for _ in range(n)] for _ in range(n)]


def random_graph(n, rng, p_num, p_den=2):
    adj = []
    for _ in range(n):
        mask = 0
        for j in range(n):
            if rng.randrange(p_den) < p_num:
                mask |= 1 << j
        adj.append(mask)
    return adj
