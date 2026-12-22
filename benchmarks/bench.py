"""Benchmark 8 bảng cho permconf-lab. Chạy: python3 -m benchmarks.bench"""

import random
from fractions import Fraction as F
from itertools import permutations
from math import factorial, log10

from permconf.core import (
    SCORE_FNS, allowed_edges, band_graph, block_graph, bottleneck_score,
    conformal_threshold, count_matchings, count_sum_le, edge_count,
    exact_coverage, feasible_partners, find_matching, hall_violator,
    is_graph_representable, matchings_bruteforce, min_bottleneck,
    partner_marginals, pruned_graph, random_graph, random_matrix,
    representability_census, sorting_matrix, sum_score,
    threshold_graph, threshold_set_bruteforce,
)


def fmt(x, nd=4):
    return f"{float(x):.{nd}f}"


def table1():
    print("== Bảng 1: tính biểu diễn được bằng đồ thị theo loại điểm (n=4) ==")
    rng = random.Random(11)
    mats = [random_matrix(4, rng) for _ in range(40)]
    for name, fn in SCORE_FNS.items():
        rep, tot = representability_census(mats, fn)
        print(f"  {name:12s} representable {rep}/{tot} = {rep / tot:.3f}")
    # phản ví dụ tường minh cho điểm tổng
    s = [[F(0), F(5), F(9), F(9)],
         [F(5), F(0), F(9), F(9)],
         [F(9), F(9), F(5), F(0)],
         [F(9), F(9), F(0), F(5)]]
    acc = threshold_set_bruteforce(s, F(10), sum_score)
    print(f"  phản ví dụ sum<=10: {len(acc)} hoán vị, representable="
          f"{is_graph_representable(acc, 4)}; bottleneck<=5: "
          f"{len(threshold_set_bruteforce(s, F(5)))} hoán vị, representable="
          f"{is_graph_representable(threshold_set_bruteforce(s, F(5)), 4)}")
    print(f"  (1,0,2,3) sum={sum_score(s, (1,0,2,3))} bottleneck="
          f"{bottleneck_score(s, (1,0,2,3))} -- tái hợp cạnh của hai hoán vị được nhận")


def table2():
    print("== Bảng 2: nén -- cạnh đồ thị so số hoán vị được nhận (band sorting) ==")
    for n in (8, 12, 16, 20):
        for w in (1, 2, 3):
            adj = band_graph(n, w)
            cnt = count_matchings(adj)
            print(f"  n={n:2d} w={w} cạnh={edge_count(adj):3d}/{n*n} "
                  f"hoán vị={cnt:>14d} log10={log10(cnt):6.2f} "
                  f"({factorial(n) / cnt:,.0f}x ít hơn n!)")


def table3():
    print("== Bảng 3: truy vấn đối tác khả thi -- SCC so vét cạn, cạnh chết ==")
    rng = random.Random(23)
    checked = mismatches = 0
    dead_fracs = []
    for _ in range(300):
        adj = random_graph(7, rng, 1, 2)
        brute = set()
        for p in matchings_bruteforce(adj):
            brute |= {(i, p[i]) for i in range(7)}
        checked += 1
        if allowed_edges(adj) != brute:
            mismatches += 1
        if brute and edge_count(adj):
            dead_fracs.append(1 - len(brute) / edge_count(adj))
    print(f"  300 đồ thị n=7 p=1/2: SCC khớp vét cạn {checked - mismatches}/{checked}")
    print(f"  tỉ lệ cạnh chết (không thuộc matching hoàn hảo nào) TB "
          f"{sum(dead_fracs) / len(dead_fracs):.3f} trên {len(dead_fracs)} đồ thị có matching")
    for p_num, p_den in ((1, 3), (1, 2), (2, 3)):
        rng = random.Random(29)
        fr, tot = [], 0
        for _ in range(200):
            adj = random_graph(9, rng, p_num, p_den)
            if find_matching(adj) is None:
                continue
            tot += 1
            fr.append(len(allowed_edges(adj)) / edge_count(adj))
        print(f"  n=9 p={p_num}/{p_den}: cạnh sống/cạnh TB {sum(fr) / len(fr):.3f} "
              f"({tot} đồ thị có matching), đếm sau tỉa không đổi: "
              f"{all(count_matchings(pruned_graph(a)) == count_matchings(a) for a in [random_graph(8, rng, 1, 2) for _ in range(20)])}")


def table4():
    print("== Bảng 4: độ phủ conformal chính xác -- liên tục, rời rạc có hoà, ngưỡng vô hạn ==")
    # phân phối rời rạc: điểm bottleneck của mô hình sorting n=6, eps in {-1,0,1}
    dist = {F(0): F(1, 8), F(1): F(1, 2), F(2): F(1, 4), F(3): F(1, 8)}
    for m in (9, 19, 49):
        for alpha in (F(1, 10), F(1, 5)):
            cov = exact_coverage(dist, m, alpha)
            from math import ceil
            k = ceil((m + 1) * (1 - alpha))
            print(f"  m={m:2d} alpha={float(alpha):.2f} k={k:2d} độ phủ rời rạc chính xác "
                  f"{fmt(cov)} (danh nghĩa {fmt(1 - alpha)}, liên tục k/(m+1)={fmt(F(k, m + 1))})")
    # alpha quá nhỏ so m: ngưỡng vô hạn
    cal = [F(i) for i in range(9)]
    print(f"  m=9 alpha=0.05: k=ceil(10*0.95)=10>m -> ngưỡng "
          f"{conformal_threshold(cal, F(1, 20))} (đồ thị đầy đủ, n! hoán vị)")
    print(f"  m=19 alpha=0.05: ngưỡng {conformal_threshold([F(i) for i in range(19)], F(1, 20))} "
          f"(= max hiệu chuẩn)")


def table5():
    print("== Bảng 5: độ phủ điều kiện và lệch phân phối (chính xác) ==")
    easy = {F(0): F(1, 2), F(1): F(1, 2)}
    hard = {F(1): F(1, 2), F(3): F(1, 2)}
    mix = {}
    for d in (easy, hard):
        for v, p in d.items():
            mix[v] = mix.get(v, F(0)) + p / 2
    m, alpha = 19, F(1, 10)
    print(f"  hỗn hợp 50/50 dễ/khó m={m} alpha=0.1: biên {fmt(exact_coverage(mix, m, alpha))}, "
          f"điều kiện dễ {fmt(exact_coverage(mix, m, alpha, easy))}, "
          f"khó {fmt(exact_coverage(mix, m, alpha, hard))}")
    hard2 = {F(2): F(1, 2), F(4): F(1, 2)}
    mix2 = {}
    for d, w in ((easy, F(9, 10)), (hard2, F(1, 10))):
        for v, p in d.items():
            mix2[v] = mix2.get(v, F(0)) + w * p
    print(f"  nhóm khó hiếm 10% (điểm 2/4): biên {fmt(exact_coverage(mix2, m, alpha))}, "
          f"dễ {fmt(exact_coverage(mix2, m, alpha, easy))}, "
          f"khó {fmt(exact_coverage(mix2, m, alpha, hard2))} -- biên đạt, điều kiện sụp")
    cal = {F(0): F(1, 4), F(1): F(1, 2), F(2): F(1, 4)}
    for shift in (0, 1, 2):
        test = {v + shift: p for v, p in cal.items()}
        print(f"  dịch điểm test +{shift}: độ phủ {fmt(exact_coverage(cal, 19, F(1, 10), test))}")


def table6():
    print("== Bảng 6: giá của biểu diễn được -- kích thước tập bottleneck so sum ==")
    # mô hình sorting n=8, eps_i in {-1,0,1} đều; hiệu chuẩn chính xác trên
    # phân phối điểm của hoán vị đúng (identity)
    rng = random.Random(37)
    n = 8
    # phân phối chính xác điểm bottleneck/sum của identity: max|eps|, sum|eps|
    from itertools import product
    bdist, sdist = {}, {}
    for eps in product((-1, 0, 1), repeat=n):
        p = F(1, 3 ** n)
        b = F(max(abs(e) for e in eps))
        ssum = F(sum(abs(e) for e in eps))
        bdist[b] = bdist.get(b, F(0)) + p
        sdist[ssum] = sdist.get(ssum, F(0)) + p
    m, alpha = 99, F(1, 10)
    # ngưỡng kỳ vọng: dùng phân vị quần thể mức k/(m+1) xấp xỉ bằng quantile thật
    def quantile(dist, level):
        acc = F(0)
        for v in sorted(dist):
            acc += dist[v]
            if acc >= level:
                return v
        return max(dist)
    instances = [sorting_matrix(n, [rng.choice((-1, 0, 1)) for _ in range(n)])
                 for _ in range(120)]
    for level in (F(1, 2), F(9, 10), F(99, 100)):
        tb, ts = quantile(bdist, level), quantile(sdist, level)
        sizes_b = [count_matchings(threshold_graph(s, tb)) for s in instances]
        sizes_s = [count_sum_le(s, ts) for s in instances]
        print(f"  mức {float(level):.2f}: ngưỡng bottleneck t={tb} sum T={ts}; "
              f"kích thước TB bottleneck {sum(sizes_b) / len(sizes_b):.1f} "
              f"so sum {sum(sizes_s) / len(sizes_s):.1f}")


def table7():
    print("== Bảng 7: tập rỗng, Hall, ngưỡng tối thiểu ==")
    rng = random.Random(41)
    empty = hall_ok = 0
    trials = 300
    for _ in range(trials):
        adj = random_graph(8, rng, 1, 3)
        if find_matching(adj) is None:
            empty += 1
            if hall_violator(adj) is not None:
                hall_ok += 1
    print(f"  đồ thị n=8 p=1/3: {empty}/{trials} không matching hoàn hảo, "
          f"Hall violator tồn tại {hall_ok}/{empty}")
    # instance khó hơn hiệu chuẩn: ngưỡng conformal dưới min bottleneck
    s = sorting_matrix(8, [3, -3, 3, -3, 3, -3, 3, -3])
    mb = min_bottleneck(s)
    for t in (F(1), F(2), mb):
        adj = threshold_graph(s, t)
        print(f"  instance lệch +-3: t={t} cạnh={edge_count(adj)} "
              f"hoán vị={count_matchings(adj)} (min bottleneck={mb})")


def table8():
    print("== Bảng 8: định vị mơ hồ -- khối, đối tác, biên phân phối cạnh ==")
    for blocks in ([8], [4, 4], [2, 2, 2, 2], [1, 1, 6], [1] * 8):
        adj = block_graph(blocks)
        partners = feasible_partners(adj)
        marg = partner_marginals(adj)
        print(f"  khối {blocks}: cạnh={edge_count(adj):2d} hoán vị={count_matchings(adj):6d} "
              f"đối tác/hàng={[len(p) for p in partners]} "
              f"biên cạnh max={fmt(max(marg.values())) if marg else '-'}")
    adj = band_graph(10, 2)
    marg = partner_marginals(adj)
    partners = feasible_partners(adj)
    print(f"  band n=10 w=2: hoán vị={count_matchings(adj)}, đối tác/hàng "
          f"{[len(p) for p in partners]}, biên cạnh trải "
          f"{fmt(min(marg.values()))}..{fmt(max(marg.values()))}, "
          f"tổng biên mỗi hàng = 1 chính xác: "
          f"{all(sum((p for (i, _), p in marg.items() if i == r), F(0)) == 1 for r in range(10))}")


if __name__ == "__main__":
    for fn in (table1, table2, table3, table4, table5, table6, table7, table8):
        fn()
