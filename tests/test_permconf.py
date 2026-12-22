import random
import unittest
from fractions import Fraction as F
from itertools import permutations
from math import factorial

from permconf.core import (
    SCORE_FNS, allowed_edges, band_graph, block_graph, bottleneck_score,
    conformal_threshold, count_matchings, count_sum_le, edge_count,
    exact_coverage, feasible_partners, find_matching, hall_violator,
    is_graph_representable, matchings_bruteforce, min_bottleneck,
    partner_marginals, pruned_graph, random_graph, random_matrix,
    representability_census, sorting_matrix, sum_score, threshold_graph,
    threshold_set_bruteforce,
)


class TestGraphForm(unittest.TestCase):
    def test_threshold_set_equals_matchings(self):
        rng = random.Random(3)
        for _ in range(30):
            s = random_matrix(6, rng)
            for t in (F(2), F(4), F(6)):
                adj = threshold_graph(s, t)
                self.assertEqual(matchings_bruteforce(adj),
                                 threshold_set_bruteforce(s, t))
                self.assertEqual(count_matchings(adj),
                                 len(threshold_set_bruteforce(s, t)))

    def test_complete_and_empty(self):
        self.assertEqual(count_matchings(band_graph(1, 0)), 1)
        adj = threshold_graph(random_matrix(5, random.Random(1)), None)
        self.assertEqual(count_matchings(adj), factorial(5))
        self.assertEqual(edge_count(adj), 25)

    def test_band_counts_known(self):
        # w=1 band = Fibonacci-like: n=8 -> 34, n=12 -> 233
        self.assertEqual(count_matchings(band_graph(8, 1)), 34)
        self.assertEqual(count_matchings(band_graph(12, 1)), 233)
        self.assertEqual(count_matchings(block_graph([4, 4])), 576)
        self.assertEqual(count_matchings(block_graph([1, 1, 6])), 720)

    def test_find_matching_valid_or_none(self):
        rng = random.Random(5)
        for _ in range(100):
            adj = random_graph(8, rng, 1, 3)
            p = find_matching(adj)
            if count_matchings(adj) == 0:
                self.assertIsNone(p)
            else:
                self.assertTrue(all((adj[i] >> p[i]) & 1 for i in range(8)))


class TestRepresentability(unittest.TestCase):
    def test_bottleneck_always_representable(self):
        rng = random.Random(11)
        mats = [random_matrix(4, rng) for _ in range(15)]
        rep, tot = representability_census(mats, bottleneck_score)
        self.assertEqual(rep, tot)

    def test_sum_counterexample(self):
        s = [[F(0), F(5), F(9), F(9)],
             [F(5), F(0), F(9), F(9)],
             [F(9), F(9), F(5), F(0)],
             [F(9), F(9), F(0), F(5)]]
        acc = threshold_set_bruteforce(s, F(10), sum_score)
        self.assertEqual(len(acc), 3)
        self.assertFalse(is_graph_representable(acc, 4))
        # recombination of accepted edges is rejected by sum, accepted by bottleneck
        self.assertNotIn((1, 0, 2, 3), acc)
        self.assertIn((1, 0, 2, 3), threshold_set_bruteforce(s, F(5)))

    def test_other_scores_not_always(self):
        rng = random.Random(11)
        mats = [random_matrix(4, rng) for _ in range(40)]
        for name in ("sum", "second_max", "min_edge"):
            rep, tot = representability_census(mats, SCORE_FNS[name])
            self.assertLess(rep, tot, name)


class TestQueries(unittest.TestCase):
    def test_allowed_edges_scc_vs_brute(self):
        rng = random.Random(23)
        for _ in range(120):
            adj = random_graph(7, rng, 1, 2)
            brute = set()
            for p in matchings_bruteforce(adj):
                brute |= {(i, p[i]) for i in range(7)}
            self.assertEqual(allowed_edges(adj), brute)

    def test_pruning_preserves_count(self):
        rng = random.Random(29)
        for _ in range(60):
            adj = random_graph(8, rng, 1, 2)
            self.assertEqual(count_matchings(pruned_graph(adj)),
                             count_matchings(adj))

    def test_feasible_partners_blocks(self):
        partners = feasible_partners(block_graph([1, 1, 6]))
        self.assertEqual([len(p) for p in partners], [1, 1, 6, 6, 6, 6, 6, 6])

    def test_marginals_exact(self):
        adj = band_graph(8, 2)
        marg = partner_marginals(adj)
        total = count_matchings(adj)
        for i in range(8):
            row = sum((p for (r, _), p in marg.items() if r == i), F(0))
            self.assertEqual(row, 1)
        for j in range(8):
            col = sum((p for (_, c), p in marg.items() if c == j), F(0))
            self.assertEqual(col, 1)
        # every marginal is count/total with integer count
        for p in marg.values():
            self.assertEqual((p * total).denominator, 1)
        self.assertEqual(set(marg), allowed_edges(adj))

    def test_hall(self):
        rng = random.Random(41)
        for _ in range(100):
            adj = random_graph(8, rng, 1, 3)
            viol = hall_violator(adj)
            if find_matching(adj) is None:
                self.assertIsNotNone(viol)
                neigh = 0
                for i in viol:
                    neigh |= adj[i]
                self.assertLess(bin(neigh).count("1"), len(viol))
            else:
                self.assertIsNone(viol)

    def test_min_bottleneck(self):
        rng = random.Random(7)
        for _ in range(30):
            s = random_matrix(6, rng)
            mb = min_bottleneck(s)
            self.assertEqual(mb, min(bottleneck_score(s, p)
                                     for p in permutations(range(6))))
            self.assertGreater(count_matchings(threshold_graph(s, mb)), 0)


class TestConformal(unittest.TestCase):
    def test_threshold_rule(self):
        cal = [F(i) for i in range(19)]
        self.assertEqual(conformal_threshold(cal, F(1, 10)), F(17))
        self.assertIsNone(conformal_threshold(cal[:9], F(1, 20)))
        self.assertEqual(conformal_threshold(cal, F(1, 20)), F(18))

    def test_exact_coverage_at_least_nominal(self):
        dist = {F(0): F(1, 8), F(1): F(1, 2), F(2): F(1, 4), F(3): F(1, 8)}
        for m in (9, 19, 49):
            for alpha in (F(1, 10), F(1, 5)):
                self.assertGreaterEqual(exact_coverage(dist, m, alpha), 1 - alpha)

    def test_ties_make_conservative(self):
        # one atom: coverage is 1, far above nominal
        self.assertEqual(exact_coverage({F(1): F(1)}, 19, F(1, 10)), 1)
        dist = {F(0): F(1, 8), F(1): F(1, 2), F(2): F(1, 4), F(3): F(1, 8)}
        self.assertGreater(exact_coverage(dist, 19, F(1, 10)), F(9, 10))

    def test_shift_breaks_coverage(self):
        cal = {F(0): F(1, 4), F(1): F(1, 2), F(2): F(1, 4)}
        shifted = {v + 2: p for v, p in cal.items()}
        self.assertLess(exact_coverage(cal, 19, F(1, 10), shifted), F(1, 2))

    def test_conditional_gap(self):
        easy = {F(0): F(1, 2), F(1): F(1, 2)}
        hard = {F(1): F(1, 2), F(3): F(1, 2)}
        mix = {}
        for d in (easy, hard):
            for v, p in d.items():
                mix[v] = mix.get(v, F(0)) + p / 2
        cov_e = exact_coverage(mix, 19, F(1, 10), easy)
        cov_h = exact_coverage(mix, 19, F(1, 10), hard)
        self.assertGreater(cov_e, cov_h)


class TestSumCounting(unittest.TestCase):
    def test_count_sum_le_vs_brute(self):
        rng = random.Random(13)
        for _ in range(20):
            s = random_matrix(7, rng)
            for cap in (F(10), F(20), F(30)):
                brute = sum(1 for p in permutations(range(7))
                            if sum_score(s, p) <= cap)
                self.assertEqual(count_sum_le(s, cap), brute)

    def test_sorting_matrix_identity_scores(self):
        eps = [1, -1, 0, 1, 0, -1, 0, 1]
        s = sorting_matrix(8, eps)
        ident = tuple(range(8))
        self.assertEqual(bottleneck_score(s, ident), F(1))
        self.assertEqual(sum_score(s, ident), F(5))


if __name__ == "__main__":
    unittest.main()
