"""Synthetic fixtures and deliberate perturbations. No person-level data required."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np
from scipy import sparse
from genedock import ROOT, FILES, sources, input_guard, destination
from genedock.engine import frequency, columns, transform, count_kernel, ridge, blend
from genedock.benchmark import augmented
from genedock.metrics import pairs, panel, compare, jack
from genedock.counts import similarity, counted
from genedock.controls import exchange, reassign
from genedock.counts import predict_fold
from genedock.network import kernel


class Gate(unittest.TestCase):

    def test_only_four(self):
        self.assertEqual(len(FILES), 4)
        self.assertEqual(tuple(sources()), FILES)
        for entry in sources().values():
            self.assertEqual(len(entry['sha256']), 64)
            self.assertTrue(entry['url'].startswith('https://'))

    def test_stray(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p / 'extra').touch()
            self.assertRaises(ValueError, input_guard, p)

    def test_tampering(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            for f in FILES:
                (p / f).write_bytes(b'bad')
            self.assertRaises(ValueError, input_guard, p)

    def test_no_overwrite(self):
        with TemporaryDirectory() as tmp:
            self.assertRaises(ValueError, destination, tmp)
            self.assertRaises(ValueError, destination, ROOT / 'invented')
            self.assertEqual(destination(Path(tmp) / 'fresh'), Path(tmp).resolve() / 'fresh')

    def test_no_links(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / 'link'
            try:
                p.symlink_to(ROOT)
            except (OSError, NotImplementedError):
                self.skipTest("File symlinks unavailable")
            self.assertRaises(ValueError, input_guard, p)
            self.assertRaises(ValueError, destination, p)


class Dictionary(unittest.TestCase):

    def setUp(self):
        a = np.zeros((210, 4))
        a[:10, 0] = 1
        a[11:13, 1] = 1
        a[11, 2] = 1
        self.x = sparse.csr_matrix(a)
        self.s = np.repeat(np.arange(21), 10)

    def test_exact_cutoff(self):
        c, u = frequency(self.x, self.s, [0], 10)
        self.assertEqual(list(c), [False, True, False, False])
        self.assertEqual(list(u), [True, False, False, True])

    def test_exclude_two(self):
        c, u = frequency(self.x, self.s, [0, 1], 10)
        self.assertTrue(u.all() and (not c.any()))

    def test_unseen(self):
        a, b = frequency(self.x, self.s, [0], 10)
        x = self.x.toarray()
        x[:10] = 1
        c, d = frequency(sparse.csr_matrix(x), self.s, [0], 10)
        np.testing.assert_equal(c, a)
        np.testing.assert_equal(b, d)

    def test_partition(self):
        mask = np.array([False, True, False, True])
        self.assertEqual((columns(self.x, mask) + columns(self.x, ~mask) != self.x).nnz, 0)
        self.assertEqual(columns(self.x, mask).nnz, 2)

    def test_zero_retained_in_denominator(self):
        s = np.r_[self.s, 1]
        x = sparse.vstack([self.x, sparse.csr_matrix((1, 4))])
        c, _ = frequency(x, s, [0], 10)
        self.assertFalse(c[1])

    def test_invalid(self):
        for val in (0, 1000, 0.01, True):
            self.assertRaises(ValueError, frequency, self.x, self.s, [1], val)
        self.assertRaises(ValueError, frequency, self.x, self.s, [], 10)

    def test_constant_training(self):
        train = self.s != 0
        out = transform(*self.x.toarray().T[:3], train)
        np.testing.assert_array_equal(out[:, 0], np.zeros(len(out)))
        np.testing.assert_allclose(out[train, 1:].std(0), 1.0)

    def test_standardise(self):
        a = self.x.toarray()[:, :3]
        train = self.s != 0
        v = transform(*a.T, train)
        a[:10] = 1000000.0
        np.testing.assert_array_equal(v[train], transform(*a.T, train)[train])

    def test_bad_counts(self):
        z = np.arange(10)
        self.assertRaises(ValueError, transform, z, -z, z, z < 9)

    def test_count_formula(self):
        train = self.s != 0
        xc = self.x[:, :2]
        xr = self.x[:, 2:]
        z = np.c_[xc.getnnz(1), xr.getnnz(1), self.s]
        np.testing.assert_allclose(count_kernel(xc, xr, self.s, train), counted(z, train, (1.0, 1.0, 1.0)), atol=1e-12)


class Algebra(unittest.TestCase):

    def setUp(self):
        self.g = np.random.default_rng(51)
        self.x = self.g.normal(size=(80, 30))
        self.k = kernel(self.x)
        self.y = np.arange(80) % 2
        self.tr = np.arange(80) % 5 != 2

    def test_augmented(self):
        for penalty in (1.0, 10.0, 100.0):
            np.testing.assert_allclose(ridge(self.k, self.y, self.tr, penalty), augmented(self.k, self.y, self.tr, penalty), atol=1e-11)

    def test_centered(self):
        np.testing.assert_allclose(ridge(self.k, self.y, self.tr), predict_fold(self.k, self.y, self.tr, ~self.tr), atol=1e-11)

    def test_held_labels(self):
        y = self.y.copy()
        y[~self.tr] = 1 - y[~self.tr]
        np.testing.assert_array_equal(ridge(self.k, y, self.tr), ridge(self.k, self.y, self.tr))

    def test_no_test_square(self):
        c = self.k.copy()
        c[np.ix_(~self.tr, ~self.tr)] = np.nan
        np.testing.assert_array_equal(ridge(c, self.y, self.tr), ridge(self.k, self.y, self.tr))

    def test_scaling_equivalence(self):
        np.testing.assert_allclose(ridge(self.k * 0.5, self.y, self.tr), ridge(self.k, self.y, self.tr, 20.0), atol=1e-12)

    def test_diagonal_equivalence(self):
        np.testing.assert_allclose(ridge(self.k + np.eye(80), self.y, self.tr), ridge(self.k, self.y, self.tr, 11.0), atol=1e-12)

    def test_decomposition(self):
        v, r = ridge(self.k, self.y, self.tr, parts=(0.3 * self.k, 0.7 * self.k))
        self.assertTrue(np.isfinite(v - r).all())
        self.assertRaises(ValueError, ridge, self.k, self.y, self.tr, 10.0, (self.k, self.k))

    def test_intercept_no_features(self):
        np.testing.assert_allclose(ridge(np.zeros((80, 80)), self.y, self.tr), self.y[self.tr].mean())

    def test_zero_penalty(self):
        self.assertRaises(ValueError, ridge, self.k, self.y, self.tr, 0)

    def test_training_class(self):
        self.assertRaises(ValueError, ridge, self.k, self.y, self.y == 0)

    def test_similarity_implementation(self):
        x = sparse.csr_matrix([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [1.0, 0.0, 1.0]])
        p = sparse.csr_matrix([[1.0, 0.0], [1.0, 0.5], [0.0, 0.0]])
        np.testing.assert_allclose(blend(x, p), similarity(x, p), atol=1e-12)


class Evaluation(unittest.TestCase):

    def setUp(self):
        self.s = np.repeat(np.arange(4), 20)
        self.y = np.tile([1, 0], 40)
        self.all = np.ones(80, bool)
        self.z = np.zeros(80)
        self.pred = {'a': self.y, 'b': self.z}
        self.co = {'d': ('a', 'b')}

    def test_ties(self):
        q = compare(self.y, self.s, self.all, self.pred, self.co)
        self.assertEqual(q['models']['b']['auc'], 0.5)
        self.assertEqual(q['contrasts']['d']['net_points'], 200)
        self.assertEqual(q['sample']['pairs'], 400)

    def test_sign(self):
        q = compare(self.y, self.s, self.all, {'a': -self.y, 'b': self.y}, self.co)
        self.assertEqual(q['contrasts']['d']['delta'], -1)
        np.testing.assert_equal(q['contrasts']['d']['fixed_95'], [-1.0, -1.0])

    def test_too_small(self):
        self.assertRaises(ValueError, pairs, self.y, self.s, self.s == 1)
        self.assertRaises(ValueError, pairs, self.y, self.s, np.arange(80) % 20 < 4)

    def test_exact_match(self):
        mask = np.arange(80) // 2
        a, b, g = pairs(self.y, self.s, self.all, mask)
        self.assertEqual(len(a), 40)
        self.assertTrue(np.array_equal(mask[a], mask[b]))

    def test_equal_site(self):
        q = compare(self.y, self.s, self.all, self.pred, self.co)
        self.assertEqual(q['sample']['effective_sites'], 4)
        self.assertEqual(q['contrasts']['d']['equal_delta'], 0.5)

    def test_missing(self):
        a = self.y.astype(float)
        a[0] = np.nan
        self.assertRaises(ValueError, panel, self.y, self.s, self.all, {'x': a})

    def test_jackknife(self):
        z = jack(0.0, np.array([-1.0, 0.0, 1.0]))
        self.assertAlmostEqual(z['se'], np.sqrt(4 / 3))
        self.assertEqual((z['positive'], z['negative'], z['zero']), (1, 1, 1))

    def test_no_shuffle_outside(self):
        ix = self.s < 2
        keys = np.c_[self.s, np.arange(80) % 3]
        o, stats = exchange(keys, ix, 13, 4)
        self.assertEqual(stats['movable'], 40)
        self.assertTrue((o[:, ~ix] == np.arange(80)[~ix]).all())
        self.assertTrue((keys[o] == keys).all())

    def test_no_movable(self):
        self.assertRaises(ValueError, exchange, np.arange(80)[:, None], self.all, 2, 10)

    def test_shuffle_null(self):
        p = {'direct': self.y, 'graph': self.y}
        v = {k: self.z for k in p}
        r = reassign(self.y, self.s, self.all, self.z, p, v, self.s[:, None], 33, 7)
        self.assertEqual(r['arms']['direct']['ties'], 33)
        self.assertEqual(r['arms']['graph']['add_one'], 1.0)

    def test_shuffle_detection(self):
        p = {'direct': self.y, 'graph': self.y}
        r = reassign(self.y, self.s, self.all, self.z, p, p, self.s[:, None], 49, 4)
        self.assertEqual(r['arms']['direct']['matching_or_better'], 0)
        self.assertEqual(r['arms']['graph']['omitted_points'], 0)

    def test_fixture_rare_repeats(self):
        s = np.repeat(np.arange(4), 120)
        y = np.arange(480) % 2
        x = sparse.csr_matrix(np.tile(np.eye(120), (4, 1)))
        common, absent = frequency(x, s, [0], 10)
        self.assertFalse(common.any() or absent.any())
        tr = s != 0
        base = np.ones((480, 480))
        v = ridge(base + kernel(x), y, tr)
        self.assertGreater(v[y[~tr] == 1].min(), v[y[~tr] == 0].max())

    def test_fixture_private_genes(self):
        tr = self.s > 0
        v = ridge(np.ones((80, 80)) + np.eye(80), self.y, tr)
        np.testing.assert_allclose(v, 0.5, atol=1e-12)
