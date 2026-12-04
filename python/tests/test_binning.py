import subprocess
import sys

import numpy as np
import pytest
import scipy.sparse

import trivoroboost as tvb

from conftest import STEP


@pytest.fixture(scope="module")
def pair():
    """Two Poisson maps: B has twice A's intensity inside one square block."""
    rng = np.random.default_rng(3)
    n = 120
    i, j = np.indices((n, n))
    base = 30.0 / (1 + np.abs(i - j)) ** 1.2 + 0.1
    block = (i >= 30) & (i < 60) & (j >= 30) & (j < 60)
    sample = lambda lam: (lambda m: m + np.triu(m, 1).T)(np.triu(rng.poisson(lam)))
    return sample(base), sample(base * np.where(block, 2.0, 1.0)), block


def test_invariants(pair):
    a, b, _ = pair
    c = tvb.from_dense(a, b)
    assert c.symmetric and c.totals == [np.triu(a).sum(), np.triu(b).sum()]
    r = tvb.bin(c, threshold=15, runs=1, seed=4)
    for counts, density in zip(c.counts, r.density):
        per_bin = np.bincount(r.labels, weights=counts)
        assert per_bin.min() >= 15
        image = r.raster(density)
        np.testing.assert_allclose(np.triu(image).sum(), counts.sum(), rtol=1e-5)
    image = r.raster(r.log2_ratio)
    assert image.shape == a.shape and np.isfinite(image).all() and np.array_equal(image, image.T)
    assert np.all(r.log2_ratio_sd == 0)


def test_recovers_signal_and_beats_raw_ratio(pair):
    a, b, block = pair
    r = tvb.bin(tvb.from_dense(a, b), threshold=20, runs=20)
    image = r.raster(r.log2_ratio)
    shift = np.log2(np.triu(a).sum() / np.triu(b).sum())
    truth = np.where(block, -1.0, 0.0) - shift
    with np.errstate(divide="ignore", invalid="ignore"):
        raw = np.log2(a / b) - shift
    raw[~np.isfinite(raw)] = 0
    rmse = lambda m: np.sqrt(np.mean((m - truth) ** 2))
    assert rmse(image) < 0.5 * rmse(raw)
    z = r.raster(r.z)
    assert z[block].mean() < -1 and z[~block].mean() > z[block].mean() + 2


def test_reproducible_whatever_the_thread_count(pair):
    c = tvb.from_dense(*pair[:2])
    one = tvb.bin(c, runs=7, seed=11, threads=1)
    many = tvb.bin(c, runs=7, seed=11, threads=4)
    for name in ("log2_ratio", "log2_ratio_sd", "z", "bin_area", "labels"):
        np.testing.assert_array_equal(getattr(one, name), getattr(many, name))
    assert not np.array_equal(one.labels, tvb.bin(c, runs=1, seed=12).labels)


@pytest.mark.parametrize("policy", ["random", "distance", "nearest", "weakest"])
@pytest.mark.parametrize("criterion, threshold", [("count", 10), ("se", 0.5)])
def test_policies_and_criteria(pair, policy, criterion, threshold):
    c = tvb.from_dense(*pair[:2])
    r = tvb.bin(c, threshold=threshold, criterion=criterion, policy=policy, runs=1)
    sums = [np.bincount(r.labels, weights=k) for k in c.counts]
    if criterion == "count":
        assert min(s.min() for s in sums) >= threshold
    else:
        assert np.sqrt(1 / sums[0] + 1 / sums[1]).max() / np.log(2) <= threshold
    assert 1 < len(sums[0]) < len(c)


def test_single_map_sparse_input_and_table(pair):
    a = scipy.sparse.coo_matrix(np.triu(pair[0]))
    c = tvb.from_sparse(a)
    assert c.symmetric and len(c.counts) == 1
    r = tvb.bin(c, threshold=25, runs=3)
    frame = tvb.to_frame(r)
    assert list(frame.columns) == ["row", "col", "bin", "count_a", "density_a", "bin_area"] and len(frame) == a.nnz
    assert tvb.bin(c, threshold=0, runs=1).mean_bins == a.nnz
    assert tvb.bin(c, threshold=1e12, runs=1).mean_bins == 1


def test_rectangular_and_degenerate_inputs():
    rng = np.random.default_rng(0)
    m = rng.poisson(1.0, (30, 70))
    r = tvb.bin(tvb.from_dense(m), threshold=12, runs=2)
    assert not r.contacts.symmetric and r.raster(r.density[0]).shape == (30, 70)
    np.testing.assert_allclose(r.raster(r.density[0]).sum(), m.sum(), rtol=1e-5)
    line = np.zeros((6, 6))
    line[2, :] = 1
    chain = tvb.bin(tvb.from_dense(line, symmetric="no"), threshold=3, runs=1)
    assert chain.mean_bins in (1, 2) and np.bincount(chain.labels).min() >= 3
    single = np.zeros((4, 4))
    single[1, 2] = 5
    assert tvb.bin(tvb.from_dense(single, symmetric="no"), runs=1).mean_bins == 1
    with pytest.raises(ValueError, match="unknown policy"):
        tvb.bin(tvb.from_dense(m), policy="best")


def test_genomic_table_and_command_line(genome, tmp_path):
    r = tvb.bin(tvb.load(genome.paths["map.cool"], region="chrB:100,001-400,000"), runs=2)
    frame = tvb.to_frame(r)
    assert set(frame["chrom1"]) == {"chrB"} and frame["start1"].min() == 100_000 and frame["start2"].max() == 390_000
    out = str(tmp_path / "run")
    done = subprocess.run([sys.executable, "-m", "trivoroboost", genome.paths["map.hic"], genome.paths["map.mcool"], "-b", str(STEP), "-g", "chrB:100,001-400,000", "-r", "2", "-d", "-o", out], capture_output=True, text=True, check=True)
    assert '"points":' in done.stdout
    table = np.genfromtxt(out + ".bins.tsv", names=True, dtype=None, encoding=None)
    np.testing.assert_allclose(table["log2_ratio"], 0, atol=1e-6)
    np.testing.assert_array_equal(table["start1"], frame["start1"])
    assert np.load(out + ".density_a.npy").shape == (30, 30)
    listing = subprocess.run([sys.executable, "-m", "trivoroboost", "--list", genome.paths["map.hic"]], capture_output=True, text=True, check=True)
    assert "chrA\t1000000" in listing.stdout
    failed = subprocess.run([sys.executable, "-m", "trivoroboost", genome.paths["map.mcool"]], capture_output=True, text=True)
    assert failed.returncode == 1 and "choose a resolution" in failed.stderr
