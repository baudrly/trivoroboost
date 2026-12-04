"""Every reader must return exactly the counts that were written, for every kind of extract."""

import numpy as np
import pytest

import trivoroboost as tvb

from conftest import CHROMS, STEP, dense

GENOMIC = ["map.cool", "map.mcool", "map.hic", "map.bg2", "map.bg2.gz", "map.pairs", "map.matrix"]


def load(genome, name, **query):
    extra = {"bins": genome.paths["map_abs.bed"]} if name == "map.matrix" else {}
    needs_resolution = name in ("map.mcool", "map.hic", "map.pairs")
    return tvb.load(genome.paths[name], resolution=STEP if needs_resolution else None, **extra, **query)


@pytest.mark.parametrize("name", GENOMIC)
def test_whole_chromosome(genome, name):
    c = load(genome, name, region="chrB")
    assert c.symmetric and c.axes == [("chrB", 0, STEP)] * 2
    np.testing.assert_array_equal(dense(c), genome.block("chrB", "chrB"))
    assert np.all(c.row <= c.col) and np.all(np.diff(c.row.astype(np.int64) * 10**6 + c.col) > 0)


@pytest.mark.parametrize("name", GENOMIC)
def test_sub_region(genome, name):
    c = load(genome, name, region="chrA:200,001-655,000")
    assert c.axes == [("chrA", 200_000, STEP)] * 2
    np.testing.assert_array_equal(dense(c), genome.block("chrA", "chrA", 200_000, 655_000, 200_000, 655_000))


@pytest.mark.parametrize("name", GENOMIC)
@pytest.mark.parametrize("first, second", [("chrA", "chrC"), ("chrC", "chrA"), ("chrB", "chrC")])
def test_between_chromosomes(genome, name, first, second):
    c = load(genome, name, region=first, region2=second)
    assert not c.symmetric and c.shape == genome.block(first, second).shape
    np.testing.assert_array_equal(dense(c), genome.block(first, second))


@pytest.mark.parametrize("name", GENOMIC)
def test_off_diagonal_rectangle(genome, name):
    c = load(genome, name, region="chrA:100,001-300,000", region2="chrA:600,001-1,000,000")
    np.testing.assert_array_equal(dense(c), genome.block("chrA", "chrA", 100_000, 300_000, 600_000, 1_000_000))
    flipped = load(genome, name, region="chrA:600,001-1,000,000", region2="chrA:100,001-300,000")
    np.testing.assert_array_equal(dense(flipped), dense(c).T)


@pytest.mark.parametrize("name", GENOMIC)
def test_whole_genome(genome, name):
    c = load(genome, name)
    assert c.symmetric and c.axes is None
    np.testing.assert_array_equal(dense(c), genome.dense)


@pytest.mark.parametrize("name", ["map.mcool", "map.hic"])
def test_coarser_resolution(genome, name):
    c = tvb.load(genome.paths[name], resolution=2 * STEP, region="chrA")
    coarse = np.triu(genome.block("chrA", "chrA")).reshape(50, 2, 50, 2).sum(axis=(1, 3))
    np.testing.assert_array_equal(dense(c), coarse + np.triu(coarse, 1).T)
    kind, resolutions, chroms = tvb.describe(genome.paths[name])
    assert kind == name.split(".")[1] and sorted(resolutions) == [STEP, 2 * STEP] and chroms == list(CHROMS.items())


def test_mcool_group_path(genome):
    c = tvb.load(genome.paths["map.mcool"] + f"::/resolutions/{2 * STEP}", region="chrC")
    assert c.shape == (15, 15)


@pytest.mark.parametrize("name", ["chrA.dense.tsv", "chrA.npy", "chrA.fortran.npy", "chrA.coo.csv", "chrA.graal.txt"])
def test_plain_matrices(genome, name):
    c = tvb.load(genome.paths[name])
    assert c.symmetric and c.axes is None
    np.testing.assert_array_equal(dense(c), genome.block("chrA", "chrA"))


def test_two_formats_make_a_pair(genome):
    c = tvb.load(genome.paths["map.hic"], genome.paths["map.mcool"], resolution=STEP, region="chrB")
    np.testing.assert_array_equal(c.counts[0], c.counts[1])
    assert c.totals[0] == np.triu(genome.block("chrB", "chrB")).sum()


def test_errors_say_what_to_do(genome):
    with pytest.raises(ValueError, match="choose a resolution among"):
        tvb.load(genome.paths["map.mcool"], region="chrA")
    with pytest.raises(ValueError, match="resolution 5000 is not stored"):
        tvb.load(genome.paths["map.hic"], resolution=5000, region="chrA")
    with pytest.raises(ValueError, match="no chromosome 'chr9'"):
        tvb.load(genome.paths["map.cool"], region="chr9")
    with pytest.raises(ValueError, match="different regions"):
        tvb.load(genome.paths["map.cool"], genome.paths["chrA.npy"], region="chrA")
    with pytest.raises(ValueError, match="overlap"):
        tvb.load(genome.paths["map.hic"], resolution=STEP, region="chrA:1-500,000", region2="chrA:400,001-900,000")
    with pytest.raises(ValueError, match="No such file"):
        tvb.load("/nonexistent.cool")
