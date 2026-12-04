import gzip

import numpy as np
import pandas as pd
import pytest

CHROMS = {"chrA": 1_000_000, "chrB": 600_000, "chrC": 295_000}
STEP = 10_000


class Genome:
    """A small three-chromosome Hi-C data set with known counts, written in every supported format."""

    def __init__(self, folder):
        rng = np.random.default_rng(7)
        self.sizes = {c: -(-n // STEP) for c, n in CHROMS.items()}
        self.offsets = dict(zip(CHROMS, np.cumsum([0, *self.sizes.values()])))
        n = sum(self.sizes.values())
        i, j = np.triu_indices(n)
        self.dense = np.zeros((n, n), dtype=np.int64)
        self.dense[i, j] = rng.poisson(40.0 / (1 + (j - i)) ** 1.1 + 0.15)
        self.dense = np.triu(self.dense) + np.triu(self.dense, 1).T
        counts = self.dense[i, j]
        keep = counts > 0
        chrom = np.repeat(list(CHROMS), list(self.sizes.values()))
        start = np.concatenate([np.arange(k) * STEP for k in self.sizes.values()])
        end = np.minimum(start + STEP, np.repeat(list(CHROMS.values()), list(self.sizes.values())))
        self.bins = pd.DataFrame({"chrom": chrom, "start": start, "end": end})
        self.pixels = pd.DataFrame({"bin1_id": i[keep], "bin2_id": j[keep], "count": counts[keep]})
        bg2 = pd.DataFrame({"chrom1": chrom[i[keep]], "start1": start[i[keep]], "end1": end[i[keep]], "chrom2": chrom[j[keep]], "start2": start[j[keep]], "end2": end[j[keep]], "count": counts[keep]})
        self.paths = {}
        path = lambda name: self.paths.setdefault(name, str(folder / name))

        import cooler

        cooler.create_cooler(path("map.cool"), self.bins, self.pixels, ordered=True)
        cooler.zoomify_cooler(path("map.cool"), path("map.mcool"), [STEP, 2 * STEP], chunksize=100_000)

        import hictkpy

        writer = hictkpy.hic.FileWriter(path("map.hic"), CHROMS, [STEP, 2 * STEP])
        writer.add_pixels(bg2)
        writer.finalize()

        bg2.to_csv(path("map.bg2"), sep="\t", header=False, index=False)
        with gzip.open(path("map.bg2.gz"), "wt") as handle:
            bg2.to_csv(handle, sep="\t", header=False, index=False)

        reads = bg2.loc[bg2.index.repeat(bg2["count"])]
        jitter = lambda column, width: reads[column].to_numpy() + rng.integers(1, width + 1, len(reads))
        width1 = np.minimum(STEP, reads["chrom1"].map(CHROMS).to_numpy() - reads["start1"].to_numpy())
        width2 = np.minimum(STEP, reads["chrom2"].map(CHROMS).to_numpy() - reads["start2"].to_numpy())
        with open(path("map.pairs"), "w") as handle:
            handle.write("## pairs format v1.0\n" + "".join(f"#chromsize: {c} {n}\n" for c, n in CHROMS.items()) + "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n")
            pd.DataFrame({"id": ".", "c1": reads["chrom1"], "p1": jitter("start1", width1), "c2": reads["chrom2"], "p2": jitter("start2", width2), "s1": "+", "s2": "-"}).to_csv(handle, sep="\t", header=False, index=False)

        self.bins.assign(number=np.arange(1, n + 1)).to_csv(path("map_abs.bed"), sep="\t", header=False, index=False)
        (self.pixels + [1, 1, 0]).to_csv(path("map.matrix"), sep="\t", header=False, index=False)

        a = self.block("chrA", "chrA")
        np.savetxt(path("chrA.dense.tsv"), a, fmt="%d", delimiter="\t")
        np.save(path("chrA.npy"), a.astype(np.int32))
        np.save(path("chrA.fortran.npy"), np.asfortranarray(a.astype(np.float64)))
        r, c = np.nonzero(np.triu(a))
        coo = np.c_[r, c, a[r, c]]
        np.savetxt(path("chrA.coo.csv"), coo, fmt="%d", delimiter=",", header="row,col,count", comments="")
        np.savetxt(path("chrA.graal.txt"), np.r_[[[len(a), len(a), len(coo)]], coo], fmt="%d", delimiter="\t")

    def span(self, chrom, start=0, end=None):
        """Global bin range of a region."""
        end = CHROMS[chrom] if end is None else end
        return self.offsets[chrom] + start // STEP, self.offsets[chrom] + -(-end // STEP)

    def block(self, chrom1, chrom2, start1=0, end1=None, start2=0, end2=None):
        (a, b), (c, d) = self.span(chrom1, start1, end1), self.span(chrom2, start2, end2)
        return self.dense[a:b, c:d]


@pytest.fixture(scope="session")
def genome(tmp_path_factory):
    return Genome(tmp_path_factory.mktemp("maps"))


def dense(contacts, channel=0):
    """Expand contacts to a full matrix (mirroring symmetric maps)."""
    m = np.zeros(contacts.shape)
    m[contacts.row, contacts.col] = contacts.counts[channel]
    if contacts.symmetric:
        m[contacts.col, contacts.row] = contacts.counts[channel]
    return m
