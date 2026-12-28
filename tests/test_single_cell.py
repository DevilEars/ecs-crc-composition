"""Known-answer tests for the single-cell map, on simulated data."""

import gzip
import zlib

import h5py
import numpy as np
import pandas as pd
import pytest

from research import single_cell as sc

RULES = {
    "epithelial_min_share": 0.5,
    "non_epithelial_max_share": 0.2,
    "min_detection": 0.005,
    "min_agree": 2,
}
COMPARTMENTS = {
    "epithelial": ["Epithelial cells"],
    "stromal": ["Stromal cells"],
    "immune": ["T cells", "B cells"],
}


# ------------------------------------------------------------------------- readers


def test_read_lee_text_matrix(tmp_path):
    barcodes = ["P1-T_a", "P1-N_b", "P1-N_c", "P1-T_d"]
    ann = pd.DataFrame(
        {
            "Index": barcodes,
            "Patient": ["P1"] * 4,
            "Class": ["Tumor", "Normal", "Normal", "Tumor"],
            "Cell_type": [
                "Epithelial cells",
                "Epithelial cells",
                "Stromal cells",
                "B cells",
            ],
            "Cell_subtype": ["CMS2", "Mature", "Pericytes", "IgA+ Plasma"],
        }
    ).sample(frac=1, random_state=0)  # annotation order differs from the matrix
    ann_path = tmp_path / "ann.txt.gz"
    ann.to_csv(ann_path, sep="\t", index=False, compression="gzip")
    rows = {"MGLL": [1, 2, 0, 0], "CNR2": [0, 0, 0, 5], "GAPDH": [9, 4, 1, 1]}
    counts = tmp_path / "counts.txt.gz"
    with gzip.open(counts, "wt") as fh:
        fh.write("Index\t" + "\t".join(barcodes) + "\n")
        for g, v in rows.items():
            fh.write(g + "\t" + "\t".join(map(str, v)) + "\n")
    spec = {"tumour": ["Tumor"], "normal": ["Normal"]}
    cells, missing = sc.read_lee(
        counts, ann_path, spec, COMPARTMENTS, ["MGLL", "CNR2", "FAAH2"]
    )
    assert list(cells.index) == barcodes
    assert cells["tissue"].tolist() == ["tumour", "normal", "normal", "tumour"]
    assert cells["compartment"].tolist() == [
        "epithelial",
        "epithelial",
        "stromal",
        "immune",
    ]
    assert cells["MGLL"].tolist() == [1, 2, 0, 0]
    assert cells["total"].tolist() == [10, 6, 1, 6]
    # A gene absent from the matrix is reported and counted as zero
    assert missing == ["FAAH2"] and cells["FAAH2"].sum() == 0


def _write_10x(path, mat, barcodes, genes, chunk, shuffle):
    """Write a genes x cells matrix as a 10x CSC HDF5 file, data and indices in chunks."""
    csc_data, csc_idx, indptr = [], [], [0]
    for j in range(mat.shape[1]):
        nz = np.nonzero(mat[:, j])[0]
        csc_idx.extend(nz)
        csc_data.extend(mat[nz, j])
        indptr.append(len(csc_idx))
    with h5py.File(path, "w") as f:
        g = f.create_group("matrix")
        kw = {"chunks": (chunk,), "compression": "gzip", "shuffle": shuffle}
        g.create_dataset("data", data=np.array(csc_data, dtype=np.float64), **kw)
        g.create_dataset("indices", data=np.array(csc_idx, dtype=np.int32), **kw)
        g.create_dataset("indptr", data=np.array(indptr, dtype=np.int64))
        g.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
        g.create_group("features").create_dataset(
            "name", data=np.array(genes, dtype="S")
        )


@pytest.mark.parametrize("shuffle", [True, False])
def test_read_10x_h5_matches_dense(tmp_path, shuffle):
    rng = np.random.default_rng(1)
    genes = ["CNR1", "MGLL", "G3", "FAAH", "G5", "G6"]
    n = 300
    mat = rng.poisson(0.4, size=(len(genes), n)).astype(float)
    barcodes = [f"c{i}" for i in range(n)]
    path = tmp_path / "m.h5"
    # A chunk length that does not divide the number of stored values: the last chunk
    # is padded, as in the Pelka file
    _write_10x(path, mat, barcodes, genes, chunk=97, shuffle=shuffle)
    got_bc, kept, total, missing = sc.read_10x_h5(
        path, ["MGLL", "FAAH", "NAAA"], step=41
    )
    assert list(got_bc) == barcodes
    np.testing.assert_array_equal(kept["MGLL"], mat[1])
    np.testing.assert_array_equal(kept["FAAH"], mat[3])
    np.testing.assert_array_equal(total, mat.sum(axis=0))
    assert missing == ["NAAA"] and kept["NAAA"].sum() == 0


def test_inflate_bounds_memory_on_padding(tmp_path):
    payload = np.arange(1000, dtype=np.float64).tobytes() + bytes(
        50 << 20
    )  # mostly zeros
    n = sc._inflate_to_file(
        zlib.compress(payload), tmp_path / "x.bin", out_step=1 << 20
    )
    assert n == len(payload)
    assert (tmp_path / "x.bin").read_bytes() == payload


# ------------------------------------------------------------------- summary and classes


def _cells(n_per, levels, totals=None, tissue="normal"):
    """Cells per compartment with a set count of gene G per cell (as a 0/1 pattern so that
    detection and counts are both known)."""
    frames = []
    for comp, n in n_per.items():
        g = np.zeros(n)
        k = round(levels[comp] * n)
        g[:k] = 1
        frames.append(
            pd.DataFrame(
                {
                    "patient": "P1",
                    "tissue": tissue,
                    "compartment": comp,
                    "label": comp,
                    "processing": "unsorted",
                    "total": (totals or {}).get(comp, 1000.0),
                    "G": g,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def test_summarise_known_values():
    cells = _cells(
        {"epithelial": 1000, "immune": 500}, {"epithelial": 0.1, "immune": 0.02}
    )
    s = sc.summarise(cells, ["G"]).set_index("compartment")
    assert s.loc["epithelial", "detect_frac"] == pytest.approx(0.1)
    # 100 counts over 1,000 cells x 1,000 total counts each
    assert s.loc["epithelial", "cpm"] == pytest.approx(100 / 1e6 * 1e6)
    assert s.loc["immune", "n_cells"] == 500


@pytest.mark.parametrize(
    "levels,expected",
    [
        ({"epithelial": 0.10, "stromal": 0.0, "immune": 0.01}, "epithelial"),
        ({"epithelial": 0.001, "stromal": 0.0, "immune": 0.05}, "non-epithelial"),
        ({"epithelial": 0.02, "stromal": 0.06, "immune": 0.0}, "mixed"),  # 40%
        ({"epithelial": 0.001, "stromal": 0.0, "immune": 0.0}, "undetected"),
    ],
)
def test_classify_rules(levels, expected):
    cells = _cells({"epithelial": 1000, "stromal": 500, "immune": 500}, levels)
    out = sc.classify(cells, ["G"], RULES).iloc[0]
    assert out["class"] == expected
    assert (
        out[["share_epithelial", "share_stromal", "share_immune"]].sum()
        == pytest.approx(1.0)
        or out["class"] == "undetected"
    )


def test_classify_uses_normal_tissue_only():
    normal = _cells(
        {"epithelial": 1000, "immune": 1000}, {"epithelial": 0.0, "immune": 0.05}
    )
    tumour = _cells(
        {"epithelial": 1000, "immune": 1000},
        {"epithelial": 0.5, "immune": 0.0},
        tissue="tumour",
    )
    out = sc.classify(
        pd.concat([normal, tumour], ignore_index=True), ["G"], RULES
    ).iloc[0]
    assert out["class"] == "non-epithelial"
    assert out["n_normal_cells"] == 2000


def test_classify_boundaries():
    # Exactly half the counts in epithelium is epithelial; exactly a fifth is non-epithelial
    half = _cells(
        {"epithelial": 1000, "immune": 1000}, {"epithelial": 0.05, "immune": 0.05}
    )
    assert sc.classify(half, ["G"], RULES).iloc[0]["class"] == "epithelial"
    fifth = _cells(
        {"epithelial": 1000, "immune": 1000}, {"epithelial": 0.02, "immune": 0.08}
    )
    assert sc.classify(fifth, ["G"], RULES).iloc[0]["class"] == "non-epithelial"


def test_consensus():
    def c(*classes):
        return {
            f"D{i}": pd.DataFrame({"gene": ["G"], "class": [k]})
            for i, k in enumerate(classes)
        }

    assert (
        sc.consensus(c("epithelial", "epithelial", "mixed"), 2).iloc[0]["class"]
        == "epithelial"
    )
    assert sc.consensus(c("epithelial", "mixed", "undetected"), 2).iloc[0]["class"] == (
        "inconsistent"
    )
    assert sc.consensus(c("mixed", "mixed"), 2).iloc[0]["class"] == "mixed"
