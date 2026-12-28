"""Single-cell map of a gene set: which compartments carry each gene in normal and tumour
tissue, and a class for each gene from normal tissue (epithelial, non-epithelial, mixed,
undetected).

Readers reduce each dataset to a per-cell table (patient, tissue, compartment, label,
processing, each cell's total count and the counts of the requested genes), so no full
matrix is held in memory.
"""

from __future__ import annotations

import gzip
import tempfile
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

SHUFFLE = 2  # HDF5 filter id
COMPARTMENTS = ("epithelial", "stromal", "immune")


def _tissue(labels: pd.Series, tumour: list[str], normal: list[str]) -> pd.Series:
    mapping = {**{k: "tumour" for k in tumour}, **{k: "normal" for k in normal}}
    return labels.map(mapping).fillna("other")


def _compartment(labels: pd.Series, compartments: dict[str, list[str]]) -> pd.Series:
    mapping = {lab: comp for comp, labs in compartments.items() for lab in labs}
    return labels.map(mapping).fillna("other")


# ---------------------------------------------------------------- Lee 2020 text matrices


def read_lee(
    counts: Path, annotation: Path, spec: dict, compartments: dict, genes: list[str]
) -> tuple[pd.DataFrame, list[str]]:
    """Read a Lee 2020 dataset: a gzipped tab-separated UMI matrix (genes as rows, cells as
    columns) and its cell annotation. Returns (cells, genes missing from the matrix)."""
    ann = pd.read_csv(annotation, sep="\t").set_index("Index")
    wanted = set(genes)
    with gzip.open(counts, "rt") as fh:
        barcodes = fh.readline().rstrip("\n").split("\t")[1:]
        ann = ann.loc[barcodes]  # fails loudly on any barcode without an annotation
        total = np.zeros(len(barcodes))
        kept = {}
        for line in fh:
            gene, _, rest = line.partition("\t")
            values = np.array(rest.split("\t"), dtype=float)
            total += values
            if gene in wanted:
                kept[gene] = values
    missing = [g for g in genes if g not in kept]
    cells = pd.DataFrame(
        {
            "patient": ann["Patient"].to_numpy(),
            "tissue": _tissue(ann["Class"], spec["tumour"], spec["normal"]).to_numpy(),
            "compartment": _compartment(ann["Cell_type"], compartments).to_numpy(),
            "label": ann["Cell_subtype"].to_numpy(),
            "processing": "unsorted",
            "total": total,
            **{g: kept.get(g, np.zeros(len(barcodes))) for g in genes},
        },
        index=barcodes,
    )
    return cells, missing


# ------------------------------------------------- HDF5 blocks stored shuffled and gzipped


def _inflate_to_file(raw: bytes, path: Path, out_step: int = 32 << 20) -> int:
    """Decompress a zlib stream into a file, never holding more than `out_step` bytes of
    output at once (a zero-padded chunk expands by orders of magnitude)."""
    z = zlib.decompressobj()
    written = 0
    view = memoryview(raw)
    with open(path, "wb") as fh:
        for p in range(0, len(view), 1 << 20):
            data = view[p : p + (1 << 20)]
            while data:
                b = z.decompress(data, out_step)
                fh.write(b)
                written += len(b)
                data = z.unconsumed_tail
        while b := z.decompress(z.unconsumed_tail, out_step):
            fh.write(b)
            written += len(b)
        b = z.flush()
        fh.write(b)
        written += len(b)
    return written


class ShuffledChunkArray:
    """A 1-D HDF5 dataset stored as a few huge shuffle+deflate chunks, read without holding
    a whole decompressed chunk in memory.

    Each chunk is decompressed as a stream into a file, then memory-mapped. The shuffle
    filter stores byte k of every element together (plane k), so element i of a chunk is
    rebuilt from byte i of each plane. Edge chunks are stored padded to the full chunk size.
    """

    def __init__(self, dataset, workdir: Path):
        self.dtype = dataset.dtype
        self.size = dataset.shape[0]
        self.parts = []
        chunk_len = dataset.chunks[0]
        item = self.dtype.itemsize
        for ci in range(dataset.id.get_num_chunks()):
            info = dataset.id.get_chunk_info(ci)
            start = int(info.chunk_offset[0])
            n = min(chunk_len, self.size - start)
            _, raw = dataset.id.read_direct_chunk(info.chunk_offset)
            path = workdir / f"{dataset.name.strip('/').replace('/', '_')}_{ci}.bin"
            written = _inflate_to_file(raw, path)
            del raw
            if written != chunk_len * item:
                raise ValueError(
                    f"{dataset.name} chunk {ci}: {written} bytes, expected {chunk_len * item}"
                )
            planes = np.memmap(path, dtype=np.uint8, mode="r").reshape(item, chunk_len)
            self.parts.append((planes, start, n))

    def __getitem__(self, sl: slice) -> np.ndarray:
        a, b = sl.start, sl.stop
        out = []
        for planes, start, n in self.parts:
            lo, hi = max(a, start), min(b, start + n)
            if lo < hi:
                block = planes[:, lo - start : hi - start].T
                out.append(np.ascontiguousarray(block).view(self.dtype).ravel())
        return np.concatenate(out) if out else np.empty(0, self.dtype)


def _filters(dataset) -> list[int]:
    dcpl = dataset.id.get_create_plist()
    return [dcpl.get_filter(i)[0] for i in range(dcpl.get_nfilters())]


def read_10x_h5(path: Path, genes: list[str], step: int = 5000):
    """Stream a 10x-style CSC matrix (genes x cells) from HDF5. Returns (barcodes, counts of
    each requested gene per cell, each cell's total count, genes missing from the file).

    Datasets stored as shuffled gzip chunks are read through ShuffledChunkArray; others
    directly.
    """
    import h5py

    with h5py.File(path, "r") as f, tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        g = f["matrix"]
        barcodes = g["barcodes"][:].astype(str)
        names = g["features"]["name"][:].astype(str)
        indptr = g["indptr"][:].astype(np.int64)
        arrays = {}
        for k in ("data", "indices"):
            ds = g[k]
            arrays[k] = (
                ShuffledChunkArray(ds, Path(tmp)) if SHUFFLE in _filters(ds) else ds
            )
        index = {}
        for i, name in enumerate(names):
            index.setdefault(name, i)  # first row of a duplicated symbol
        present = [gn for gn in genes if gn in index]
        missing = [gn for gn in genes if gn not in index]
        rows = np.array([index[gn] for gn in present], dtype=np.int64)
        n = len(barcodes)
        kept = np.zeros((len(present), n), dtype=np.float64)
        total = np.zeros(n)
        for s in range(0, n, step):
            e = min(s + step, n)
            a0, a1 = indptr[s], indptr[e]
            dat = np.asarray(arrays["data"][a0:a1], dtype=float)
            idx = np.asarray(arrays["indices"][a0:a1])
            cell = np.repeat(np.arange(s, e), np.diff(indptr[s : e + 1]))
            total[s:e] = np.bincount(cell - s, weights=dat, minlength=e - s)
            for j, r in enumerate(rows):
                m = idx == r
                kept[j, cell[m]] = dat[m]
        del arrays
    counts = {gn: kept[j] for j, gn in enumerate(present)}
    counts.update({gn: np.zeros(n) for gn in missing})
    return barcodes, counts, total, missing


def read_pelka(
    counts: Path, clusters: Path, metadata: Path, spec: dict, genes: list[str]
) -> tuple[pd.DataFrame, list[str]]:
    """Read the Pelka 2021 atlas (GSE178341) with the label mapping from config.yaml."""
    label = spec["label"]
    cl = pd.read_csv(clusters, usecols=["sampleID", label]).set_index("sampleID")
    meta = pd.read_csv(
        metadata, usecols=["cellID", "SPECIMEN_TYPE", "PROCESSING_TYPE", "PID"]
    )
    meta = meta.set_index("cellID")
    barcodes, kept, total, missing = read_10x_h5(counts, genes)
    c, m = cl.loc[barcodes], meta.loc[barcodes]  # fails loudly on unlabelled cells
    cells = pd.DataFrame(
        {
            "patient": m["PID"].to_numpy(),
            "tissue": _tissue(
                m["SPECIMEN_TYPE"], spec["tumour"], spec["normal"]
            ).to_numpy(),
            "compartment": _compartment(c[label], spec["compartments"]).to_numpy(),
            "label": c[label].to_numpy(),
            "processing": m["PROCESSING_TYPE"].to_numpy(),
            "total": total,
            **kept,
        },
        index=barcodes,
    )
    return cells, missing


# ------------------------------------------------------------------- summary and classes


def summarise(
    cells: pd.DataFrame, genes: list[str], by: str = "compartment"
) -> pd.DataFrame:
    """Per tissue and group: cells, share of cells detecting each gene, and the gene's
    counts per million of all counts in that group. Long format, one row per gene."""
    df = cells[cells["tissue"].isin(["normal", "tumour"])]
    rows = []
    for (tissue, group), sub in df.groupby(["tissue", by]):
        tot = sub["total"].sum()
        for g in genes:
            x = sub[g].to_numpy()
            rows.append(
                {
                    "tissue": tissue,
                    by: group,
                    "gene": g,
                    "n_cells": len(sub),
                    "detect_frac": float((x > 0).mean()),
                    "cpm": float(x.sum() / tot * 1e6) if tot > 0 else 0.0,
                }
            )
    return pd.DataFrame(rows)


def classify(cells: pd.DataFrame, genes: list[str], rules: dict) -> pd.DataFrame:
    """Class of each gene from normal tissue: the share of its counts carried by epithelial
    cells, and the share of all normal cells that detect it."""
    df = cells[(cells["tissue"] == "normal") & cells["compartment"].isin(COMPARTMENTS)]
    rows = []
    for g in genes:
        x = df[g].to_numpy()
        detect = float((x > 0).mean()) if len(x) else 0.0
        tot = x.sum()
        share = (
            float(x[df["compartment"].to_numpy() == "epithelial"].sum() / tot)
            if tot
            else 0.0
        )
        if detect < rules["min_detection"]:
            cls = "undetected"
        elif share >= rules["epithelial_min_share"]:
            cls = "epithelial"
        elif share <= rules["non_epithelial_max_share"]:
            cls = "non-epithelial"
        else:
            cls = "mixed"
        shares = {
            f"share_{c}": float(x[df["compartment"].to_numpy() == c].sum() / tot)
            if tot
            else 0.0
            for c in COMPARTMENTS
        }
        rows.append(
            {
                "gene": g,
                "n_normal_cells": len(df),
                "detect_frac": detect,
                **shares,
                "class": cls,
            }
        )
    return pd.DataFrame(rows)


def consensus(classes: dict[str, pd.DataFrame], min_agree: int) -> pd.DataFrame:
    """Overall class of each gene: the class held in at least min_agree datasets, else
    inconsistent."""
    wide = pd.DataFrame({ds: c.set_index("gene")["class"] for ds, c in classes.items()})
    out = []
    for gene, row in wide.iterrows():
        counts = row.value_counts()
        top = counts.index[0] if counts.iloc[0] >= min_agree else "inconsistent"
        if (counts >= min_agree).sum() > 1:  # two classes both reach min_agree
            top = "inconsistent"
        out.append({"gene": gene, **row.to_dict(), "class": top})
    return pd.DataFrame(out)
