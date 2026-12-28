#!/usr/bin/env python3
"""03_models.py: the single-cell map of the gene set (step 1, descriptive).

For each dataset: detection and counts per million of each gene by compartment and by cell
label, in normal and tumour tissue, and each gene's class from normal tissue. Then the class
each gene holds across datasets. Writes results/tables/ and results/numbers.json.
"""

from pathlib import Path

import pandas as pd

from research import single_cell as sc
from research.config import load_config
from research.numbers import write_numbers

RAW = Path("data/raw/geo")
TABLES = Path("results/tables")


def main() -> None:
    cfg = load_config()
    genes = [g for group in cfg["genes"].values() for g in group]
    scfg, rules = cfg["single_cell"], cfg["single_cell"]["classification"]
    datasets = {}
    for acc, spec in scfg["lee"].items():
        cells, missing = sc.read_lee(
            RAW / spec["counts"],
            RAW / spec["annotation"],
            spec,
            scfg["lee_compartments"],
            genes,
        )
        datasets[acc] = (cells, missing)
    for acc, spec in scfg["pelka"].items():
        cells, missing = sc.read_pelka(
            RAW / spec["counts"],
            RAW / spec["clusters"],
            RAW / spec["metadata"],
            spec,
            genes,
        )
        datasets[acc] = (cells[cells["processing"].isin(spec["processing"])], missing)

    TABLES.mkdir(parents=True, exist_ok=True)
    nums = {"n_genes": len(genes), "n_datasets": len(datasets)}
    by_comp, by_label, classes = [], [], {}
    for acc, (cells, missing) in datasets.items():
        print(f"{acc}: {len(cells)} cells; missing genes: {missing or 'none'}")
        comp = sc.summarise(cells, genes, "compartment")
        by_comp.append(comp.assign(dataset=acc))
        by_label.append(sc.summarise(cells, genes, "label").assign(dataset=acc))
        classes[acc] = sc.classify(cells, genes, rules)
        normal = cells[cells["tissue"] == "normal"]
        nums[f"{acc}.n_cells"] = len(cells)
        nums[f"{acc}.n_normal_cells"] = len(normal)
        nums[f"{acc}.n_patients"] = int(cells["patient"].nunique())
        nums[f"{acc}.n_normal_patients"] = int(normal["patient"].nunique())
        nums[f"{acc}.missing_genes"] = ", ".join(missing) or "none"
        for _, row in classes[acc].iterrows():
            nums[f"{acc}.{row['gene']}.class"] = row["class"]
            nums[f"{acc}.{row['gene']}.share_epithelial"] = row["share_epithelial"]
            nums[f"{acc}.{row['gene']}.detect_frac"] = row["detect_frac"]
        # Per-cell levels by compartment in normal tissue, and the cell mixture they are
        # read against: the share-of-counts classification above depends on that mixture,
        # so the manuscript reports both.
        norm_comp = comp[comp["tissue"] == "normal"]
        for _, row in norm_comp.iterrows():
            key = f"{acc}.{row['gene']}.{row['compartment']}"
            nums[f"{key}.cpm"] = row["cpm"]
            nums[f"{key}.detect_frac"] = row["detect_frac"]
        mix = norm_comp.drop_duplicates("compartment").set_index("compartment")[
            "n_cells"
        ]
        for compartment, n in mix.items():
            nums[f"{acc}.n_normal_cells.{compartment}"] = int(n)
            nums[f"{acc}.share_cells.{compartment}"] = float(n / mix.sum())

    overall = sc.consensus(classes, rules["min_agree"])
    for _, row in overall.iterrows():
        nums[f"class.{row['gene']}"] = row["class"]
    # Every class gets a count, zero included, so the manuscript can always refer to it
    counts = overall["class"].value_counts()
    for k in ("epithelial", "non-epithelial", "mixed", "undetected", "inconsistent"):
        nums[f"n_class.{k}"] = int(counts.get(k, 0))

    pd.concat(by_comp).to_csv(TABLES / "map_by_compartment.csv", index=False)
    pd.concat(by_label).to_csv(TABLES / "map_by_label.csv", index=False)
    pd.concat(c.assign(dataset=d) for d, c in classes.items()).to_csv(
        TABLES / "classes_by_dataset.csv", index=False
    )
    overall.to_csv(TABLES / "classes.csv", index=False)
    write_numbers(nums)
    print(overall.to_string(index=False))


if __name__ == "__main__":
    main()
