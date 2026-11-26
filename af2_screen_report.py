#!/usr/bin/env python3
"""
af2_screen_report.py - read-only inventory of an AF2/co-folding screen.

Prints a compact report (no row dumps) that is small enough to paste into a chat.
Nothing is written or modified.

Usage:
    python3 af2_screen_report.py METRICS_FILE [AF_OUTPUT_DIR]

Examples:
    python3 af2_screen_report.py metrics.csv
    python3 af2_screen_report.py metrics.csv /scratch/af2_screen/ | tee report.txt
"""

import os
import sys
import csv
import collections
import pathlib

try:
    import pandas as pd
except ImportError:
    sys.exit("pandas required:  pip install pandas")

MAX_UNIQUE_LISTED = 8
ID_HINTS = ("receptor", "target", "protein", "uniprot", "gene", "ligand", "peptide",
            "compound", "smiles", "inchi", "pair", "name", "id", "seed", "model",
            "rank", "sample", "chain", "species", "class")
METRIC_HINTS = ("iptm", "ptm", "plddt", "pae", "pde", "dockq", "ipsae", "lis",
                "confidence", "score", "rmsd", "contact", "sasa", "bsa", "affinity",
                "clash", "posebuster", "tm", "interface")


def sep_for(path):
    if path.suffix.lower() in (".tsv", ".tab"):
        return "\t"
    with open(path, "r", errors="replace") as fh:
        head = fh.readline() + fh.readline()
    try:
        return csv.Sniffer().sniff(head, delimiters=",\t;|").delimiter
    except Exception:
        return ","


def load(path):
    if path.suffix.lower() in (".parquet", ".pq"):
        return pd.read_parquet(path)
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    return pd.read_csv(path, sep=sep_for(path), low_memory=False)


def classify(col):
    low = col.lower()
    if any(h in low for h in METRIC_HINTS):
        return "metric"
    if any(h in low for h in ID_HINTS):
        return "id"
    return "other"


def report_table(path):
    size_mb = path.stat().st_size / 1e6
    print(f"## METRICS TABLE\nfile: {path.name}  ({size_mb:.1f} MB)")
    df = load(path)
    print(f"shape: {df.shape[0]} rows x {df.shape[1]} cols\n")

    print("## COLUMNS")
    print(f"{'column':<34} {'kind':<7} {'dtype':<9} {'n_uniq':>8} {'%null':>6}  range / examples")
    for col in df.columns:
        s = df[col]
        kind = classify(col)
        nuniq = s.nunique(dropna=True)
        pnull = 100.0 * s.isna().mean()
        if pd.api.types.is_numeric_dtype(s) and nuniq > 0:
            detail = (f"min={s.min():.4g} q25={s.quantile(.25):.4g} "
                      f"med={s.median():.4g} q75={s.quantile(.75):.4g} max={s.max():.4g}")
        else:
            vals = [str(v)[:22] for v in s.dropna().unique()[:MAX_UNIQUE_LISTED]]
            detail = ", ".join(vals) + (" ..." if nuniq > MAX_UNIQUE_LISTED else "")
        print(f"{str(col)[:34]:<34} {kind:<7} {str(s.dtype):<9} {nuniq:>8} {pnull:>5.1f}%  {detail[:90]}")
    print()

    # replicate structure: how many rows per receptor-ligand pair
    id_cols = [c for c in df.columns if classify(c) == "id"]
    recep = next((c for c in id_cols if any(h in c.lower()
                 for h in ("receptor", "target", "uniprot", "protein"))), None)
    lig = next((c for c in id_cols if any(h in c.lower()
               for h in ("ligand", "peptide", "compound", "smiles"))), None)
    print("## REPLICATE STRUCTURE")
    if recep and lig:
        g = df.groupby([recep, lig], dropna=False).size()
        print(f"pair key: ({recep}, {lig})")
        print(f"unique pairs: {len(g)}")
        print(f"rows per pair: {dict(sorted(collections.Counter(g).items()))}")
        print(f"unique receptors: {df[recep].nunique()}   unique ligands: {df[lig].nunique()}")
    else:
        print(f"could not identify receptor/ligand columns; id-like columns: {id_cols}")
    print()

    print("## HEAD (2 rows, transposed, truncated)")
    with pd.option_context("display.max_colwidth", 40):
        print(df.head(2).T.to_string())
    print()


def report_tree(root):
    root = pathlib.Path(root)
    print(f"## AF OUTPUT TREE\nroot: {root}")
    if not root.is_dir():
        print("not a directory - skipped\n")
        return
    ext = collections.Counter()
    size = collections.Counter()
    deep = 0
    for dirpath, dirnames, filenames in os.walk(root):
        depth = len(pathlib.Path(dirpath).relative_to(root).parts)
        deep = max(deep, depth)
        if depth > 4:
            dirnames[:] = []
        for fn in filenames:
            e = pathlib.Path(fn).suffix.lower() or "(none)"
            ext[e] += 1
            try:
                size[e] += (pathlib.Path(dirpath) / fn).stat().st_size
            except OSError:
                pass
    print(f"max depth walked: {deep}")
    print(f"{'ext':<12} {'files':>8} {'total GB':>10}")
    for e, n in ext.most_common(15):
        print(f"{e:<12} {n:>8} {size[e]/1e9:>10.2f}")
    pae_like = sum(n for e, n in ext.items() if e in (".pkl", ".pickle", ".json", ".npz"))
    print(f"\nfiles that may carry PAE matrices (.pkl/.pickle/.json/.npz): {pae_like}")
    sub = sorted([p.name for p in root.iterdir() if p.is_dir()])
    print(f"top-level subdirs: {len(sub)}  e.g. {sub[:5]}")
    print()


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print("=" * 78)
    report_table(pathlib.Path(sys.argv[1]).expanduser())
    if len(sys.argv) > 2:
        report_tree(pathlib.Path(sys.argv[2]).expanduser())
    print("=" * 78)
