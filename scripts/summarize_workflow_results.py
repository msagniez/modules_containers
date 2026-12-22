#!/usr/bin/env python3
"""
Builds the classification summary CSV of ONE sample from the files produced by
the oncotrseq CLASSIFYING subworkflow.

build_classification_summary.py expects a fixed <classifier>/results/ layout.
This script takes whatever classifier files the workflow staged (searched
recursively in --results-dir), recognises them by name, and reuses the parsers
of build_classification_summary.py:

  *_lineage-prediction.tsv         ALLcatchR lineage
  *_ball-prediction.tsv            ALLcatchR B-ALL
  *_tall-prediction.tsv            ALLcatchR T-ALL
  MD-ALL_predictions.csv           MD-ALL, one file per mode (svm / phenograph)
  MnM_lineage-predictions.csv      MnM lineage
  MnM_subtype-predictions.csv      MnM subtype
  SIGNATURE_B_predictions.csv, SIGNATURE_T_predictions.csv, Maylis_results.csv,
  AMLmapR_predictions.csv, AttentionAML_predictions.csv

Classifiers that were not run are simply absent from the summary. A file that is
present but cannot be parsed is an error, so that no result is dropped silently.

The classifiers label the same sample differently (matrix column name, file
name, R-mangled name), so every row is given the name passed with --sample.

Output columns: Sample, classifier, subtype, score
"""

import argparse
import fnmatch
import os
import shutil
import sys
import tempfile

import pandas as pd

import build_classification_summary as bcs

# (file name pattern, classifier, file name expected by the existing parsers)
KNOWN_FILES = [
    ("*_lineage-prediction.tsv",      "ALLcatchR",    "gene_counts_lineage-prediction.tsv"),
    ("*_ball-prediction.tsv",         "ALLcatchR",    "gene_counts_ball-prediction.tsv"),
    ("*_tall-prediction.tsv",         "ALLcatchR",    "gene_counts_tall-prediction.tsv"),
    ("MnM_lineage-predictions.csv",   "MnM",          "MnM_lineage-predictions.csv"),
    ("MnM_subtype-predictions.csv",   "MnM",          "MnM_subtype-predictions.csv"),
    ("SIGNATURE_B_predictions.csv",   "SIGNATURE",    "SIGNATURE_B_predictions.csv"),
    ("SIGNATURE_T_predictions.csv",   "SIGNATURE",    "SIGNATURE_T_predictions.csv"),
    ("Maylis_results.csv",            "Maylis",       "Maylis_results.csv"),
    ("AMLmapR_predictions.csv",       "AMLmapR",      "AMLmapR_predictions.csv"),
    ("AttentionAML_predictions.csv",  "AttentionAML", "AttentionAML_predictions.csv"),
]
MD_ALL_FILE = "MD-ALL_predictions.csv"

# MD-ALL column prefix -> classifier name used by plot_classification_summary.R
MD_ALL_MODES = [("PhenoGraph", "MD-ALL_phenograph"), ("svm", "MD-ALL_svm")]


def parse_md_all(path: str) -> pd.DataFrame:
    """
    MD-ALL_predictions.csv, with the columns of one mode or of both:
      id, <mode>_pred, <mode>_predScore, <mode>_predLabel
    Text fields are quoted, so the commas in *_predLabel are safe.
    """
    df = pd.read_csv(path)
    modes = [(p, c) for p, c in MD_ALL_MODES if f"{p}_pred" in df.columns]
    if not modes:
        raise ValueError(f"no MD-ALL prediction column in {path}")
    rows = []
    for _, r in df.iterrows():
        for prefix, classifier in modes:
            rows.append({"Sample": str(r["id"]).strip(), "classifier": classifier,
                         "subtype": str(r[f"{prefix}_pred"]).strip(),
                         "score": float(r[f"{prefix}_predScore"])})
    return pd.DataFrame(rows)


def find_files(results_dir: str):
    """Return ({(classifier, expected name): path}, [MD-ALL paths])."""
    found, md_all = {}, []
    for root, dirs, names in os.walk(results_dir, followlinks=True):
        dirs.sort()
        for name in sorted(names):
            path = os.path.join(root, name)
            if name == MD_ALL_FILE:
                md_all.append(path)
                continue
            for pattern, classifier, expected in KNOWN_FILES:
                if fnmatch.fnmatchcase(name, pattern):
                    key = (classifier, expected)
                    if key in found:
                        raise ValueError(f"two files for {classifier}: {found[key]} and {path}")
                    found[key] = path
                    break
            else:
                print(f"  [SKIP] not a known classifier file: {path}")
    return found, md_all


def build_summary(results_dir: str, sample: str) -> pd.DataFrame:
    found, md_all = find_files(results_dir)
    classifiers = {classifier for classifier, _ in found}
    parts = []

    def add(label, part):
        if part.empty:
            raise ValueError(f"{label}: no prediction found")
        if part["Sample"].nunique() > 1:
            raise ValueError(f"{label}: expected one sample, got {sorted(part['Sample'].unique())}")
        print(f"  [OK]   {label:30s} -> {len(part)} rows")
        parts.append(part)

    with tempfile.TemporaryDirectory() as tmp:
        # Recreate the layout the existing parsers read
        for (classifier, expected), path in found.items():
            os.makedirs(os.path.join(tmp, classifier), exist_ok=True)
            shutil.copyfile(path, os.path.join(tmp, classifier, expected))

        for classifier, _, parser_fn in bcs.PARSERS:
            if classifier == "MD-ALL":
                for path in md_all:
                    add("parse_md_all", parse_md_all(path))
            elif classifier in classifiers:
                add(parser_fn.__name__, parser_fn(os.path.join(tmp, classifier)))

    if not parts:
        raise ValueError(f"no classifier result found in {results_dir}")

    summary = pd.concat(parts, ignore_index=True)
    repeated = summary.loc[summary["classifier"].duplicated(), "classifier"].unique()
    if len(repeated):
        raise ValueError(f"several results for: {', '.join(repeated)}")
    summary["Sample"] = sample
    summary["score"] = summary["score"].round(9)
    return summary


def main():
    parser = argparse.ArgumentParser(
        description="Build the classification summary CSV of one sample from the workflow's classifier files."
    )
    parser.add_argument("--results-dir", "-d", required=True,
                        help="Directory searched recursively for classifier files")
    parser.add_argument("--sample", "-s", required=True,
                        help="Sample name written in the summary")
    parser.add_argument("--output", "-o", default="Classification-summary.csv",
                        help="Output CSV path")
    args = parser.parse_args()

    try:
        summary = build_summary(args.results_dir, args.sample)
    except Exception as exc:
        sys.exit(f"ERROR: {type(exc).__name__}: {exc}")
    summary.to_csv(args.output, index=False)
    print(f"\nWrote {len(summary)} rows to {args.output}")


if __name__ == "__main__":
    main()
