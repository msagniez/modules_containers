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
  *_bcrabl1-prediction.tsv         ALLcatchR BCR-ABL1
  MD-ALL_predictions.csv           MD-ALL, one file per mode (svm / phenograph)
  MnM_lineage-predictions.csv      MnM lineage
  MnM_subtype-predictions.csv      MnM subtype
  SIGNATURE_B_predictions.csv, SIGNATURE_T_predictions.csv, Maylis_results.csv,
  AMLmapR_predictions.csv, AttentionAML_predictions.csv

ALLcatchR subtype, by default (one row, ALLcatchR_subtype):
  B-ALL results for B-ALL samples, T-ALL results for T-ALL samples, and the one with
  the highest score for samples of Unclassified lineage.
With --all-models, every model is reported whatever the lineage: ALLcatchR_ball,
ALLcatchR_tall.

ALLcatchR BCR-ABL1 (ALLcatchR_bcrabl1), in both cases: only for samples that the B-ALL
model predicts Ph-pos with enough confidence. One row for each group of clusters (main, sub,
hyperdiploidy): the highest score, or no row if none passes the cut-off. By default, it is
left out when the subtype reported is that of the T-ALL model.

Classifiers that were not run are simply absent from the summary. A file that is
present but cannot be parsed is an error, so that no result is dropped silently.

The classifiers label the same sample differently (matrix column name, file
name, R-mangled name), so every row is given the name passed with --sample.

Output columns: Sample, classifier, subtype, score, cutoff_status
cutoff_status is PASS if the score is higher than or equal to the cut-off of the model, FAIL otherwise.
"""

import argparse
import fnmatch
import os
import shutil
import sys
import tempfile

import pandas as pd

import build_classification_summary as bcs

BCRABL1_FILE = "gene_counts_bcrabl1-prediction.tsv"

# (file name pattern, classifier, file name expected by the existing parsers)
KNOWN_FILES = [
    ("*_lineage-prediction.tsv",      "ALLcatchR",    "gene_counts_lineage-prediction.tsv"),
    ("*_ball-prediction.tsv",         "ALLcatchR",    "gene_counts_ball-prediction.tsv"),
    ("*_tall-prediction.tsv",         "ALLcatchR",    "gene_counts_tall-prediction.tsv"),
    ("*_bcrabl1-prediction.tsv",      "ALLcatchR",    BCRABL1_FILE),
    ("MnM_lineage-predictions.csv",   "MnM",          "MnM_lineage-predictions.csv"),
    ("MnM_subtype-predictions.csv",   "MnM",          "MnM_subtype-predictions.csv"),
    ("SIGNATURE_B_predictions.csv",   "SIGNATURE",    "SIGNATURE_B_predictions.csv"),
    ("SIGNATURE_T_predictions.csv",   "SIGNATURE",    "SIGNATURE_T_predictions.csv"),
    ("Maylis_results.csv",            "Maylis",       "Maylis_results.csv"),
    ("AMLmapR_predictions.csv",       "AMLmapR",      "AMLmapR_predictions.csv"),
    ("AttentionAML_predictions.csv",  "AttentionAML", "AttentionAML_predictions.csv"),
]
MD_ALL_FILE = "MD-ALL_predictions.csv"

# Cut-off of each model. Keep identical to the thresholds drawn by
# plot_classification_summary.R and plot_workflow_summary.R (dashed lines).
CUTOFFS = {
    "ALLcatchR_lineage": 0.7,
    "ALLcatchR_subtype": 0.5,
    "ALLcatchR_ball":    0.5,
    "ALLcatchR_tall":    0.5,
    "ALLcatchR_bcrabl1": 0.55,
    "SIGNATURE":         0.8,
    "MD-ALL_phenograph": 0.5,
    "MD-ALL_svm":        0.5,
    "Maylis":            0.5,
    "AMLmapR":           0,
    "AttentionAML":      0.8,
    "MnM_lineage":       0.82,
    "MnM_subtype":       0.72,
}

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


def allcatchr_by_model(results_dir: str) -> dict:
    """Return {"B-ALL": rows, "T-ALL": rows}: the ALLcatchR B-ALL and T-ALL results, whatever the lineage."""
    path = os.path.join(results_dir, "gene_counts_lineage-prediction.tsv")
    lineage = pd.read_csv(path, sep="\t")
    parts = {}
    # The existing parser picks the file from the lineage: ask it for each in turn
    for label in ("B-ALL", "T-ALL"):
        lineage.assign(prediction=label).to_csv(path, sep="\t", index=False)
        parts[label] = bcs.parse_allcatchr_subtype(results_dir)
        if parts[label].empty:
            raise ValueError(f"no ALLcatchR {label} result found")
    lineage.to_csv(path, sep="\t", index=False)
    return parts


def parse_allcatchr_subtype(results_dir: str) -> pd.DataFrame:
    """
    Same as the existing parser, except for samples of Unclassified lineage: both the
    B-ALL and the T-ALL results are read, and the highest scoring one is kept (B-ALL if equal).
    """
    lineage = pd.read_csv(os.path.join(results_dir, "gene_counts_lineage-prediction.tsv"), sep="\t")
    if lineage["prediction"].isin(["B-ALL", "T-ALL"]).all():
        return bcs.parse_allcatchr_subtype(results_dir)

    parts = allcatchr_by_model(results_dir)
    for label, part in parts.items():
        for _, r in part.iterrows():
            print(f"  [INFO] Unclassified lineage, ALLcatchR {label}: {r['subtype']} ({r['score']})")
    both = pd.concat(parts.values(), ignore_index=True)
    if both["Sample"].nunique() != 1 or both["score"].isna().all():
        raise ValueError("cannot choose between ALLcatchR B-ALL and T-ALL results")
    return both.loc[[both["score"].idxmax()]]


def parse_allcatchr_all_models(results_dir: str) -> pd.DataFrame:
    """One classifier per ALLcatchR model: ALLcatchR_ball and ALLcatchR_tall."""
    parts = allcatchr_by_model(results_dir)
    return pd.concat([parts["B-ALL"].assign(classifier="ALLcatchR_ball"),
                      parts["T-ALL"].assign(classifier="ALLcatchR_tall")], ignore_index=True)


def ball_model_reported(results_dir: str) -> bool:
    """True if parse_allcatchr_subtype reports the B-ALL result of the sample, False if the T-ALL one."""
    lineage = pd.read_csv(os.path.join(results_dir, "gene_counts_lineage-prediction.tsv"), sep="\t")
    if lineage["prediction"].isin(["B-ALL", "T-ALL"]).all():
        return bool((lineage["prediction"] == "B-ALL").all())
    parts = allcatchr_by_model(results_dir)
    ball, tall = parts["B-ALL"]["score"].max(), parts["T-ALL"]["score"].max()
    return pd.isna(tall) or ball >= tall


def parse_allcatchr_bcrabl1(path: str) -> pd.DataFrame:
    """
    BCR-ABL1 clusters of ALLCatchR_bcrabl1: the highest scoring one of each group (main, sub,
    hyperdiploidy), and no row for a group in which none passes the cutoff of the package.
    Empty unless the sample is predicted Ph-pos: the package then writes a text instead of a
    score. Several calls of a group can pass, as "a;b" with scores "0.6;0.7".
    These scores are rounded to 2 digits: equal ones are ranked by the unrounded score, in
    the bcrabl1_<cluster> columns.
    """
    df = pd.read_csv(path, sep="\t", dtype=str)
    rows = []
    for _, r in df.iterrows():
        for level in ("maincluster", "subcluster", "hyperdiploidy"):
            pred, score = str(r[f"BCR_ABL1_{level}_pred"]), str(r[f"BCR_ABL1_{level}_score"])
            if pred in ("not Ph-pos predicted", "score to low"):
                continue
            calls = [(float(s), float(r.get(f"bcrabl1_{p.strip()}", s)), p.strip())
                     for p, s in zip(pred.split(";"), score.split(";"), strict=True)]
            best_score, _, best = max(calls, key=lambda call: call[:2])
            rows.append({"Sample": str(r["sample"]).strip(), "classifier": "ALLcatchR_bcrabl1",
                         "subtype": best, "score": best_score})
    return pd.DataFrame(rows, columns=["Sample", "classifier", "subtype", "score"])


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


def build_summary(results_dir: str, sample: str, all_models: bool = False) -> pd.DataFrame:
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
            elif parser_fn is bcs.parse_allcatchr_subtype and classifier in classifiers:
                subtype_fn = parse_allcatchr_all_models if all_models else parse_allcatchr_subtype
                add(subtype_fn.__name__, subtype_fn(os.path.join(tmp, classifier)))
                if (classifier, BCRABL1_FILE) in found:
                    part = parse_allcatchr_bcrabl1(found[(classifier, BCRABL1_FILE)])
                    if not all_models and not ball_model_reported(os.path.join(tmp, classifier)):
                        print("  [INFO] ALLcatchR BCR-ABL1: not reported, the T-ALL model is the one reported")
                    elif part.empty:
                        print("  [INFO] ALLcatchR BCR-ABL1: no cluster called (sample not predicted Ph-pos, or low scores)")
                    else:
                        add("parse_allcatchr_bcrabl1", part)
            elif classifier in classifiers:
                add(parser_fn.__name__, parser_fn(os.path.join(tmp, classifier)))

    if not parts:
        raise ValueError(f"no classifier result found in {results_dir}")

    summary = pd.concat(parts, ignore_index=True)
    # ALLcatchR_bcrabl1 can hold one call per group of clusters, any other classifier only one
    single = summary[summary["classifier"] != "ALLcatchR_bcrabl1"]
    repeated = single.loc[single["classifier"].duplicated(), "classifier"].unique()
    if len(repeated):
        raise ValueError(f"several results for: {', '.join(repeated)}")
    summary["Sample"] = sample
    summary["score"] = summary["score"].round(9)

    cutoffs = summary["classifier"].map(CUTOFFS)
    if cutoffs.isna().any():
        raise ValueError(f"no cut-off defined for: {', '.join(summary.loc[cutoffs.isna(), 'classifier'])}")
    # A missing score never passes the cut-off: FAIL
    summary["cutoff_status"] = (summary["score"] >= cutoffs).map({True: "PASS", False: "FAIL"})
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
    parser.add_argument("--all-models", action="store_true",
                        help="Report every ALLcatchR model whatever the predicted lineage")
    args = parser.parse_args()

    try:
        summary = build_summary(args.results_dir, args.sample, args.all_models)
    except Exception as exc:
        sys.exit(f"ERROR: {type(exc).__name__}: {exc}")
    summary.to_csv(args.output, index=False)
    print(f"\nWrote {len(summary)} rows to {args.output}")


if __name__ == "__main__":
    main()
