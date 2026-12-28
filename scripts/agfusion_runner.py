#!/usr/bin/env python3
"""Annotate a list of gene fusions with AGFusion.

The Ensembl data are loaded once for all the fusions, and a fusion that AGFusion can't annotate does
not stop the others: the reason is given in the summary table.
"""

import argparse
import csv
import logging
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")

import matplotlib.image as mpimg  # noqa: E402
import numpy as np  # noqa: E402
import pyensembl  # noqa: E402
from agfusion import cli, database, exceptions  # noqa: E402

INPUT_COLUMNS = ["id", "gene5", "junction5", "gene3", "junction3"]
OUTPUT_COLUMNS = INPUT_COLUMNS + ["transcript5", "transcript3", "effect", "protein_length", "domains", "note"]


def read_fusions(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in INPUT_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"ERROR: column(s) missing in {path}: {', '.join(missing)}")
        fusions = list(reader)
    ids = [f["id"] for f in fusions]
    if len(set(ids)) != len(ids):
        sys.exit(f"ERROR: the ids are not unique in {path}")
    for name in ids:
        if not re.fullmatch(r"[\w.-]+", name):
            sys.exit(f"ERROR: '{name}' can't be used as an id (letters, digits, '_', '-' and '.' only)")
    return fusions


def read_results(directory):
    """Transcripts, effect, protein length and domains from the tables written by AGFusion."""
    table = next(directory.glob("*.fusion_transcripts.csv"))
    with open(table, newline="") as handle:
        rows = list(csv.reader(handle))[1:]
    if not rows:
        return {"note": "no transcript to annotate"}
    # Canonical transcripts only: one line
    row = rows[0]
    result = {"transcript5": row[2], "transcript3": row[3], "effect": row[8], "protein_length": row[9]}

    domains = []
    with open(next(directory.glob("*.protein_domains.csv")), newline="") as handle:
        for line in list(csv.reader(handle))[1:]:
            # The description (9th column) is not quoted and can hold commas: the positions are read
            # from the end
            if line[2:4] == row[2:4]:
                domains.append((int(line[-2]), line[7] or line[6]))
    names = []
    for _, name in sorted(domains):
        if name not in names:
            names.append(name)
    result["domains"] = ", ".join(names)
    return result


def stack_figures(directory, output):
    """One picture with the exons above the protein domains."""
    exons = sorted(directory.glob("*.exon.png"))
    proteins = [p for p in sorted(directory.glob("*.png")) if not p.name.endswith(".exon.png")]
    images = [mpimg.imread(p)[..., :3] for p in exons[:1] + proteins[:1]]
    if not images:
        return
    width = max(i.shape[1] for i in images)
    images = [np.pad(i, ((0, 0), (0, width - i.shape[1]), (0, 0)), constant_values=1) for i in images]
    mpimg.imsave(output, np.vstack(images))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fusions", required=True, help="Tab-separated: " + ", ".join(INPUT_COLUMNS))
    parser.add_argument("--database", required=True, help="AGFusion database (agfusion.<species>.<release>.db)")
    parser.add_argument("--species", default="homo_sapiens")
    parser.add_argument("--release", type=int, default=115)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--protein_databases", nargs="+", default=["pfam"])
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args()

    fusions = read_fusions(args.fusions)
    out = Path(f"{args.prefix}_agfusion")
    out.mkdir()

    db = database.AGFusionDB(args.database)
    db.build = f"{args.species}_{args.release}"
    ensembl = pyensembl.EnsemblRelease(args.release, args.species)
    # Missing or unreadable reference files are an error, not a fusion that can't be annotated
    if not ensembl.gene_ids_of_gene_name("ABL1" if args.species == "homo_sapiens" else "Abl1"):
        sys.exit("ERROR: the Ensembl files can't be read")

    options = SimpleNamespace(
        protein_databases=args.protein_databases, noncanonical=False, middlestar=False, type="png",
        fontsize=12, height=3, width=10, dpi=args.dpi, no_domain_labels=False, WT=False, exclude_domain=[],
    )

    results = []
    for fusion in fusions:
        directory = out / fusion["id"]
        directory.mkdir()
        try:
            cli.annotate(
                gene5prime=fusion["gene5"], junction5prime=int(fusion["junction5"]),
                gene3prime=fusion["gene3"], junction3prime=int(fusion["junction3"]),
                agfusion_db=db, pyensembl_data=ensembl, args=options, outdir=str(directory),
                colors={}, rename={},
            )
            result = read_results(directory)
            stack_figures(directory, f"{args.prefix}_{fusion['id']}.png")
        except exceptions.GeneIDException:
            result = {"note": f"gene not found in Ensembl {args.release}"}
        except exceptions.TooManyGenesException:
            result = {"note": f"several genes with this name in Ensembl {args.release}"}
        except exceptions.JunctionException:
            result = {"note": "breakpoint outside of the gene"}
        except (MemoryError, OSError):
            raise
        except Exception:  # a fault of AGFusion on one fusion must not lose the others
            logging.getLogger("AGFusion").exception("AGFusion failed on %s", fusion["id"])
            result = {"note": "AGFusion failed"}
        if not any(directory.iterdir()):
            directory.rmdir()
        results.append({**{c: fusion[c] for c in INPUT_COLUMNS}, **result})

    with open(f"{args.prefix}_agfusion.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, OUTPUT_COLUMNS, delimiter="\t", restval="", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
