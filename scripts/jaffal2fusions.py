#!/usr/bin/env python3
"""Build a FIGENO_SV_FIGURE / multifuse.sh region list (<name>_fusions.txt)
from JAFFAL fusion calls (jaffa_results.csv).

Output: one line per fusion, 5' partner first:
    <name> <chr:start-end> <chr:start-end>

Region for each partner:
  * with --gtf : the whole gene (the locus nearest the breakpoint) + --pad bp,
                 always extended to include the breakpoint. If the gene is
                 longer than --max-gene, or not found, falls back to the
                 breakpoint +/- --flank.
  * without    : breakpoint +/- --flank.

If a fusion appears several times (several breakpoints or samples), the call
with the most spanning reads is kept, so each name gives exactly one figure.

Usage:
  jaffal2fusions.py jaffa_results.csv -o sample_fusions.txt
  jaffal2fusions.py jaffa_results.csv -o sample_fusions.txt \
      --gtf gencode.v44.annotation.gtf.gz --classification HighConfidence
"""
import argparse
import csv
import gzip
import os
import re
import sys


def read_gtf_genes(path):
    """gene_name -> list of (chrom, start, end), from 'gene' features."""
    genes = {}
    opener = gzip.open if path.endswith(".gz") else open
    name_re = re.compile(r'gene_name "([^"]+)"')
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if len(f) < 9 or f[2] != "gene":
                continue
            m = name_re.search(f[8])
            if m:
                genes.setdefault(m.group(1), []).append((f[0], int(f[3]), int(f[4])))
    return genes


def region(gene_names, chrom, bp, genes, args):
    """chr:start-end for one fusion partner."""
    best = None
    if genes:
        for g in gene_names:
            for c, s, e in genes.get(g, []):
                if c != chrom:
                    continue
                dist = 0 if s <= bp <= e else min(abs(bp - s), abs(bp - e))
                if best is None or dist < best[0]:
                    best = (dist, s, e)
    if best and best[0] <= args.flank and best[2] - best[1] + 1 <= args.max_gene:
        start = min(best[1], bp) - args.pad
        end = max(best[2], bp) + args.pad
    else:
        start, end = bp - args.flank, bp + args.flank
    return f"{chrom}:{max(1, start)}-{end}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", help="JAFFAL jaffa_results.csv")
    ap.add_argument("-o", "--out", required=True,
                    help="output list; its name must contain 'fusions' (e.g. S1_fusions.txt)")
    ap.add_argument("--gtf", help="GTF(.gz) with gene_name (e.g. GENCODE, same build as BAM)")
    ap.add_argument("--flank", type=int, default=20000,
                    help="bp around breakpoint when no gene span is used (default 20000)")
    ap.add_argument("--pad", type=int, default=10000,
                    help="bp added on each side of the gene span (default 10000)")
    ap.add_argument("--max-gene", type=int, default=500000,
                    help="genes longer than this use breakpoint +/- flank (default 500000)")
    ap.add_argument("--fusion", action="append", help="keep only e.g. MEF2D:PYGO2 (repeatable)")
    ap.add_argument("--classification", action="append",
                    help="keep only these classes, e.g. HighConfidence (repeatable)")
    ap.add_argument("--sample", help="keep only this JAFFAL sample name")
    ap.add_argument("--prefix", default="", help="prepended to each figure name, e.g. S1_")
    args = ap.parse_args()

    if "fusions" not in os.path.basename(args.out).rsplit(".", 1)[0]:
        sys.exit("Error: output file name must contain 'fusions', otherwise "
                 "FIGENO_SV_FIGURE runs in other_sv mode.")

    genes = read_gtf_genes(args.gtf) if args.gtf else None
    keep_fusions = {f.upper() for f in args.fusion} if args.fusion else None

    best = {}  # name -> (reads, line)
    with open(args.csv, newline="") as fh:
        for row in csv.DictReader(fh):
            fusion = row["fusion genes"].strip()
            if keep_fusions and fusion.upper() not in keep_fusions:
                continue
            if args.classification and row.get("classification") not in args.classification:
                continue
            if args.sample and row.get("sample") != args.sample:
                continue

            five, _, three = fusion.partition(":")
            r1 = region(five.split(","), row["chrom1"], int(float(row["base1"])), genes, args)
            r2 = region(three.split(","), row["chrom2"], int(float(row["base2"])), genes, args)
            # figure name = output file prefix: keep it filesystem-safe
            name = args.prefix + re.sub(r"[^A-Za-z0-9._-]", "_", fusion.replace(":", "-"))
            reads = row.get("spanning reads", "").strip()
            reads = int(reads) if reads.isdigit() else 0
            if name not in best or reads > best[name][0]:
                best[name] = (reads, f"{name} {r1} {r2}")

    with open(args.out, "w") as out:
        out.write(f"# from {os.path.basename(args.csv)} by jaffal2fusions.py\n")
        out.write("# <name> <5' partner chr:start-end> <3' partner chr:start-end>\n")
        for _, line in best.values():
            out.write(line + "\n")
    print(f"Wrote {len(best)} fusion(s) to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
