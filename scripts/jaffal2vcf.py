#!/usr/bin/env python3
"""Convert JAFFAL fusion calls (jaffa_results.csv) into a breakend (BND) VCF
usable by figeno's "sv" track (FIGENO_SV_FIGURE / multifuse.sh).

Each fusion becomes two mated BND records. The bracket notation of ALT encodes
which side of each breakpoint is retained, derived from JAFFAL's strand1/strand2
(transcription strand of the 5' and 3' partner genes):

  5' gene on + : sequence up to base1 is kept (left)   on - : from base1 on (right)
  3' gene on + : sequence from base2 on is kept (right) on - : up to base2 (left)

Usage:
  jaffal2vcf.py jaffa_results.csv -o fusions.vcf
  jaffal2vcf.py jaffa_results.csv -o fusions.vcf --fusion MEF2D:PYGO2 \
      --classification HighConfidence --fai GRCh38.fa.fai
"""
import argparse
import csv
import sys


def alt_for(own_keep, partner_chr, partner_pos, partner_keep):
    """VCF 4.2 BND ALT string. own_keep/partner_keep are 'L' or 'R'."""
    p = f"{partner_chr}:{partner_pos}"
    if own_keep == "L":
        return f"N[{p}[" if partner_keep == "R" else f"N]{p}]"
    return f"]{p}]N" if partner_keep == "L" else f"[{p}[N"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", help="JAFFAL jaffa_results.csv")
    ap.add_argument("-o", "--out", default="-", help="output VCF (default: stdout)")
    ap.add_argument("--fusion", action="append",
                    help="keep only this fusion, e.g. MEF2D:PYGO2 (repeatable)")
    ap.add_argument("--classification", action="append",
                    help="keep only these classes, e.g. HighConfidence (repeatable)")
    ap.add_argument("--sample", help="keep only this JAFFAL sample name")
    ap.add_argument("--fai", help="reference .fai to write ##contig header lines")
    args = ap.parse_args()

    out = sys.stdout if args.out == "-" else open(args.out, "w")
    out.write("##fileformat=VCFv4.2\n")
    out.write("##source=jaffal2vcf.py\n")
    if args.fai:
        with open(args.fai) as fai:
            for line in fai:
                name, length = line.split("\t")[:2]
                out.write(f"##contig=<ID={name},length={length}>\n")
    out.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n')
    out.write('##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">\n')
    out.write('##INFO=<ID=FUSION,Number=1,Type=String,Description="JAFFAL fusion genes (5prime:3prime)">\n')
    out.write('##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description="JAFFAL spanning reads">\n')
    out.write('##INFO=<ID=CLASS,Number=1,Type=String,Description="JAFFAL classification">\n')
    out.write('##INFO=<ID=INFRAME,Number=1,Type=String,Description="JAFFAL inframe call">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    keep_fusions = {f.upper() for f in args.fusion} if args.fusion else None
    n = 0
    with open(args.csv, newline="") as fh:
        for row in csv.DictReader(fh):
            fusion = row["fusion genes"].strip()
            if keep_fusions and fusion.upper() not in keep_fusions:
                continue
            if args.classification and row.get("classification") not in args.classification:
                continue
            if args.sample and row.get("sample") != args.sample:
                continue

            chr1, pos1, s1 = row["chrom1"], int(float(row["base1"])), row["strand1"]
            chr2, pos2, s2 = row["chrom2"], int(float(row["base2"])), row["strand2"]
            keep1 = "L" if s1 == "+" else "R"   # 5' partner
            keep2 = "R" if s2 == "+" else "L"   # 3' partner

            n += 1
            id1, id2 = f"jaffal_{n}_1", f"jaffal_{n}_2"
            reads = row.get("spanning reads", "").strip()
            info = (f"FUSION={fusion};CLASS={row.get('classification', '.')};"
                    f"INFRAME={row.get('inframe', '.')}")
            if reads.isdigit():
                info += f";SUPPORT={reads}"
            out.write(f"{chr1}\t{pos1}\t{id1}\tN\t{alt_for(keep1, chr2, pos2, keep2)}\t.\tPASS\t"
                      f"SVTYPE=BND;MATEID={id2};{info}\n")
            out.write(f"{chr2}\t{pos2}\t{id2}\tN\t{alt_for(keep2, chr1, pos1, keep1)}\t.\tPASS\t"
                      f"SVTYPE=BND;MATEID={id1};{info}\n")

    if out is not sys.stdout:
        out.close()
    print(f"Wrote {n} fusion(s) as {2 * n} BND records", file=sys.stderr)


if __name__ == "__main__":
    main()
