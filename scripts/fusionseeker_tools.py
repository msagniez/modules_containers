#!/usr/bin/env python3
"""Input and output of FusionSeeker.

genes   GTF with the genes only, all that FusionSeeker uses. FusionSeeker reads them from the first line of each
        gene and needs a second line, so that each line is written twice.

orient  Fusions of FusionSeeker with the 5' gene first. FusionSeeker gives the genes in the order of the
        genome, without strand. The side of the breakpoint that is kept in the fusion is found from its
        supporting reads: with the strand of the gene, it tells the 5' gene (kept before the
        breakpoint) from the 3' gene (kept after). This does not depend on the strand of the reads.
        Both genes can't be ordered if they are both 5' or both 3': 'oriented' is then 'no'.

        base1, base2      breakpoints, 1-based: last and first base of the genes in the fusion
        junction1, 2      nearest exon boundary if it is within --max-shift bases, or the breakpoint
        exon_boundaries   yes if this is the case for both genes
        strand1, 2        strands of the genes. If not ordered: those that give the sides kept
"""
import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict

NAME = re.compile(r'gene_name "([^"]+)"')


def read_gtf(path):
    with open(path, "rb") as fh:
        zipped = fh.read(2) == b"\x1f\x8b"
    with (gzip.open if zipped else open)(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            name = NAME.search(fields[8]) if len(fields) > 8 else None
            if name:
                yield fields, name.group(1)


def genes(args):
    found, spans = [], {}
    for f, name in read_gtf(args.gtf):
        start, end = int(f[3]), int(f[4])
        if f[2] == "gene":
            found.append((f[0], start, end, f[6], name))
        else:
            span = spans.setdefault((f[0], f[6], name), [start, end])
            span[:] = min(span[0], start), max(span[1], end)
    # Genes without a line of their own: from their first to their last base. FusionSeeker would only use
    # their first exon
    known = {(chrom, name) for chrom, _, _, _, name in found}
    found += [(chrom, start, end, strand, name) for (chrom, strand, name), (start, end) in spans.items()
              if (chrom, name) not in known]
    if not found:
        raise SystemExit(f"ERROR: no gene_name in {args.gtf}")
    with open(args.out, "w") as out:
        for chrom, start, end, strand, name in found:
            out.write(f'{chrom}\tgtf\tgene\t{start}\t{end}\t.\t{strand}\t.\tgene_name "{name}";\n' * 2)


def kept_side(bam, chrom, base, reads, window):
    """L if the reads are aligned before the breakpoint, R if after, None if not known."""
    votes = Counter()
    for read in bam.fetch(chrom, max(0, base - window), base + window):
        if read.query_name not in reads or read.is_secondary:
            continue
        before, after = abs(read.reference_end - base), abs(read.reference_start + 1 - base)
        if min(before, after) <= window and before != after:
            votes["L" if before < after else "R"] += 1
    ranked = votes.most_common()
    if not ranked or (len(ranked) > 1 and ranked[0][1] == ranked[1][1]):
        return None
    return ranked[0][0]


def orient(args):
    import pysam

    with open(args.fusions) as fh:
        fusions = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))

    names = {f[g] for f in fusions for g in ("Gene1", "Gene2")}
    strands, exons = defaultdict(set), defaultdict(set)
    for f, name in read_gtf(args.gtf) if names else []:
        if name in names:
            strands[f[0], name].add(f[6])
            if f[2] == "exon":
                exons[f[0], name].add((int(f[3]), int(f[4])))

    columns = ["id", "gene1", "chrom1", "base1", "strand1", "junction1", "gene2", "chrom2", "base2", "strand2",
               "junction2", "reads", "oriented", "exon_boundaries"]
    with pysam.AlignmentFile(args.bam) as bam, open(args.out, "w") as out:
        out.write("\t".join(columns) + "\n")
        for f in fusions:
            reads = set(f["SupportingReads"].split(","))
            ends = []
            for n in "12":
                gene, chrom, base = f["Gene" + n], f["Chrom" + n], int(f["Breakpoint" + n]) + 1
                side = kept_side(bam, chrom, base, reads, args.window)
                strand = next(iter(strands[chrom, gene])) if len(strands[chrom, gene]) == 1 else None
                first = (side == "L") == (strand == "+") if side and strand in ("+", "-") else None
                # Ends of the exons kept before the breakpoint, starts of those kept after
                near = [e[1] if side == "L" else e[0] for e in exons[chrom, gene]] if side else []
                near = min(near, key=lambda b: (abs(b - base), b), default=None)
                on_exon = near is not None and abs(near - base) <= args.max_shift
                ends.append(dict(gene=gene, chrom=chrom, base=base, side=side, first=first,
                                 junction=near if on_exon else base, on_exon=on_exon))
            oriented = {ends[0]["first"], ends[1]["first"]} == {True, False}
            if oriented and ends[1]["first"]:
                ends.reverse()
            row = {"id": f["ID"], "reads": f["NumSupp"], "oriented": "yes" if oriented else "no",
                   "exon_boundaries": "yes" if all(e["on_exon"] for e in ends) else "no"}
            for n, end, forward in zip("12", ends, "LR"):
                row.update({k + n: end[k] for k in ("gene", "chrom", "base", "junction")})
                row["strand" + n] = "+" if end["side"] in (forward, None) else "-"
            out.write("\t".join(str(row[c]) for c in columns) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(required=True)
    p = commands.add_parser("genes")
    p.set_defaults(run=genes)
    p.add_argument("--gtf", required=True)
    p.add_argument("--out", required=True)
    p = commands.add_parser("orient")
    p.set_defaults(run=orient)
    p.add_argument("--fusions", required=True, help="confident_genefusion.txt")
    p.add_argument("--bam", required=True, help="sorted and indexed")
    p.add_argument("--gtf", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--max-shift", type=int, default=20)
    p.add_argument("--window", type=int, default=1000, help="around the breakpoint, to find the ends of the reads")
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
