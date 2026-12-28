#!/usr/bin/env python3
"""Input and output of LongGF.

gtf     Annotation as LongGF needs it: not compressed, with a line for each gene. Only the genes,
        transcripts and exons are kept, as LongGF does not use the other lines. LongGF ignores the genes
        without gene_type or gene_biotype, without a warning: it is an error if no gene has it.

orient  Table of the fusions of the log of LongGF, with the 5' gene first. LongGF gives the genes in the
        order of their identifiers. For each gene, the log has the side of the breakpoint that is
        covered by the reads: with the strand of the gene, it tells the 5' gene (kept before the
        breakpoint) from the 3' gene (kept after). This does not depend on the strand of the reads.
        Both genes can't be ordered if they are both 5' or both 3': 'oriented' is then 'no'.

        base1, base2      breakpoints of LongGF (mean of the reads), 1-based
        junction1, 2      nearest exon boundary if it is within --max-shift bases of the most frequent
                          breakpoint of the reads, or the breakpoint of LongGF
        exon_boundaries   yes if this is the case for both genes
        strand1, 2        strands of the genes. If not ordered: those that give the sides kept
"""
import argparse
import gzip
import re
from collections import defaultdict

# GF  GENE1:GENE2 12 12 supporting reads=12/12 <pos>:<reads>;... <pos>:<reads>;... chr1:<pos> <reads after the
# breakpoint>/<before>:<n>:<n> chr2:<pos> <after>/<before>:<n>:<n>
FUSION = re.compile(r"GF\t(\S+):(\S+) (\d+) \d+ supporting reads=\S+ (\S+) (\S+) "
                    r"(\S+):(\d+) (\d+)/(\d+):\S+ (\S+):(\d+) (\d+)/(\d+):\S+$")
COLUMNS = ["id", "gene1", "chrom1", "base1", "strand1", "junction1", "gene2", "chrom2", "base2", "strand2",
           "junction2", "reads", "oriented", "exon_boundaries"]


def read_gtf(path):
    with open(path, "rb") as fh:
        zipped = fh.read(2) == b"\x1f\x8b"
    with (gzip.open if zipped else open)(path, "rt") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if not line.startswith("#") and len(fields) > 8 and fields[2] in ("gene", "transcript", "exon"):
                yield fields


def attribute(fields, name):
    found = re.search(rf'(?:^|[ ;]){name} "([^"]+)"', fields[8])
    return found.group(1) if found else None


def gtf(args):
    known, missing, typed = set(), {}, False
    with open(args.out, "w") as out:
        for f in read_gtf(args.gtf):
            gene_id = attribute(f, "gene_id")
            gene_type = attribute(f, "gene_type") or attribute(f, "gene_biotype")
            typed = typed or gene_type is not None
            if f[2] == "gene":
                known.add((f[0], gene_id))
            else:
                start, end = int(f[3]), int(f[4])
                gene = missing.setdefault((f[0], gene_id), [start, end, f[6], gene_type, attribute(f, "gene_name")])
                gene[:2] = min(gene[0], start), max(gene[1], end)
            out.write("\t".join(f) + "\n")
        # Genes without a line of their own, which gives their name and size to LongGF
        for (chrom, gene_id), (start, end, strand, gene_type, name) in missing.items():
            if (chrom, gene_id) not in known and gene_type:
                out.write(f'{chrom}\tgtf\tgene\t{start}\t{end}\t.\t{strand}\t.\tgene_id "{gene_id}"; '
                          f'gene_type "{gene_type}"; gene_name "{name or gene_id}";\n')
    if not typed:
        raise SystemExit(f"ERROR: no gene_type nor gene_biotype in {args.gtf}: LongGF would ignore all the genes")


def most_frequent(positions):
    counts = [tuple(map(int, p.split(":"))) for p in positions.split(";")]
    return max(counts, key=lambda c: (c[1], -c[0]))[0]


def orient(args):
    with open(args.log) as fh:
        lines = [line.rstrip("\n") for line in fh]
    # The last line written before the fusions: LongGF has finished
    if not any(line.startswith("Potential_fusion:") for line in lines):
        raise SystemExit(f"ERROR: {args.log} is not complete")

    fusions = []
    for line in lines:
        if not line.startswith("GF\t"):
            continue
        found = FUSION.match(line)
        if not found:
            raise SystemExit(f"ERROR: line of {args.log} not understood: {line}")
        g1, g2, reads, pos1, pos2, chrom1, mean1, after1, before1, chrom2, mean2, after2, before2 = found.groups()
        fusions.append((reads, [(g1, chrom1, mean1, pos1, after1, before1), (g2, chrom2, mean2, pos2, after2, before2)]))

    # LongGF adds or removes chr to the names of the chromosomes
    short = lambda chrom: re.sub("^chr", "", chrom, flags=re.I)
    names = {(short(end[1]), end[0]) for _, ends in fusions for end in ends}
    strands, exons = defaultdict(set), defaultdict(set)
    for f in read_gtf(args.gtf) if names else []:
        for name in {attribute(f, "gene_name"), attribute(f, "gene_id")}:
            key = short(f[0]), name
            if key in names:
                strands[key].add(f[6])
                if f[2] == "exon":
                    exons[key].add((int(f[3]), int(f[4])))

    with open(args.out, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for i, (reads, genes) in enumerate(fusions, 1):
            ends = []
            for gene, chrom, mean, positions, after, before in genes:
                after, before, base, usual = int(after), int(before), int(mean) + 1, most_frequent(positions) + 1
                side = "L" if before > after else "R" if after > before else None
                key = short(chrom), gene
                strand = next(iter(strands[key])) if len(strands[key]) == 1 else None
                first = (side == "L") == (strand == "+") if side and strand in ("+", "-") else None
                # Ends of the exons kept before the breakpoint, starts of those kept after
                near = [e[1] if side == "L" else e[0] for e in exons[key]] if side else []
                near = min(near, key=lambda b: (abs(b - usual), b), default=None)
                on_exon = near is not None and abs(near - usual) <= args.max_shift
                ends.append(dict(gene=gene, chrom=chrom, base=base, side=side, first=first,
                                 junction=near if on_exon else base, on_exon=on_exon))
            oriented = {ends[0]["first"], ends[1]["first"]} == {True, False}
            if oriented and ends[1]["first"]:
                ends.reverse()
            row = {"id": f"GF{i:02d}", "reads": reads, "oriented": "yes" if oriented else "no",
                   "exon_boundaries": "yes" if all(e["on_exon"] for e in ends) else "no"}
            for n, end, forward in zip("12", ends, "LR"):
                row.update({k + n: end[k] for k in ("gene", "chrom", "base", "junction")})
                row["strand" + n] = "+" if end["side"] in (forward, None) else "-"
            out.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(required=True)
    p = commands.add_parser("gtf")
    p.set_defaults(run=gtf)
    p.add_argument("--gtf", required=True, help=".gz or not")
    p.add_argument("--out", required=True)
    p = commands.add_parser("orient")
    p.set_defaults(run=orient)
    p.add_argument("--log", required=True, help="output of LongGF")
    p.add_argument("--gtf", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--max-shift", type=int, default=20)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
