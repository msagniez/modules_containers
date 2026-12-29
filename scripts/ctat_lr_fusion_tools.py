#!/usr/bin/env python3
"""Input and output of CTAT-LR-fusion.

library  Download a CTAT genome library and unpack it at the same time. Only the files read by CTAT-LR-fusion are
         downloaded: the positions of these files in the archive (45 GB) are in libraries/<name>.json, made by
         tools/make_library_recipe.py. The download goes on from where it was if the connection is lost.

mode     Tell if the alignments of a BAM can be used as they are (--LR_bam), or if the reads must be aligned
         again (--transcripts). Written as '<bam or reads><tab><genome of the library><tab><reason>'. The
         alignments are used if all the chromosomes of the library (chr1 to chr22, chrX and chrY) are in the
         BAM with the same name and length, and if the BAM has supplementary alignments, without which no
         fusion can be found.
         The other sequences (alternative, unplaced, decoys) may differ: the alignments to a sequence that
         is not in the library are ignored by CTAT-LR-fusion.

results  Fusions of CTAT-LR-fusion in the format of the other fusion tools of the workflow. CTAT-LR-fusion
         stops without writing any file if it has no candidate: the files are then made with only a header.
"""
import argparse
import base64
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import urllib.request
import zlib

LIBRARIES = os.path.join(os.path.dirname(os.path.realpath(__file__)), "libraries")
COLUMNS = ["id", "gene1", "chrom1", "base1", "strand1", "junction1", "gene2", "chrom2", "base2", "strand2",
           "junction2", "reads", "oriented", "exon_boundaries", "ffpm", "annotations"]
# Columns of the version 1.7.1, only used when there is no result
HEADER = ["#FusionName", "num_LR", "LeftGene", "LeftLocalBreakpoint", "LeftBreakpoint", "RightGene",
          "RightLocalBreakpoint", "RightBreakpoint", "SpliceType", "LR_FFPM", "annots"]


# Length of the chromosome 1 of the human genomes
GENOMES = {248956422: "hg38", 249250621: "hg19", 248387328: "hs1"}


def download(url, start, end, size):
    """Bytes start to end (not included) of a file of a given size. Goes on if the connection is lost"""
    done, failures = start, 0
    while done < end:
        try:
            request = urllib.request.Request(url, headers={"Range": f"bytes={done}-{end - 1}"})
            with urllib.request.urlopen(request, timeout=120) as response:
                if response.status != 206 or response.headers["Content-Range"].split("/")[1] != str(size):
                    raise SystemExit("ERROR: the archive has changed, or the server can't send a part of it")
                while True:
                    block = response.read(1 << 22)
                    if not block:
                        break
                    done += len(block)
                    failures = 0
                    yield block
            if done < end:
                raise OSError("connection closed")
        except OSError as error:
            failures += 1
            if failures > 20:
                raise SystemExit(f"ERROR: download stopped at {done} bytes: {error}")
            print(f"{error}: going on from {done} bytes", file=sys.stderr)
            time.sleep(min(60, 2 ** failures))


def library(args):
    path = os.path.join(LIBRARIES, args.name + ".json")
    if not os.path.exists(path):
        known = sorted(name[:-5] for name in os.listdir(LIBRARIES) if name.endswith(".json"))
        raise SystemExit(f"ERROR: unknown library: {args.name}. Known: {', '.join(known)}")
    with open(path) as fh:
        recipe = json.load(fh)
    os.makedirs(args.out)
    # tar fails if one of the files is missing
    tar = subprocess.Popen(["tar", "-xf", "-", "--no-same-owner", "--strip-components=2", "-C", args.out]
                           + [recipe["folder"] + name for name in recipe["files"]], stdin=subprocess.PIPE)
    try:
        for part in recipe["parts"]:
            # The first part has the header of the gzip file. For the others, the decompression starts in the
            # middle of the file, which needs the 32 KB of data found just before
            if part["start"] == 0:
                inflate = zlib.decompressobj(31)
            else:
                inflate = zlib.decompressobj(-15, zdict=base64.b64decode(part["window"]))
            md5, skip, left = hashlib.md5(), part["skip"], part["length"]
            for block in download(recipe["url"], part["start"], part["end"], recipe["size"]):
                md5.update(block)
                data = inflate.decompress(block)
                data, skip = data[skip:][:left], max(0, skip - len(data))
                left -= len(data)
                tar.stdin.write(data)
            if md5.hexdigest() != part["md5"] or left:
                raise SystemExit("ERROR: the downloaded data are not the expected ones (md5)")
        tar.stdin.write(bytes(1024))        # end of a tar archive
        tar.stdin.close()
    except BrokenPipeError:
        raise SystemExit("ERROR: the library could not be unpacked. Is the disk full?")
    except zlib.error as error:
        raise SystemExit(f"ERROR: the downloaded data are not the expected ones ({error})")
    if tar.wait():
        raise SystemExit("ERROR: the library could not be unpacked. Is the disk full?")
    for name, size in recipe["files"].items():
        if os.path.getsize(os.path.join(args.out, name)) != size:
            raise SystemExit(f"ERROR: {name} is not complete")


def lengths(path):
    """Length of each sequence of a fasta, from its index if there is one"""
    if os.path.exists(path + ".fai"):
        with open(path + ".fai") as fh:
            return {f[0]: int(f[1]) for f in (line.split("\t") for line in fh)}
    found, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                found[name] = 0
            else:
                found[name] += len(line.strip())
    return found


def mode(args):
    header = subprocess.run(["samtools", "view", "-H", args.bam], check=True, stdout=subprocess.PIPE,
                            universal_newlines=True).stdout
    aligned = {}
    for line in header.splitlines():
        if line.startswith("@SQ"):
            tags = dict(field.split(":", 1) for field in line.split("\t")[1:])
            aligned[tags["SN"]] = int(tags["LN"])
    genome = {name: size for name, size in lengths(os.path.join(args.library, "ref_genome.fa")).items()
              if re.match(r"(chr)?([0-9]+|X|Y)$", name)}
    if not genome:
        raise SystemExit("ERROR: no chromosome found in the genome of the library")
    name = GENOMES.get(genome.get("chr1", genome.get("1")), "unknown")
    different = [name for name, size in genome.items() if aligned.get(name) != size]
    if different:
        print(f"reads\t{name}\tnot aligned to the genome of the CTAT library ({len(different)} of {len(genome)} "
              "chromosomes have another name or length)")
        return
    # Stops at the first one
    view = subprocess.Popen(["samtools", "view", "-d", "SA", args.bam], stdout=subprocess.PIPE)
    split = view.stdout.readline()
    view.stdout.close()
    status = view.wait()
    if not split and status:
        raise SystemExit(f"ERROR: {args.bam} can't be read")
    print(f"bam\t{name}\tsame genome as the CTAT library" if split else
          f"reads\t{name}\tno supplementary alignment in the BAM")


def write(path, columns, rows):
    with open(path, "w") as out:
        out.write("\t".join(columns) + "\n")
        out.writelines("\t".join(str(row[c]) for c in columns) + "\n" for row in rows)


def results(args):
    predictions = os.path.join(args.outdir, "ctat-LR-fusion.fusion_predictions.tsv")
    if os.path.exists(predictions):
        csv.field_size_limit(sys.maxsize)       # names of all the supporting reads in one field
        with open(predictions, newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
            header, rows = reader.fieldnames, list(reader)
    elif args.none_found:
        header, rows = HEADER, []
    else:
        raise SystemExit(f"ERROR: {predictions} was not written by CTAT-LR-fusion")

    fusions = []
    for i, row in enumerate(rows, 1):
        # e.g. ["Mitelman","ChimerKB","INTERCHROMOSOMAL[chr22--chr9]"]
        notes = re.findall(r'"([^"]*)"', row["annots"])
        if args.exclude_annotations:
            notes = [n for n in notes if not re.search(args.exclude_annotations, n, re.I)]
            row["annots"] = "[" + ",".join(f'"{n}"' for n in notes) + "]"
        fusion = {"id": f"CTAT{i:02d}", "reads": row["num_LR"], "oriented": "yes", "ffpm": row["LR_FFPM"],
                  "exon_boundaries": "yes" if row["SpliceType"] == "ONLY_REF_SPLICE" else "no",
                  "annotations": ";".join(notes)}
        for n, gene, side in zip("12", row["#FusionName"].split("--"), ("Left", "Right")):
            chrom, base, strand = row[side + "Breakpoint"].rsplit(":", 2)
            fusion.update({"gene" + n: gene, "chrom" + n: chrom, "base" + n: base, "junction" + n: base,
                           "strand" + n: strand})
        fusions.append(fusion)

    write(args.prefix + "_ctat-LR-fusion.fusion_predictions.tsv", header, rows)
    write(args.prefix + "_ctat-LR-fusion.fusion_predictions.abridged.tsv", [c for c in header if c != "LR_accessions"], rows)
    write(args.prefix + "_ctat_lr_fusion_oriented.tsv", COLUMNS, fusions)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command")
    commands.required = True
    p = commands.add_parser("library")
    p.set_defaults(run=library)
    p.add_argument("--name", required=True, help="one of the files of libraries/, without .json")
    p.add_argument("--out", required=True)
    p = commands.add_parser("mode")
    p.set_defaults(run=mode)
    p.add_argument("--bam", required=True)
    p.add_argument("--library", required=True)
    p = commands.add_parser("results")
    p.set_defaults(run=results)
    p.add_argument("--outdir", required=True, help="output directory of CTAT-LR-fusion")
    p.add_argument("--none-found", action="store_true", help="CTAT-LR-fusion had no candidate: no file is expected")
    p.add_argument("--exclude-annotations", help="regular expression of the annotations to remove, e.g. cosmic")
    p.add_argument("--prefix", required=True, help="of the files written")
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
