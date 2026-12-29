#!/usr/bin/env python3
"""Make scripts/libraries/<name>.json, used to download only the files of a CTAT genome library that CTAT-LR-fusion reads.

    make_library_recipe.py <url of the plug-n-play.tar.gz> <output.json>

To run once per library, by a maintainer. The whole archive is read once (nothing is kept on the disk), then the
needed parts are read again for their md5: count 30 to 60 minutes. Only works with archives made by pigz, which often writes
a marker between its blocks of 128 KB: the decompression can start at a marker if the 32 KB of data before it are known.
"""
import base64
import hashlib
import json
import os
import sys
import urllib.request
import zlib

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "..", "scripts"))
from ctat_lr_fusion_tools import download  # noqa: E402

FILES = ["AnnotFilterRule.pm", "ref_genome.fa", "ref_genome.fa.fai", "ref_genome.fa.mm2", "ref_annot.gtf",
         "ref_annot.gtf.gene_spans", "ref_annot.gtf.mm2.splice.bed", "ref_annot.prot_info.dbm", "pfam_domains.dbm",
         "blast_pairs.idx", "trans.blast.align_coords.align_coords.dbm", "fusion_annot_lib.idx"]
MARKER = b"\0\0\xff\xff"
GAP = 50_000_000        # two files closer than this in the archive are downloaded together


def members(url, size):
    """Files of the archive: name, size, position of the start and of the end in the unpacked archive, and for each of
    the two the last marker before (position in the archive, position in the unpacked archive, 32 KB before)"""
    inflate = zlib.decompressobj(31)
    markers = [(0, 0, b"")]
    read = unpacked = position = 0          # position: of the next header
    window = header = rest = b""
    found, name, start = [], None, None

    def add(data):
        nonlocal unpacked, position, header, window, name, start
        window = (window + data)[-32768:]
        if position < unpacked + len(data) or header:
            header += data[max(0, position - unpacked):] if not header else data
        unpacked += len(data)
        while len(header) >= 512:
            block = header[:512]
            marker = [m for m in markers if m[1] <= position][-1]
            if found and found[-1]["next"] is None:
                found[-1]["next"] = marker
            if block == bytes(512):         # end of the archive
                position, header = float("inf"), b""
                return
            if block[257:262] != b"ustar":
                raise SystemExit("ERROR: not a tar archive")
            field = block[124:136]
            length = int.from_bytes(field[1:], "big") if field[0] & 0x80 else int(field.strip(b"\0 ") or b"0", 8)
            step = 512 + (length + 511) // 512 * 512
            if block[156:157] == b"L":      # name of over 100 characters: written before the header of the file
                if len(header) < step:
                    return
                name, start = header[512:512 + length].rstrip(b"\0").decode(), (position, marker)
            else:
                begin, first = start or (position, marker)
                found.append({"name": name or block[:100].split(b"\0")[0].decode(), "size": length, "begin": begin,
                              "end": position + step, "marker": first, "next": None})
                name = start = None
            position += step
            header = header[step:]

    for data in download(url, 0, size, size):
        data, last = rest + data, 0
        while True:
            at = data.find(MARKER, last)
            if at < 0:
                break
            add(inflate.decompress(data[last:at + 4]))
            read += at + 4 - last
            last = at + 4
            markers = markers[-11:] + [(read, unpacked, window)]
        keep = max(last, len(data) - 3)     # a marker may be cut between two blocks
        add(inflate.decompress(data[last:keep]))
        read += keep - last
        rest = data[keep:]
    return found


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    url, output = sys.argv[1:]
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=120) as response:
        size = int(response.headers["Content-Length"])
    build(url, size, members(url, size), output)


def build(url, size, found, output):
    needed = [m for m in found if os.path.basename(m["name"]) in FILES]
    missing = set(FILES) - {os.path.basename(m["name"]) for m in needed}
    if missing:
        raise SystemExit(f"ERROR: not in the archive: {', '.join(missing)}")
    parts = []
    for m in needed:
        # A marker is found at most 1 MB after the end of the file
        end = min(size, (m["next"][0] if m["next"] else size) + 1_000_000)
        if parts and m["marker"][0] - parts[-1]["end"] < GAP:
            parts[-1].update(end=end, length=m["end"] - parts[-1]["begin"])
        else:
            parts.append({"start": m["marker"][0], "end": end, "skip": m["begin"] - m["marker"][1], "begin": m["begin"],
                          "length": m["end"] - m["begin"], "window": base64.b64encode(m["marker"][2]).decode()})
    for part in parts:
        del part["begin"]
        md5 = hashlib.md5()
        for block in download(url, part["start"], part["end"], size):
            md5.update(block)
        part["md5"] = md5.hexdigest()
    recipe = {"url": url, "size": size, "folder": os.path.dirname(needed[0]["name"]) + "/",
              "files": {os.path.basename(m["name"]): m["size"] for m in needed}, "parts": parts}
    with open(output, "w") as out:
        json.dump(recipe, out, indent=1)
        out.write("\n")
    print(f"to download: {sum(p['end'] - p['start'] for p in parts)} bytes, "
          f"on the disk: {sum(recipe['files'].values())} bytes")


if __name__ == "__main__":
    main()
