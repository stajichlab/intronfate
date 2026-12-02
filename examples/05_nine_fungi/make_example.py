#!/usr/bin/env python3
"""Cut a few single-copy families out of the nine-fungi study into a small, self-contained example.

  make_example.py V6_DIR OUT_DIR FAMILY [FAMILY ...]

V6_DIR is bench/V6_orthology_nine_species (data/<taxon>/<taxon>.gff3.gz, proteomes/<taxon>.faa, alignments/A_strict/<family>.aln.fasta,
families/A_strict/taxon_map.tsv, species.nwk). Writes to OUT_DIR: gff/<taxon>.gff3 (the gene, mRNA, exon and CDS lines of the family
members only), proteins/<taxon>.faa, alignments/<family>.aln.fasta, taxon_map.tsv, species.nwk. GFFs are funannotate style: the mRNA ID is
the protein ID (`<ID>-T1`), its Parent is the gene, exon and CDS lines have the mRNA as Parent.
"""
import gzip
import os
import re
import sys


def fasta_ids(path):
    return [l[1:].split()[0] for l in open(path) if l.startswith(">")]


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def main(v6, out, families):
    tmap = dict(l.rstrip("\n").split("\t")[:2] for l in open(f"{v6}/families/A_strict/taxon_map.tsv") if l.strip())
    keep = {}  # taxon -> set of protein IDs
    for fam in families:
        for pid in fasta_ids(f"{v6}/alignments/A_strict/{fam}.aln.fasta"):
            keep.setdefault(tmap[pid], set()).add(pid)
    for sub in ("gff", "proteins", "alignments"):
        os.makedirs(f"{out}/{sub}", exist_ok=True)
    for fam in families:
        os.system(f"cp {v6}/alignments/A_strict/{fam}.aln.fasta {out}/alignments/")
    with open(f"{out}/taxon_map.tsv", "w") as f:
        for pid in sorted(p for s in keep.values() for p in s):
            f.write(f"{pid}\t{tmap[pid]}\n")
    os.system(f"cp {v6}/species.nwk {out}/species.nwk")
    for taxon, pids in sorted(keep.items()):
        genes = {re.sub(r"-T\d+$", "", p) for p in pids}
        with gzip.open(f"{v6}/data/{taxon}/{taxon}.gff3.gz", "rt") as g, open(f"{out}/gff/{taxon}.gff3", "w") as o:
            o.write("##gff-version 3\n")
            for line in g:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 9:
                    continue
                attr = dict(kv.split("=", 1) for kv in c[8].strip(";").split(";") if "=" in kv)
                if (c[2] == "gene" and attr.get("ID") in genes) or (c[2] == "mRNA" and attr.get("ID") in pids) or (
                    c[2] in ("exon", "CDS") and attr.get("Parent") in pids
                ):
                    o.write(line)
        with open(f"{out}/proteins/{taxon}.faa", "w") as o:
            for name, seq in read_fasta(f"{v6}/proteomes/{taxon}.faa"):
                if name in pids:
                    o.write(f">{name}\n{seq}\n")
    print(f"{len(families)} families, {sum(len(s) for s in keep.values())} proteins, {len(keep)} taxa -> {out}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
