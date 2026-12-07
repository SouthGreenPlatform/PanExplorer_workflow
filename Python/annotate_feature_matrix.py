#!/usr/bin/env python3
"""
annotate_feature_matrix.py - format the presence/absence matrix of genomic elements (defense systems,
prophages...) computed by Perl/GeneratePAVfromBed.pl from their overlaps in the pangenome graph.

Inputs:
  --pav      matrix of GeneratePAVfromBed.pl: ClutserID, then one column per genome (strain name)
             with the element identifiers of the cluster ("-" if absent)
  --elements directory of the <sample>.tsv files of extract_feature_elements.py
  --strains  outputs/genomes/strains.txt (sample <tab> strain name)

Outputs:
  --out      ClusterID, Label (labels of the elements of the cluster, most frequent first),
             Nb_genomes, Nb_elements, then one column per genome with the element identifiers
  --binary   Label_ClusterID, then 0/1 per genome
  --counts   number of elements of each label per genome (without the graph: simple count)
"""

import argparse
import csv
import glob
import os
from collections import Counter, OrderedDict


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pav", required=True)
    parser.add_argument("--elements", required=True)
    parser.add_argument("--strains", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--binary", required=True)
    parser.add_argument("--counts", required=True)
    args = parser.parse_args()

    strain_of = OrderedDict()
    with open(args.strains) as fh:
        for line in fh:
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) >= 2:
                strain_of[parts[0]] = parts[1]
    sample_of = {v: k for k, v in strain_of.items()}

    label_of = {}  # (sample, element) -> label
    for path in glob.glob(os.path.join(args.elements, "*.tsv")):
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                label_of[(row["sample"], row["element"])] = row["label"]

    rows = []
    with open(args.pav) as fh:
        header = fh.readline().rstrip("\n\r").split("\t")
        genomes = header[1:]
        for line in fh:
            cells = line.rstrip("\n\r").split("\t")
            if len(cells) < 2:
                continue
            labels = Counter()
            n_genomes = n_elements = 0
            for genome, cell in zip(genomes, cells[1:]):
                if cell in ("-", ""):
                    continue
                n_genomes += 1
                for element in cell.split(","):
                    n_elements += 1
                    labels[label_of.get((sample_of.get(genome, genome), element), element.rsplit("_", 1)[0])] += 1
            label = "/".join(lab for lab, _ in labels.most_common())
            rows.append((label, cells[0], n_genomes, n_elements, cells[1:]))

    # sorted by label, then most shared first
    rows.sort(key=lambda r: (r[0].lower(), -r[2], int(r[1]) if r[1].isdigit() else 0))
    with open(args.out, "w") as out, open(args.binary, "w") as binary:
        out.write("\t".join(["ClusterID", "Label", "Nb_genomes", "Nb_elements"] + genomes) + "\n")
        binary.write("\t".join(["Element"] + genomes) + "\n")
        for label, cluster, n_genomes, n_elements, cells in rows:
            out.write("\t".join([cluster, label, str(n_genomes), str(n_elements)] + cells) + "\n")
            binary.write("\t".join(["%s_%s" % (label, cluster)] + ["0" if c in ("-", "") else "1" for c in cells]) + "\n")

    counts = OrderedDict()
    for (sample, element), label in label_of.items():
        counts.setdefault(label, Counter())[sample] += 1
    with open(args.counts, "w") as out:
        samples = list(strain_of.keys())
        out.write("\t".join(["Label"] + [strain_of[s] for s in samples]) + "\n")
        for label in sorted(counts, key=str.lower):
            out.write("\t".join([label] + [str(counts[label][s]) for s in samples]) + "\n")


if __name__ == "__main__":
    main()
