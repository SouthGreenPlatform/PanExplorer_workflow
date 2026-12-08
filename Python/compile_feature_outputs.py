#!/usr/bin/env python3
"""
compile_feature_outputs.py - gather the outputs of all the categories of genomic elements
(defense systems, prophages, TAL effectors...) of the PGGB workflows of prokaryotes into a single
JSON file, the output given to the PanExplorer application (one dataset in Galaxy).

Inputs, in --featdir (outputs/features), for each category <cat> of --categories:
  <cat>_pav_matrix.tsv : ClusterID, Label, Nb_genomes, Nb_elements, then the element identifiers
                         of the cluster in each genome ("-" if absent)  (annotate_feature_matrix.py)
  <cat>_counts.tsv     : number of elements of each label per genome     (annotate_feature_matrix.py)
  <cat>/<sample>.tsv   : coordinates and description of the elements     (extract_feature_elements.py)
--strains: outputs/genomes/strains.txt (sample <tab> strain name, i.e. the genome names of the matrices)

Output (--out), JSON:
{
  "format": "panexplorer-feature-pav", "version": 1,
  "genomes": ["strain A", ...],                      # order of the columns of the matrices
  "samples": {"strain A": "GCA_xxx", ...},           # sample identifier of each genome
  "categories": {
    "<cat>": {
      "params": {"type": ..., "source": ..., "label": ..., "min_overlap": 20, ...},
      "clusters": [{"id": "12", "label": "NARP2", "nb_genomes": 3, "nb_elements": 3,
                    "elements": {"strain A": ["NARP2_1"], ...}}],   # only the genomes with the element
      "counts": {"NARP2": {"strain A": 1, ...}},
      "elements": {"strain A": {"NARP2_1": {"sequence": ..., "start": 1, "end": 2, "strand": "+",
                                            "label": ..., "type": ..., "source": ..., "description": ...}}}
    }
  }
}
A category without any element is kept, with empty "clusters", "counts" and "elements".
The 0/1 matrix is not stored: a genome is present in a cluster when it is in "elements".
"""

import argparse
import csv
import json
import os
import sys
from collections import OrderedDict

DEFAULT_MIN_OVERLAP = 20


def read_strains(path):
    strain_of = OrderedDict()
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) >= 2 and parts[0]:
                strain_of[parts[0]] = parts[1]
    return strain_of


def to_int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return value


def read_pav(path, genomes):
    clusters = []
    if not os.path.exists(path):
        return clusters
    with open(path) as fh:
        header = fh.readline().rstrip("\n\r").split("\t")
        if len(header) < 4:
            return clusters
        columns = header[4:]
        unknown = [g for g in columns if g not in genomes]
        if unknown:
            sys.stderr.write("Warning: %s: genomes not in strains.txt: %s\n" % (path, ", ".join(unknown)))
        for line in fh:
            cells = line.rstrip("\n\r").split("\t")
            if len(cells) < 4:
                continue
            elements = OrderedDict()
            for genome, cell in zip(columns, cells[4:]):
                if cell not in ("-", ""):
                    elements[genome] = cell.split(",")
            clusters.append(OrderedDict([
                ("id", cells[0]),
                ("label", cells[1]),
                ("nb_genomes", to_int(cells[2])),
                ("nb_elements", to_int(cells[3])),
                ("elements", elements),
            ]))
    return clusters


def read_counts(path):
    counts = OrderedDict()
    if not os.path.exists(path):
        return counts
    with open(path) as fh:
        header = fh.readline().rstrip("\n\r").split("\t")
        columns = header[1:]
        for line in fh:
            cells = line.rstrip("\n\r").split("\t")
            if not cells or not cells[0]:
                continue
            counts[cells[0]] = OrderedDict((g, to_int(c)) for g, c in zip(columns, cells[1:]))
    return counts


def read_elements(catdir, strain_of):
    elements = OrderedDict()
    for sample, strain in strain_of.items():
        path = os.path.join(catdir, sample + ".tsv")
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if not row.get("element"):
                    continue
                info = OrderedDict()
                for key in ("sequence", "start", "end", "strand", "label", "type", "source", "description"):
                    if key in row:
                        info[key] = to_int(row[key]) if key in ("start", "end") else row[key]
                elements.setdefault(strain, OrderedDict())[row["element"]] = info
    return elements


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--categories", required=True, help="JSON of the categories (key feature_pav of config.yaml)")
    parser.add_argument("--featdir", default="outputs/features")
    parser.add_argument("--strains", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    categories = json.loads(args.categories, object_pairs_hook=OrderedDict) or OrderedDict()
    strain_of = read_strains(args.strains)
    genomes = list(strain_of.values())

    result = OrderedDict([
        ("format", "panexplorer-feature-pav"),
        ("version", 1),
        ("genomes", genomes),
        ("samples", OrderedDict((strain, sample) for sample, strain in strain_of.items())),
        ("categories", OrderedDict()),
    ])
    for cat, params in categories.items():
        params = OrderedDict(params or {})
        params.setdefault("min_overlap", DEFAULT_MIN_OVERLAP)
        result["categories"][cat] = OrderedDict([
            ("params", params),
            ("clusters", read_pav(os.path.join(args.featdir, cat + "_pav_matrix.tsv"), genomes)),
            ("counts", read_counts(os.path.join(args.featdir, cat + "_counts.tsv"))),
            ("elements", read_elements(os.path.join(args.featdir, cat), strain_of)),
        ])

    with open(args.out, "w") as out:
        json.dump(result, out, indent=1)
        out.write("\n")


if __name__ == "__main__":
    main()
