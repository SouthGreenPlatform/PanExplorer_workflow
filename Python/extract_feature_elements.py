#!/usr/bin/env python3
"""
extract_feature_elements.py - extract genomic elements (defense systems, prophages, TAL effectors...)
from a GenBank file of the PanExplorer workflow (outputs/genomes/<sample>.gb), to build presence /
absence matrices of these elements by overlap in the pangenome graph (PGGB workflows), with the
same scripts as the genes (Perl/CreateGenePathsFromGFA.pl, Perl/GeneratePAVfromBed.pl).

Each feature of the GenBank file is described by:
  - type   : the feature key (misc_feature, mobile_element, CDS...), or, for the misc_feature
             written by Python/gff2genbank.py, the type of the original GFF feature
             ("Defense system", "Antidefense system", "gene"...), first part of the /note;
  - source : the tool given in brackets in the /note ("DefenseFinder:3.0.0"), else empty;
  - attributes : the "key: value" of the /note, plus the qualifiers of the feature.
  e.g. /note="Antidefense system [DefenseFinder:3.0.0]; type: NADP; subtype: NARP2"
       -> type "Antidefense system", source "DefenseFinder:3.0.0", subtype "NARP2"

A category selects features with regular expressions (Python syntax, searched, case sensitive
unless (?i) is used) and names its elements with an attribute:
  {"defense_systems": {"type": "[Dd]efense.system", "source": "DefenseFinder", "label": "subtype"}}
Optional keys: "attribute" + "value" (regex that the value of this attribute must match).

Outputs, for each category, in <outdir>/<category>/:
  <sample>.gff : one "CDS" line per element, locus_tag = element identifier (label_N)
                 (the format read by CreateGenePathsFromGFA.pl and GeneratePAVfromBed.pl)
  <sample>.tsv : element, sample, sequence, start, end, strand, label, type, source, description

Usage:
  python3 extract_feature_elements.py --gb outputs/genomes/S.gb --sample S --outdir outputs/features \
      --categories '{"defense_systems": {...}}'
"""

import argparse
import json
import os
import re
import sys
from collections import OrderedDict

DEFAULT_CATEGORIES = OrderedDict([
    ("defense_systems", {"type": "[Dd]efense.system", "source": "DefenseFinder", "label": "subtype"}),
    ("defense_genes", {"type": "^gene$", "source": "DefenseFinder", "label": "gene_name"}),
])


def parse_genbank(path):
    """Yields (locus, key, start, end, strand, qualifiers) for each feature (source excluded)."""
    locus = None
    in_features = False
    feature = None

    def flush(feat):
        if feat is None:
            return None
        key, location, quals = feat
        coords = [int(x) for x in re.findall(r"\d+", location)]
        if not coords:
            return None
        strand = "-" if location.startswith("complement") else "+"
        qualifiers = OrderedDict()
        for q in quals:
            m = re.match(r'^/([^=]+)(?:=(.*))?$', q, re.S)
            if not m:
                continue
            value = (m.group(2) or "").strip()
            if value.startswith('"'):
                value = value.strip('"')
            qualifiers.setdefault(m.group(1), value)
        return (locus, key, min(coords), max(coords), strand, qualifiers)

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith("LOCUS"):
                locus = line.split()[1]
                in_features = False
            elif line.startswith("FEATURES"):
                in_features = True
            elif line.startswith("ORIGIN") or line.startswith("//"):
                res = flush(feature)
                if res and res[1] != "source":
                    yield res
                feature = None
                in_features = False
            elif in_features:
                if len(line) > 5 and line[:5] == "     " and line[5] != " ":
                    res = flush(feature)
                    if res and res[1] != "source":
                        yield res
                    parts = line.split(None, 1)
                    feature = [parts[0], parts[1].strip() if len(parts) > 1 else "", []]
                elif feature is not None:
                    text = line.strip()
                    if text.startswith("/"):
                        feature[2].append(text)
                    elif feature[2]:
                        # continuation of a qualifier (space kept except inside sequences)
                        sep = "" if feature[2][-1].startswith("/translation") else " "
                        feature[2][-1] += sep + text
                    else:
                        feature[1] += text  # continuation of the location


NOTE_RE = re.compile(r"^(?P<type>[^\[;]+?)(?:\s*\[(?P<source>[^\]]*)\])?(?:;\s*(?P<attrs>.*))?$", re.S)


def describe(key, qualifiers):
    """Returns (type, source, attributes) of a feature."""
    attrs = OrderedDict()
    ftype, source = key, ""
    note = qualifiers.get("note", "")
    if key == "misc_feature" and note:
        m = NOTE_RE.match(note)
        if m:
            ftype = m.group("type").strip()
            source = (m.group("source") or "").strip()
            for item in re.split(r";\s+", m.group("attrs") or ""):
                if ":" in item:
                    k, v = item.split(":", 1)
                    attrs.setdefault(k.strip(), v.strip())
    for k, v in qualifiers.items():
        attrs.setdefault(k, v)
    return ftype, source, attrs


def safe_label(value):
    label = re.sub(r"[^A-Za-z0-9_.\-]+", "_", value.strip()).strip("_")
    return label or "element"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--gb", required=True, help="GenBank file of the genome")
    parser.add_argument("--sample", required=True, help="sample name (outputs: <outdir>/<category>/<sample>.gff/.tsv)")
    parser.add_argument("--outdir", required=True, help="output directory")
    parser.add_argument("--categories", default="", help="categories as JSON (default: DefenseFinder systems and genes)")
    args = parser.parse_args()

    categories = json.loads(args.categories, object_pairs_hook=OrderedDict) if args.categories else DEFAULT_CATEGORIES
    compiled = OrderedDict()
    for name, spec in categories.items():
        spec = spec or {}
        compiled[name] = {
            "type": re.compile(spec.get("type", ".")),
            "source": re.compile(spec.get("source", "")),
            "attribute": spec.get("attribute"),
            "value": re.compile(spec.get("value", ".")),
            "label": spec.get("label", ""),
        }

    elements = OrderedDict((name, []) for name in compiled)
    for locus, key, start, end, strand, qualifiers in parse_genbank(args.gb):
        ftype, source, attrs = describe(key, qualifiers)
        for name, c in compiled.items():
            if not c["type"].search(ftype) or not c["source"].search(source):
                continue
            if c["attribute"] and not c["value"].search(attrs.get(c["attribute"], "")):
                continue
            label = attrs.get(c["label"]) if c["label"] else None
            elements[name].append((locus, start, end, strand, label or ftype, ftype, source,
                                   qualifiers.get("note", "") or "; ".join("%s: %s" % kv for kv in attrs.items())))

    for name, elems in elements.items():
        outdir = os.path.join(args.outdir, name)
        os.makedirs(outdir, exist_ok=True)
        seen = set()
        counts = {}
        with open(os.path.join(outdir, args.sample + ".gff"), "w") as gff, \
                open(os.path.join(outdir, args.sample + ".tsv"), "w") as tsv:
            gff.write("##gff-version 3\n")
            tsv.write("element\tsample\tsequence\tstart\tend\tstrand\tlabel\ttype\tsource\tdescription\n")
            for locus, start, end, strand, label, ftype, source, desc in sorted(elems, key=lambda e: (e[0], e[1], e[2])):
                if (locus, start, end, strand, label) in seen:  # same element given twice
                    continue
                seen.add((locus, start, end, strand, label))
                base = safe_label(label)
                counts[base] = counts.get(base, 0) + 1
                element = "%s_%d" % (base, counts[base])
                gff.write("%s\tPanExplorer\tCDS\t%d\t%d\t.\t%s\t0\tID=%s;locus_tag=%s\n" % (locus, start, end, strand, element, element))
                tsv.write("\t".join([element, args.sample, locus, str(start), str(end), strand, label, ftype, source,
                                     desc.replace("\t", " ")]) + "\n")
        sys.stderr.write("[extract_feature_elements] %s %s: %d elements\n" % (args.sample, name, len(seen)))


if __name__ == "__main__":
    main()
