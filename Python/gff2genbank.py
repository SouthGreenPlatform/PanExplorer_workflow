#!/usr/bin/env python3
"""
gff2genbank.py - convert a GFF3 annotation that embeds its sequences (##FASTA section)
into a GenBank flat file that follows the conventions expected by the PanExplorer workflow
(Perl/get_data.pl, Perl/bp_genbank2gff3.pl, Perl/GetCogOfCluster.pl).

The GenBank file produced can therefore be processed exactly like an input GenBank file
("input_genbanks" in config.yaml).

Conventions of the output:
  - one record per sequence, in the order of the FASTA section;
  - the LOCUS/ACCESSION of the first record is the sample name (--sample), like the renaming
    done on input GenBank files by the Snakefiles; other records keep their seqid;
  - DEFINITION = organism/strain name (--name), from which get_data.pl builds the strain name;
  - CDS qualifiers on a single line, in this order: locus_tag, product, protein_id, db_xref
    (COG / KEGG found in the GFF attributes), translation (computed from the sequence);
  - pseudogenes (pseudo=true or child of a pseudogene) are written without protein_id nor
    translation, as in NCBI GenBank files, so they are not counted as proteins.

Uses only the Python standard library.

Usage:
  python3 gff2genbank.py -i genome.gff3 -o genome.gb -s SAMPLE [-n "Genus species strain"]
                         [-f genome.fasta] [--table 11]
"""

import argparse
import gzip
import re
import sys
from collections import OrderedDict
from urllib.parse import unquote

# ---------------------------------------------------------------------------------------------
# genetic code
# ---------------------------------------------------------------------------------------------
BASES = "TCAG"
STANDARD_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]
CODE_1 = dict(zip(CODONS, STANDARD_AA))
CODE_4 = dict(CODE_1, TGA="W")
TABLES = {
    1: (CODE_1, {"TTG", "CTG", "ATG"}),
    4: (CODE_4, {"TTA", "TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"}),
    11: (CODE_1, {"TTG", "CTG", "ATT", "ATC", "ATA", "ATG", "GTG"}),
}
COMPLEMENT = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate(nuc, table=11, complete_start=True):
    code, starts = TABLES.get(table, TABLES[11])
    nuc = nuc.upper().replace("U", "T")
    prot = []
    for i in range(0, len(nuc) - 2, 3):
        codon = nuc[i:i + 3]
        aa = code.get(codon, "X")
        if i == 0 and complete_start and codon in starts:
            aa = "M"
        prot.append(aa)
    prot = "".join(prot)
    if prot.endswith("*"):
        prot = prot[:-1]
    # internal stop codons (selenocysteine, frameshift not described...): unknown residue
    return prot.replace("*", "X"), "*" in prot


# ---------------------------------------------------------------------------------------------
# input parsing
# ---------------------------------------------------------------------------------------------
def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_attributes(col9):
    attrs = OrderedDict()
    for field in col9.strip().split(";"):
        field = field.strip()
        if not field or "=" not in field:
            continue
        key, value = field.split("=", 1)
        attrs[key.strip()] = unquote(value.strip())
    return attrs


def read_fasta_lines(lines, seqs, descriptions=None):
    current = None
    chunks = []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current is not None:
                seqs[current] = "".join(chunks)
            fields = line[1:].split(None, 1)
            current = fields[0]
            if descriptions is not None and len(fields) > 1:
                descriptions[current] = fields[1].strip()
            chunks = []
        else:
            chunks.append(line)
    if current is not None:
        seqs[current] = "".join(chunks)


def read_gff(path):
    """Returns (features, seqs, descriptions, regions, comments). features: list of dicts."""
    features = []
    seqs = OrderedDict()
    descriptions = {}
    regions = {}
    comments = []
    with open_text(path) as fh:
        in_fasta = False
        fasta_lines = []
        for line in fh:
            if in_fasta:
                fasta_lines.append(line)
                continue
            if line.startswith("##FASTA"):
                in_fasta = True
                continue
            if line.startswith(">"):  # FASTA without the ##FASTA directive
                in_fasta = True
                fasta_lines.append(line)
                continue
            if line.startswith("#"):
                comments.append(line.rstrip("\n"))
                continue
            cols = line.rstrip("\n\r").split("\t")
            if len(cols) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, col9 = cols[:9]
            attrs = parse_attributes(col9)
            if ftype in ("region", "source"):
                regions.setdefault(seqid, attrs)
                continue
            features.append({
                "seqid": seqid, "type": ftype, "start": int(start), "end": int(end),
                "strand": strand, "phase": int(phase) if phase.isdigit() else 0, "attrs": attrs,
            })
        read_fasta_lines(fasta_lines, seqs, descriptions)
    return features, seqs, descriptions, regions, comments


# ---------------------------------------------------------------------------------------------
# GenBank writing
# ---------------------------------------------------------------------------------------------
def clean_value(value):
    # double quotes would break the qualifiers, single quotes are removed by get_data.pl anyway
    return value.replace('"', "").replace("\n", " ").replace("\r", " ").strip()


def location_string(segments, strand):
    parts = ["%d..%d" % (s, e) for s, e in segments]
    loc = parts[0] if len(parts) == 1 else "join(%s)" % ",".join(parts)
    if strand == "-":
        loc = "complement(%s)" % loc
    return loc


def qualifier(key, value=None, quoted=True):
    pad = " " * 21
    if value is None:
        return "%s/%s\n" % (pad, key)
    if not quoted:  # numeric qualifiers (transl_table, codon_start) are not quoted in GenBank files
        return "%s/%s=%s\n" % (pad, key, value)
    return '%s/%s="%s"\n' % (pad, key, clean_value(value))


def translation_qualifier(prot, width=58):
    pad = " " * 21
    text = '/translation="%s"' % prot
    out = [pad + text[:width] + "\n"]
    for i in range(width, len(text), width + 1):
        out.append(pad + text[i:i + width + 1] + "\n")
    return "".join(out)


def feature_line(ftype, location):
    return "     %-16s%s\n" % (ftype, location)


def origin_block(seq):
    seq = seq.lower()
    out = ["ORIGIN\n"]
    for i in range(0, len(seq), 60):
        chunk = seq[i:i + 60]
        groups = " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))
        out.append("%9d %s\n" % (i + 1, groups))
    out.append("//\n")
    return "".join(out)


DB_PATTERNS = [
    ("COG", re.compile(r"\b(COG\d{4})\b")),
    ("KEGG", re.compile(r"\b(K\d{5})\b")),
]


def db_xrefs(attrs):
    refs = []
    text = ";".join("%s=%s" % (k, v) for k, v in attrs.items())
    for db, pattern in DB_PATTERNS:
        if db == "KEGG":
            # KEGG orthologs only when the attribute explicitly refers to KEGG
            values = [v for k, v in attrs.items() if "kegg" in k.lower() or "KEGG:" in v]
            found = []
            for v in values:
                found.extend(pattern.findall(v))
        else:
            found = pattern.findall(text)
        for ident in OrderedDict.fromkeys(found):
            refs.append("%s:%s" % (db, ident))
    return refs


def is_true(value):
    return value is not None and value.lower() in ("true", "yes", "1")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--gff", required=True, help="GFF3 file with embedded sequences (##FASTA), may be gzipped")
    parser.add_argument("-o", "--out", required=True, help="output GenBank file")
    parser.add_argument("-s", "--sample", required=True, help="sample name: LOCUS/ACCESSION of the first record")
    parser.add_argument("-n", "--name", default="", help="organism/strain name written in DEFINITION (default: description of the first FASTA sequence, else organism/strain attributes of the GFF region, else the sample name)")
    parser.add_argument("-f", "--fasta", default="", help="optional FASTA file, if the sequences are not embedded in the GFF")
    parser.add_argument("--table", type=int, default=11, help="default genetic code (default: 11, overridden by transl_table attributes)")
    args = parser.parse_args()

    features, seqs, descriptions, regions, comments = read_gff(args.gff)
    if args.fasta:
        with open_text(args.fasta) as fh:
            read_fasta_lines(fh, seqs, descriptions)
    if not seqs:
        sys.exit("ERROR: no sequence found in %s (expected a ##FASTA section, or use --fasta)" % args.gff)

    missing = sorted({f["seqid"] for f in features} - set(seqs))
    if missing:
        sys.exit("ERROR: %s: no sequence for seqid(s) %s" % (args.gff, ", ".join(missing[:10])))

    # ---- organism / strain information -------------------------------------------------------
    first_region = regions.get(next(iter(seqs)), {}) if regions else {}
    if not first_region and regions:
        first_region = next(iter(regions.values()))
    name = args.name.strip()
    first_desc = descriptions.get(next(iter(seqs)), "")
    if not name and re.search(r"[A-Za-z]{3,}\s+[A-Za-z]{3,}", first_desc):
        # NCBI-like FASTA header: "Genus species strain X chromosome, complete genome"
        # (same text as the DEFINITION of the GenBank file, cleaned the same way by get_data.pl)
        name = first_desc
    if not name:
        organism = first_region.get("organism") or first_region.get("species") or ""
        for c in comments:
            m = re.match(r"^#+\s*(?:organism|species)\s*[:=\s]\s*([A-Za-z].*)$", c, re.I)
            if m and not m.group(1).startswith("http"):
                organism = organism or m.group(1).strip()
        strain = first_region.get("strain") or first_region.get("isolate") or ""
        name = " ".join(x for x in (organism, strain) if x and x not in organism) or organism or strain
    if not name:
        name = args.sample
    # get_data.pl keeps what is before the first comma of DEFINITION
    name = clean_value(name).split(",")[0].strip() or args.sample
    country = first_region.get("country", "")

    # ---- features ----------------------------------------------------------------------------
    by_id = {}
    for f in features:
        fid = f["attrs"].get("ID")
        if fid and fid not in by_id:
            by_id[fid] = f

    def parent_of(f):
        p = f["attrs"].get("Parent")
        if p:
            return by_id.get(p.split(",")[0])
        return None

    def ancestors(f):
        seen = set()
        p = parent_of(f)
        while p is not None and id(p) not in seen:
            seen.add(id(p))
            yield p
            p = parent_of(p)

    def is_pseudo(f):
        if is_true(f["attrs"].get("pseudo")) or "pseudogene" in f["attrs"]:
            return True
        for a in ancestors(f):
            if a["type"] == "pseudogene" or is_true(a["attrs"].get("pseudo")):
                return True
        return False

    def inherited(f, key):
        if key in f["attrs"]:
            return f["attrs"][key]
        for a in ancestors(f):
            if key in a["attrs"]:
                return a["attrs"][key]
        return None

    # CDS: lines sharing the same ID (or the same Parent when no ID) form one CDS (join)
    cds_groups = OrderedDict()
    rna_features = []
    for n, f in enumerate(features):
        if f["type"] == "CDS":
            key = f["attrs"].get("ID") or ("Parent:" + f["attrs"]["Parent"] if f["attrs"].get("Parent") else "line%d" % n)
            cds_groups.setdefault((f["seqid"], key), []).append(f)
        elif f["type"] in ("tRNA", "rRNA", "tmRNA"):
            rna_features.append(f)

    records = OrderedDict((s, []) for s in seqs)  # seqid -> list of (start, order, text)
    used_ids = set()
    n_cds = n_pseudo = n_internal_stop = 0
    order = 0

    for (seqid, key), parts in cds_groups.items():
        parts.sort(key=lambda x: x["start"])
        strand = parts[0]["strand"]
        segments = [(p["start"], p["end"]) for p in parts]
        main = parts[0]
        attrs = main["attrs"]
        locus_tag = inherited(main, "locus_tag")
        product = attrs.get("product") or inherited(main, "product") or attrs.get("Note") or "hypothetical protein"
        gene_name = attrs.get("gene") or inherited(main, "gene")
        pseudo = is_pseudo(main)
        text = [feature_line("CDS", location_string(segments, strand))]
        if gene_name:
            text.append(qualifier("gene", gene_name))
        if locus_tag:
            text.append(qualifier("locus_tag", locus_tag))
        text.append(qualifier("product", product))
        if pseudo:
            text.append(qualifier("pseudo"))
            n_pseudo += 1
        else:
            protein_id = attrs.get("protein_id") or locus_tag or re.sub(r"^cds-", "", attrs.get("ID", "")) or "%s_cds%d" % (args.sample, len(used_ids) + 1)
            base, k = protein_id, 1
            while protein_id in used_ids:  # identifiers must be unique in the genome
                k += 1
                protein_id = "%s_%d" % (base, k)
            used_ids.add(protein_id)
            table = int(attrs["transl_table"]) if attrs.get("transl_table", "").isdigit() else args.table
            text.append(qualifier("transl_table", str(table), quoted=False))
            for ref in db_xrefs(attrs):
                text.append(qualifier("db_xref", ref))
            text.append(qualifier("protein_id", protein_id))
            # nucleotide sequence of the CDS, in the coding direction, then codon_start (phase)
            seq = seqs[seqid]
            nuc = "".join(seq[s - 1:e] for s, e in segments)
            if strand == "-":
                nuc = revcomp(nuc)
                phase = max(parts, key=lambda x: x["end"])["phase"]
            else:
                phase = parts[0]["phase"]
            partial5 = phase > 0 or "start_range" in attrs or is_true(attrs.get("partial"))
            prot, internal_stop = translate(nuc[phase:], table, complete_start=not partial5)
            if internal_stop:
                n_internal_stop += 1
            if phase:
                text.append(qualifier("codon_start", str(phase + 1), quoted=False))
            text.append(translation_qualifier(prot))
            n_cds += 1
        order += 1
        records[seqid].append((segments[0][0], order, "".join(text), locus_tag, strand, (segments[0][0], segments[-1][1]), pseudo))

    # gene features (one per locus_tag), written before their CDS
    gene_text = {}
    for seqid, feats in records.items():
        for start, o, text, locus_tag, strand, span, pseudo in list(feats):
            if locus_tag and (seqid, locus_tag) not in gene_text:
                g = feature_line("gene", location_string([span], strand)) + qualifier("locus_tag", locus_tag)
                if pseudo:
                    g += qualifier("pseudo")
                gene_text[(seqid, locus_tag)] = g
                feats.append((start, o - 0.5, g, None, None, None, None))

    for f in rna_features:
        attrs = f["attrs"]
        text = feature_line(f["type"], location_string([(f["start"], f["end"])], f["strand"]))
        locus_tag = inherited(f, "locus_tag")
        if locus_tag:
            text += qualifier("locus_tag", locus_tag)
        text += qualifier("product", attrs.get("product") or attrs.get("Name") or f["type"])
        order += 1
        records[f["seqid"]].append((f["start"], order, text, None, None, None, None))

    # ---- output ------------------------------------------------------------------------------
    used_names = set()
    with open(args.out, "w") as out:
        for i, (seqid, feats) in enumerate(records.items()):
            seq = seqs[seqid]
            if i == 0:
                locus = args.sample
            else:
                locus = re.sub(r"[^\w\-\.:]", "_", seqid)
            while locus in used_names:
                locus += "_"
            used_names.add(locus)
            region = regions.get(seqid, {})
            topology = "circular" if is_true(region.get("Is_circular")) else "linear"
            out.write("LOCUS       %-16s %11d bp    DNA     %-8s BCT 01-JAN-1980\n" % (locus, len(seq), topology))
            out.write("DEFINITION  %s.\n" % name)
            out.write("ACCESSION   %s\n" % locus)
            out.write("VERSION     %s\n" % locus)
            out.write("SOURCE      %s\n" % name)
            out.write("  ORGANISM  %s\n" % name)
            out.write("COMMENT     Converted from GFF3 file %s (original seqid: %s).\n" % (args.gff.split("/")[-1], seqid))
            out.write("FEATURES             Location/Qualifiers\n")
            out.write(feature_line("source", "1..%d" % len(seq)))
            out.write(qualifier("organism", name))
            out.write(qualifier("mol_type", "genomic DNA"))
            for key in ("strain", "isolate", "host", "collection-date"):
                value = region.get(key) or (first_region.get(key) if i == 0 else None)
                if value:
                    out.write(qualifier(key.replace("-", "_"), value))
            if country:
                out.write(qualifier("country", country))
            for start, o, text, *_ in sorted(feats, key=lambda x: (x[0], x[1])):
                out.write(text)
            out.write(origin_block(seq))

    sys.stderr.write("%s: %d sequences, %d CDS translated, %d pseudo CDS, %d CDS with internal stop codon(s), organism='%s'\n"
                     % (args.gff, len(seqs), n_cds, n_pseudo, n_internal_stop, name))


if __name__ == "__main__":
    main()
