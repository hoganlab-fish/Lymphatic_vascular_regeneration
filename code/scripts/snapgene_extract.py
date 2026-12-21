#!/usr/bin/env python3
"""Extract sequences and annotations from a SnapGene .dna file, including a
FASTA and GTF pair that can be appended to a genome for cellranger mkref.

Writes files named after the input, for example for pEGFP.dna:

  For the reference, holding only the genes of interest when --gene and --trim are given:
  pEGFP.fa                One contig: the construct, or with --trim the genes plus padding.
                          Append to the genome FASTA.
  pEGFP.gtf               Genes on that contig. Append to the genome GTF.

  For viewing, always describing the whole construct:
  pEGFP.gb                The whole construct with every SnapGene feature, as GenBank.
  pEGFP_features.tsv      One row per feature: name, type, start, end, strand, length, location.
  pEGFP_features.fa       One FASTA entry per feature, for inspection only. Not for mkref.

Genes in the GTF
  By default every SnapGene feature becomes one gene with the feature's name,
  coordinates and strand, and its SnapGene type as gene_biotype. Features
  that SnapGene stores as touching segments are merged into one interval, and
  parts separated by gaps become exons. Features with the same name that
  overlap on the same strand are merged into one gene. Features with no strand
  or that cross the origin are skipped with a warning. Other genes that overlap
  on the same strand are reported, since Cell Ranger discards reads that fall
  in more than one gene.

  To write chosen genes only, give --gene NAME=FROM[..TO] once per gene. Each
  spans from the start of feature FROM to the end of feature TO, on FROM's
  strand. FROM and TO are feature names exactly as in the table, so quote
  them, e.g. --gene "EGFP=EGFP..SV40 poly(A) signal". With 3' 10x chemistry,
  reads lie within a few hundred bases of the polyA tail, so a gene that stops
  at the stop codon misses most reads. Extending it to the end of the polyA
  signal avoids that, and avoids the overlaps that the default can produce.

Trimming
  By default the contig is the whole construct. With --trim, the contig is cut
  to the span of the genes in the GTF, plus --pad3 bases downstream (3') and
  --pad5 bases upstream (5') of them, in each gene's own orientation, and the
  GTF coordinates are shifted to match. This leaves out the backbone and any
  sequence the genome already holds, such as a zebrafish enhancer, whose reads
  would otherwise align twice and be discarded. The 3' padding keeps reads
  that end at the cleavage site just past the annotated polyA signal. Padding
  stops at the ends of the construct. The FASTA header records the source
  file, the region of the construct kept, the padding actually kept and the
  gene coordinates on the contig, e.g.
    >tg_pEGFP source=pEGFP.dna region=4212-5310 trimmed=yes pad5=100 pad3=100 genes=EGFP:101-999(+)
  Only the first word is the contig name; mkref and STAR ignore the rest.
  Use --trim with --gene, since by default
  the genes cover most of the construct. The GenBank, table and per-feature
  files always describe the whole construct.

Choosing the reporter gene
  Every run prints the construct's features. A reporter is the expressed
  readout of the construct: a coding sequence whose product is measured, set
  between a promoter or enhancer and a polyA signal, often inside Tol2 arms.
  For 3' 10x data, define it from the start of that coding sequence to the
  end of its polyA signal. Common readouts and polyA signals:
    Fluorescent proteins   EGFP, GFP, YFP, Venus, mCherry, tdTomato, DsRed,
                           mScarlet, TagBFP, Kaede, Dendra2, often fused,
                           e.g. H2B-EGFP, nls-mCherry or EGFP-CAAX
    Drivers                Gal4, KalTA4, Gal4FF, CreERT2, rtTA, whose own
                           transcript can be counted as well
    Enzymes                firefly or Renilla luciferase (Fluc, Rluc), lacZ,
                           nitroreductase (nfsB)
    PolyA signals          SV40 poly(A) signal, bGH poly(A) signal, rabbit
                           beta-globin poly(A) signal
  Transgenesis markers, such as cmlc2:EGFP in the heart or cryaa:mCherry in
  the lens, are separate expressed genes. Add each with its own --gene if
  the fish carry one. Examples:
    --gene "EGFP=EGFP..SV40 poly(A) signal"
    --gene "mCherry=mCherry..bGH poly(A) signal"
    --gene "KalTA4=KalTA4..SV40 poly(A) signal" --gene "cryaa_mCherry=mCherry..bGH poly(A) signal"
  FROM and TO must match the printed names exactly, including any Greek
  letters such as β. Features with the same name that overlap are treated as
  one. If one construct has the same name in two separate places, such as
  EGFP in both the reporter and a marker, rename one in SnapGene first.

Prefix
  --prefix is added to the contig name, to the per-feature FASTA names and to
  gene_id and transcript_id in the GTF, to keep them apart from the genome.
  gene_name is NAME without the prefix, since that is what appears in the
  matrix. Greek letters are spelled out, and spaces and other unusual
  characters in any name become underscores.

Adding to a reference
    cat genome.fa pEGFP.fa > genome_gfp.fa
    cat genes.filtered.gtf pEGFP.gtf > genes_gfp.gtf
    cellranger mkref --genome=DR_GRCz11.102_GFP --fasta=genome_gfp.fa --genes=genes_gfp.gtf
  Append to the GTF after any cellranger mkgtf filtering, or set the biotype
  with --biotype to one the filter keeps.

Coordinates in the table and GTF are 1-based and inclusive. A feature that
crosses the origin of a circular plasmid cannot become a gene, so rotate the
sequence in SnapGene first if that is needed.

Needs Biopython 1.77 or later, which reads but cannot write .dna files.

    python snapgene_extract.py pEGFP.dna
    python snapgene_extract.py pEGFP.dna --outdir constructs --prefix tg_ \\
        --gene "EGFP=EGFP..SV40 poly(A) signal" --trim --pad3 100
"""

import argparse
import os
import re
import sys

try:
    from Bio import SeqIO
except ImportError:
    sys.exit("ERROR: Biopython not found. Install it with: pip install biopython")


def feature_name(f):
    """SnapGene stores the feature name as a label or note. Fall back to the feature type."""
    for key in ("label", "note", "gene", "product"):
        if f.qualifiers.get(key):
            return str(f.qualifiers[key][0])
    return f.type


GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "κ": "kappa", "λ": "lambda", "μ": "mu", "σ": "sigma", "ω": "omega"}


def safe(name):
    """A name with no whitespace or characters that FASTA, GTF or STAR handle badly. Greek letters are spelled out."""
    name = "".join(GREEK.get(c, c) for c in name)
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip()).strip("_") or "feature"


def fasta_id(name, used):
    """A unique FASTA identifier, numbered when names repeat."""
    base = safe(name)
    used[base] = used.get(base, 0) + 1
    return base if used[base] == 1 else f"{base}_{used[base]}"


def strand_symbol(strand):
    return {1: "+", -1: "-"}.get(strand, ".")


def feature_exons(f, seqlen):
    """Return (strand, [(start0, end), ...]) for a feature, merging touching segments.

    SnapGene often splits one feature into touching segments, which Biopython
    reads as a joined location. Those are merged into one interval. Parts with
    gaps between them stay as separate exons. Raises ValueError for a feature
    with no strand, mixed strands, or parts that wrap round the origin.
    """
    parts = list(f.location.parts)
    strands = {p.strand for p in parts}
    if len(strands) != 1 or next(iter(strands)) not in (1, -1):
        raise ValueError("no strand" if strands <= {None, 0} else "parts on different strands")
    ivs = sorted((int(p.start), int(p.end)) for p in parts)
    if len(ivs) > 1 and ivs[0][0] == 0 and ivs[-1][1] == seqlen:
        raise ValueError(f"crosses the origin ({f.location})")
    merged = [list(ivs[0])]
    for s0, e0 in ivs[1:]:
        if s0 <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e0)
        else:
            merged.append([s0, e0])
    return next(iter(strands)), [tuple(m) for m in merged]


def find_feature(rec, name):
    """Return (feature, strand, start0, end) for the feature called `name`.

    Several features with this name are accepted when they lie on one strand
    and overlap, such as a CDS and a gene annotation of the same EGFP. Their
    combined extent is returned.
    """
    hits = [f for f in rec.features if feature_name(f) == name]
    if not hits:
        names = ", ".join(sorted({feature_name(f) for f in rec.features}))
        sys.exit(f"ERROR: No feature named '{name}'. Feature names: {names}")
    spans = []
    for f in hits:
        try:
            strand, exons = feature_exons(f, len(rec))
        except ValueError as e:
            sys.exit(f"ERROR: feature '{name}' cannot anchor a gene: {e}. "
                     "If it crosses the origin, rotate the sequence in SnapGene so it does not, then export again.")
        spans.append((exons[0][0], exons[-1][1], strand))
    spans.sort()
    if len({sp[2] for sp in spans}) > 1 or any(b[0] >= a[1] for a, b in zip(spans, spans[1:])):
        sys.exit(f"ERROR: {len(hits)} features named '{name}' that do not overlap on one strand: "
                 + ", ".join(f"{a + 1}-{b}({strand_symbol(st)})" for a, b, st in spans)
                 + ". Rename one in SnapGene.")
    return hits[0], spans[0][2], spans[0][0], max(sp[1] for sp in spans)


def gene_span(rec, spec):
    """Parse NAME=FROM[..TO] into a gene: (name, start, end, strand, type, exons), 1-based inclusive."""
    if "=" not in spec:
        sys.exit(f"ERROR: --gene '{spec}' must look like NAME=FROM or NAME=FROM..TO")
    name, rng = spec.split("=", 1)
    first, _, last = rng.partition("..")
    f1, strand, s1, e1 = find_feature(rec, first)
    _, strand2, s2, e2 = find_feature(rec, last) if last else (f1, strand, s1, e1)
    if strand2 != strand:
        sys.exit(f"ERROR: --gene {spec}: '{first}' and '{last}' are on different strands.")
    # FROM is the 5' end of the gene. On the minus strand that is its highest coordinate.
    if (strand == 1 and e2 < s1) or (strand == -1 and s2 > e1):
        sys.exit(f"ERROR: --gene {spec}: '{last}' lies 5' of '{first}' on this strand, so the gene would cross the origin "
                 "or run backwards. Check the order, or rotate the sequence in SnapGene.")
    start, end = min(s1, s2) + 1, max(e1, e2)
    return safe(name), start, end, strand_symbol(strand), f1.type, [(start, end)]


def all_feature_genes(rec):
    """Every feature as one gene, skipping those that cannot be one.

    Features with the same name that overlap on the same strand, such as a CDS
    and a gene annotation of the same EGFP, are merged into one gene, since two
    overlapping genes would make Cell Ranger discard every read in them.
    Repeated names that do not overlap are numbered.
    """
    found = []
    for f in rec.features:
        name = feature_name(f)
        try:
            strand, exons = feature_exons(f, len(rec))
        except ValueError as e:
            print(f"  WARNING: skipped '{name}': {e}.")
            continue
        for g in found:
            if g["name"] == name and g["strand"] == strand and exons[0][0] < g["end"] and g["start"] < exons[-1][1]:
                print(f"  NOTE: merged overlapping features named '{name}' into one gene.")
                g["exons"] = sorted(g["exons"] + exons)
                g["start"], g["end"] = min(g["start"], exons[0][0]), max(g["end"], exons[-1][1])
                break
        else:
            found.append({"name": name, "type": f.type, "strand": strand, "exons": exons,
                          "start": exons[0][0], "end": exons[-1][1]})
    genes, used = [], {}
    for g in found:
        merged = []
        for s0, e0 in g["exons"]:
            if merged and s0 <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e0)
            else:
                merged.append([s0, e0])
        genes.append((fasta_id(g["name"], used), g["start"] + 1, g["end"], strand_symbol(g["strand"]), g["type"],
                      [(s0 + 1, e0) for s0, e0 in merged]))
    return genes


def warn_overlaps(genes):
    """Report genes that overlap on the same strand, where Cell Ranger discards reads."""
    for i, a in enumerate(genes):
        for b in genes[i + 1:]:
            if a[3] == b[3] and a[1] <= b[2] and b[1] <= a[2]:
                print(f"  WARNING: '{a[0]}' and '{b[0]}' overlap on the {a[3]} strand "
                      f"({max(a[1], b[1])}-{min(a[2], b[2])}); reads there are discarded.")


def trim_region(genes, seqlen, pad5, pad3):
    """1-based inclusive region covering every gene plus padding in its own orientation, clipped to the construct."""
    lo, hi = seqlen, 1
    for name, start, end, strand, ftype, exons in genes:
        up, down = (pad5, pad3) if strand == "+" else (pad3, pad5)
        lo, hi = min(lo, start - up), max(hi, end + down)
    return max(lo, 1), min(hi, seqlen), lo < 1 or hi > seqlen


def shift_genes(genes, offset):
    """Move gene and exon coordinates left by `offset` bases."""
    return [(name, start - offset, end - offset, strand, ftype, [(s - offset, e - offset) for s, e in exons])
            for name, start, end, strand, ftype, exons in genes]


def gtf_lines(contig, genes, prefix, biotype=None, source="SnapGene"):
    out = []
    for name, start, end, strand, ftype, exons in genes:
        gid, tid = f"{prefix}{name}", f"{prefix}{name}-201"
        # A coding sequence gets Ensembl's protein_coding, as in the genome GTF. Other features keep their SnapGene type.
        bt = biotype or ("protein_coding" if ftype == "CDS" else safe(ftype))
        gene_attr = f'gene_id "{gid}"; gene_name "{name}"; gene_biotype "{bt}";'
        tx_attr = f'{gene_attr[:-1]}; transcript_id "{tid}"; transcript_name "{name}-201"; transcript_biotype "{bt}";'
        for feature, attr in (("gene", gene_attr), ("transcript", tx_attr)):
            out.append(f"{contig}\t{source}\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t{attr}\n")
        # Exons are numbered 5' to 3', so from the highest coordinate on the minus strand.
        order = exons if strand == "+" else exons[::-1]
        for i, (s0, e0) in enumerate(order, 1):
            out.append(f'{contig}\t{source}\texon\t{s0}\t{e0}\t.\t{strand}\t.\t{tx_attr} exon_number "{i}";\n')
    return out


def print_features(rec):
    """Print every feature as an aligned table, in coordinate order, for choosing --gene."""
    rows = []
    for f in sorted(rec.features, key=lambda f: int(f.location.start)):
        parts = len(f.location.parts)
        note = f"joined, {parts} parts" if parts > 1 else ""
        rows.append((feature_name(f), f.type, str(int(f.location.start) + 1), str(int(f.location.end)),
                     strand_symbol(f.location.strand), str(len(f.location)), note))
    head = ("name", "type", "start", "end", "strand", "length", "note")
    widths = [max(len(r[i]) for r in rows + [head]) for i in range(len(head))]
    right = {2, 3, 5}
    fmt = lambda r: "    " + "  ".join(c.rjust(w) if i in right else c.ljust(w) for i, (c, w) in enumerate(zip(r, widths))).rstrip()
    print("  Features (1-based, inclusive):")
    print(fmt(head))
    for r in rows:
        print(fmt(r))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dna", help="SnapGene .dna file")
    ap.add_argument("-o", "--outdir", help="Output directory, created if needed. Default: the input file's directory.")
    ap.add_argument("-p", "--prefix", default="", help="Prefix for the contig, per-feature and GTF gene/transcript ids, e.g. tg_.")
    ap.add_argument("-g", "--gene", action="append", default=[], metavar="NAME=FROM[..TO]",
                    help="Write only these genes to the GTF, each spanning feature FROM to feature TO. "
                         "Repeat for more genes. Default: every feature becomes a gene.")
    ap.add_argument("--biotype", help="gene_biotype for every gene in the GTF. Default: the SnapGene feature type.")
    ap.add_argument("--trim", action="store_true", help="Cut the contig to the span of the GTF genes plus padding.")
    ap.add_argument("--pad3", type=int, default=100, help="With --trim, bases kept downstream (3') of the genes. Default: 100.")
    ap.add_argument("--pad5", type=int, default=0, help="With --trim, bases kept upstream (5') of the genes. Default: 0.")
    args = ap.parse_args()
    if args.pad3 < 0 or args.pad5 < 0:
        sys.exit("ERROR: --pad3 and --pad5 must be 0 or more.")

    if not os.path.isfile(args.dna):
        sys.exit(f"ERROR: file not found: {args.dna}")
    try:
        rec = SeqIO.read(args.dna, "snapgene")
    except Exception as e:
        sys.exit(f"ERROR: could not parse {args.dna} as a SnapGene file: {e}")

    stem = os.path.splitext(os.path.basename(args.dna))[0]
    contig = args.prefix + safe(stem)
    outdir = args.outdir or os.path.dirname(os.path.abspath(args.dna))
    os.makedirs(outdir, exist_ok=True)
    out = lambda suffix: os.path.join(outdir, stem + suffix)
    topology = rec.annotations.get("topology", "unknown")

    print(f"{args.dna}: {len(rec)} bp, {topology}, {len(rec.features)} features, contig {contig}")
    if rec.features:
        print_features(rec)
    else:
        print("  No features annotated.")
    if args.gene:
        genes = [gene_span(rec, g) for g in args.gene]
        dup = {g[0] for g in genes if [x[0] for x in genes].count(g[0]) > 1}
        if dup:
            sys.exit(f"ERROR: gene names given more than once: {', '.join(sorted(dup))}")
    else:
        genes = all_feature_genes(rec)
    warn_overlaps(genes)

    rec.annotations.setdefault("molecule_type", "DNA")
    contig_rec = rec
    header = f"source={os.path.basename(args.dna)} region=1-{len(rec)} trimmed=no"
    if args.trim:
        if not genes:
            sys.exit("ERROR: --trim needs at least one gene.")
        lo, hi, clipped = trim_region(genes, len(rec), args.pad5, args.pad3)
        if clipped:
            print("  WARNING: padding reaches the end of the construct and was cut short there.")
        contig_rec = rec[lo - 1:hi]
        genes = shift_genes(genes, lo - 1)
        # Padding actually kept, which is less than requested where it was clipped. 5' and 3' are
        # defined only when every gene is on one strand; otherwise report left and right.
        left = min(g[1] for g in genes) - 1
        right = (hi - lo + 1) - max(g[2] for g in genes)
        strands = {g[3] for g in genes}
        if strands == {"+"}:
            pads = f"pad5={left} pad3={right}"
        elif strands == {"-"}:
            pads = f"pad5={right} pad3={left}"
        else:
            pads = f"pad_left={left} pad_right={right}"
        header = (f"source={os.path.basename(args.dna)} region={lo}-{hi} trimmed=yes {pads} "
                  f"genes={','.join(f'{g[0]}:{g[1]}-{g[2]}({g[3]})' for g in genes)}")
        print(f"  trimmed contig to {lo}-{hi} of the construct, {hi - lo + 1} bp "
              f"(--pad5 {args.pad5}, --pad3 {args.pad3})")
    elif args.pad3 != 100 or args.pad5 != 0:
        print("  NOTE: --pad3 and --pad5 apply only with --trim, so they were ignored.")

    # Contig FASTA. The first word of the header is the contig name, which must match the GTF's first
    # column; mkref and STAR ignore the rest, which records where the contig came from.
    contig_rec.id, contig_rec.description = contig, f"{contig} {header}"
    SeqIO.write(contig_rec, out(".fa"), "fasta")
    written = [out(".fa")]

    if genes:
        with open(out(".gtf"), "w") as fh:
            fh.writelines(gtf_lines(contig, genes, args.prefix, args.biotype))
        written.append(out(".gtf"))

    # Files for viewing the whole construct, always written. Only the FASTA and GTF above go into the reference.
    # GenBank limits the LOCUS name to 16 characters. It is for viewing only, so truncation is harmless.
    rec.id, rec.name, rec.description = contig, contig[:16], stem
    SeqIO.write(rec, out(".gb"), "genbank")
    written.append(out(".gb"))

    used = {}
    with open(out("_features.tsv"), "w") as tsv, open(out("_features.fa"), "w") as fa:
        tsv.write("name\ttype\tstart\tend\tstrand\tlength\tlocation\n")
        for f in rec.features:
            name = feature_name(f)
            start, end = int(f.location.start) + 1, int(f.location.end)
            strand = strand_symbol(f.location.strand)
            seq = f.extract(rec.seq)
            tsv.write(f"{name}\t{f.type}\t{start}\t{end}\t{strand}\t{len(seq)}\t{f.location}\n")
            fa.write(f">{args.prefix}{fasta_id(name, used)} type={f.type} location={start}-{end}({strand}) length={len(seq)}\n{seq}\n")
    written += [out("_features.tsv"), out("_features.fa")]

    for name, start, end, strand, ftype, exons in genes:
        extra = f", {len(exons)} exons" if len(exons) > 1 else ""
        print(f"  gene {name} ({ftype}): {contig}:{start}-{end}({strand}), {end - start + 1} bp{extra}")
    if not genes:
        print("  no features could become genes, so no GTF written.")
    for p in written:
        print(f"  wrote {p}")


if __name__ == "__main__":
    main()
