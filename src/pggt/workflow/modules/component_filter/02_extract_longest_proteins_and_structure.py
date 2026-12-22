#!/usr/bin/env python3
import argparse
import csv
import gzip
import os
import re
import shutil
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
STRUCTURE_HEADER = [
    "sample", "gene_id", "node_id", "chr", "start", "end", "strand",
    "gene_length", "representative_transcript_id", "exon_count",
    "exon_total_length", "cds_exon_count", "cds_total_length",
    "protein_length",
]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract longest CDS-derived protein and gene structure stats from GFF3 plus genome FASTA."
    )
    parser.add_argument("--members", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--gff-dir", required=True)
    parser.add_argument("--genome-dir", required=True)
    parser.add_argument("--out-protein", required=True)
    parser.add_argument("--out-structure", required=True)
    parser.add_argument("--out-missing", required=True)
    parser.add_argument("--workers", type=int, default=1)
    return parser.parse_args()


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_attrs(text):
    attrs = {}
    for part in text.strip().split(";"):
        if not part:
            continue
        if "=" in part:
            key, value = part.split("=", 1)
        elif " " in part:
            key, value = part.split(" ", 1)
        else:
            continue
        attrs[key] = value
    return attrs


def read_samples(path):
    with open(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_wanted_genes(path):
    wanted = defaultdict(set)
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            wanted[row["sample"]].add(row["gene_id"])
    return wanted


def find_existing(candidates):
    for path in candidates:
        if os.path.exists(path) and os.path.getsize(path) > 0:
            return path
    return None


def find_gff(gff_dir, sample):
    candidates = [
        os.path.join(gff_dir, f"{sample}.renamed.sorted.chr.gff3"),
        os.path.join(gff_dir, f"{sample}.gff3"),
        os.path.join(gff_dir, f"{sample}.gff"),
    ]
    path = find_existing(candidates)
    if path:
        return path
    raise SystemExit(f"ERROR: cannot find GFF for sample {sample} in {gff_dir}")


def find_genome(genome_dir, sample):
    exact_names = []
    for ext in [".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz"]:
        exact_names.append(os.path.join(genome_dir, sample + ext))
    path = find_existing(exact_names)
    if path:
        return path

    patterns = []
    for name in os.listdir(genome_dir):
        lower = name.lower()
        if sample.lower() in lower and lower.endswith(
            (".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz")
        ):
            patterns.append(os.path.join(genome_dir, name))
    patterns.sort()
    path = find_existing(patterns)
    if path:
        return path
    raise SystemExit(f"ERROR: cannot find genome FASTA for sample {sample} in {genome_dir}")


class IndexedFasta:
    def __init__(self, path):
        if path.endswith(".gz"):
            raise SystemExit(
                "ERROR: module 2 requires uncompressed FASTA for indexed access: "
                + path
            )
        index_path = path + ".fai"
        if not os.path.isfile(index_path):
            raise SystemExit(f"ERROR: FASTA index is missing: {index_path}")
        self.index = {}
        with open(index_path) as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 5:
                    continue
                chrom, length, offset, line_bases, line_width = fields[:5]
                self.index[chrom] = {
                    "length": int(length),
                    "offset": int(offset),
                    "line_bases": int(line_bases),
                    "line_width": int(line_width),
                }
        self.handle = open(path, "rb")

    def close(self):
        self.handle.close()

    def fetch(self, chrom, start, end):
        if chrom not in self.index or start < 1 or end < start:
            return ""
        info = self.index[chrom]
        if end > info["length"]:
            return ""
        start0 = start - 1
        remaining = end - start + 1
        line_bases = info["line_bases"]
        line_width = info["line_width"]
        offset = (
            info["offset"]
            + (start0 // line_bases) * line_width
            + (start0 % line_bases)
        )
        self.handle.seek(offset)
        chunks = []
        while remaining > 0:
            read_size = remaining + remaining // line_bases + 2
            chunk = self.handle.read(read_size)
            if not chunk:
                break
            sequence = chunk.replace(b"\n", b"").replace(b"\r", b"")
            if len(sequence) > remaining:
                sequence = sequence[:remaining]
            chunks.append(sequence)
            remaining -= len(sequence)
        return b"".join(chunks).decode("ascii").upper()


def feature_length(features):
    return sum(end - start + 1 for start, end in features)


def clean_protein(seq):
    if seq.endswith("*"):
        seq = seq[:-1]
    return seq.replace("*", "X")


def translate_cds(seq):
    seq = seq.upper()
    aas = []
    for idx in range(0, len(seq) - 2, 3):
        codon = seq[idx:idx + 3]
        if re.search("[^ACGT]", codon):
            aas.append("X")
        else:
            aas.append(CODON_TABLE.get(codon, "X"))
    return clean_protein("".join(aas))


def reverse_complement(seq):
    return seq.translate(RC_TABLE)[::-1].upper()


def wrap(seq, width=60):
    for i in range(0, len(seq), width):
        yield seq[i:i + width]


def parse_gff(path, wanted_genes):
    genes = {}
    transcripts = {}
    transcript_to_gene = {}
    exons = defaultdict(list)
    cds = defaultdict(list)

    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _source, feature, start, end, _score, strand, _phase, attr_text = parts
            start_i = int(start)
            end_i = int(end)
            attrs = parse_attrs(attr_text)

            if feature == "gene":
                gene_id = attrs.get("ID") or attrs.get("geneID") or attrs.get("Name")
                if gene_id and gene_id in wanted_genes:
                    genes[gene_id] = {
                        "gene_id": gene_id,
                        "chr": chrom,
                        "start": start_i,
                        "end": end_i,
                        "strand": strand,
                    }
            elif feature in {"mRNA", "transcript"}:
                tid = attrs.get("ID")
                parent = attrs.get("Parent") or attrs.get("geneID")
                if tid and parent and parent in wanted_genes:
                    transcripts[tid] = {
                        "transcript_id": tid,
                        "gene_id": parent,
                        "chr": chrom,
                        "start": start_i,
                        "end": end_i,
                        "strand": strand,
                    }
                    transcript_to_gene[tid] = parent
            elif feature == "exon":
                for parent in attrs.get("Parent", "").split(","):
                    if parent in transcript_to_gene:
                        exons[parent].append((start_i, end_i))
            elif feature == "CDS":
                for parent in attrs.get("Parent", "").split(","):
                    if parent in transcript_to_gene:
                        cds[parent].append((start_i, end_i))

    return genes, transcripts, exons, cds


def choose_representatives(genes, transcripts, exons, cds):
    by_gene = defaultdict(list)
    for tid, tx in transcripts.items():
        by_gene[tx["gene_id"]].append(tid)

    reps = {}
    for gene_id in genes:
        candidates = by_gene.get(gene_id, [])
        if not candidates:
            reps[gene_id] = None
            continue
        candidates.sort(
            key=lambda tid: (
                feature_length(cds.get(tid, [])),
                feature_length(exons.get(tid, [])),
                -len(tid),
                tid,
            ),
            reverse=True,
        )
        reps[gene_id] = candidates[0]
    return reps


def extract_cds_sequence(genome, transcript, cds_features):
    chrom = transcript["chr"]
    genome_chrom = resolve_chrom_name(genome, chrom)
    if genome_chrom is None or not cds_features:
        return ""
    pieces = []
    features = sorted(cds_features)
    for start, end in features:
        pieces.append(genome.fetch(genome_chrom, start, end))
    seq = "".join(pieces)
    if transcript["strand"] == "-":
        seq = reverse_complement(seq)
    return seq


def resolve_chrom_name(genome, chrom):
    if chrom in genome.index:
        return chrom
    candidates = []
    m = re.match(r"^(chr)0([1-9])$", chrom)
    if m:
        candidates.append(f"{m.group(1)}{m.group(2)}")
    m = re.match(r"^(chr)([1-9])$", chrom)
    if m:
        candidates.append(f"{m.group(1)}0{m.group(2)}")
    if chrom.startswith("chr"):
        candidates.append(chrom[3:])
    elif chrom.isdigit():
        candidates.append("chr" + chrom)
        if len(chrom) == 1:
            candidates.append("chr0" + chrom)
    for candidate in candidates:
        if candidate in genome.index:
            return candidate
    return None


def process_sample(sample, wanted_genes, gff_dir, genome_dir, shard_dir):
    protein_path = os.path.join(shard_dir, f"{sample}.protein.fa")
    structure_path = os.path.join(shard_dir, f"{sample}.structure.tsv")
    missing_path = os.path.join(shard_dir, f"{sample}.missing.tsv")
    gff_path = find_gff(gff_dir, sample)
    genome_path = find_genome(genome_dir, sample)
    genes, transcripts, exons, cds = parse_gff(gff_path, wanted_genes)
    reps = choose_representatives(genes, transcripts, exons, cds)
    genome = IndexedFasta(genome_path)
    try:
        with open(protein_path, "w") as protein_out, \
             open(structure_path, "w", newline="") as struct_out, \
             open(missing_path, "w", newline="") as missing_out:
            struct_writer = csv.writer(
                struct_out, delimiter="\t", lineterminator="\n"
            )
            missing_writer = csv.writer(
                missing_out, delimiter="\t", lineterminator="\n"
            )
            for gene_id in sorted(wanted_genes):
                gene = genes.get(gene_id)
                if gene is None:
                    missing_writer.writerow(
                        [sample, gene_id, "gene_not_found_in_gff"]
                    )
                    continue
                tid = reps.get(gene_id)
                tx = transcripts.get(tid) if tid else None
                tx_exons = exons.get(tid, []) if tid else []
                tx_cds = cds.get(tid, []) if tid else []
                cds_seq = (
                    extract_cds_sequence(genome, tx, tx_cds) if tx else ""
                )
                protein = translate_cds(cds_seq) if cds_seq else ""
                if not protein:
                    missing_writer.writerow(
                        [sample, gene_id, "no_cds_or_no_protein"]
                    )
                else:
                    protein_out.write(f">{sample}|{gene_id}\n")
                    for line in wrap(protein):
                        protein_out.write(line + "\n")
                struct_writer.writerow([
                    sample, gene_id, f"{sample}|{gene_id}", gene["chr"],
                    gene["start"], gene["end"], gene["strand"],
                    gene["end"] - gene["start"] + 1, tid or "NA",
                    len(tx_exons), feature_length(tx_exons), len(tx_cds),
                    feature_length(tx_cds), len(protein),
                ])
    finally:
        genome.close()
    return protein_path, structure_path, missing_path


def main():
    args = parse_args()
    if args.workers < 1:
        raise SystemExit("ERROR: --workers must be positive")
    samples = read_samples(args.samples)
    wanted = read_wanted_genes(args.members)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_protein)), exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix="component_structure_shards.",
        dir=os.path.dirname(os.path.abspath(args.out_protein)),
    ) as shard_dir:
        workers = min(args.workers, len(samples))
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as executor:
                futures = [
                    executor.submit(
                        process_sample, sample, wanted[sample], args.gff_dir,
                        args.genome_dir, shard_dir,
                    )
                    for sample in samples
                ]
                shard_paths = [future.result() for future in futures]
        else:
            shard_paths = [
                process_sample(
                    sample, wanted[sample], args.gff_dir, args.genome_dir,
                    shard_dir,
                )
                for sample in samples
            ]

        with open(args.out_protein, "w") as protein_out, \
             open(args.out_structure, "w", newline="") as struct_out, \
             open(args.out_missing, "w", newline="") as missing_out:
            csv.writer(struct_out, delimiter="\t", lineterminator="\n").writerow(
                STRUCTURE_HEADER
            )
            csv.writer(missing_out, delimiter="\t", lineterminator="\n").writerow(
                ["sample", "gene_id", "reason"]
            )
            for protein_path, structure_path, missing_path in shard_paths:
                for source, destination in (
                    (protein_path, protein_out),
                    (structure_path, struct_out),
                    (missing_path, missing_out),
                ):
                    with open(source) as handle:
                        shutil.copyfileobj(handle, destination)


if __name__ == "__main__":
    main()
