"""Shared classification and GFF hierarchy validation for final exports."""

import csv
from pathlib import Path
from urllib.parse import quote


def read_mapping(path, samples):
    mapping = {sample: {} for sample in samples}
    outputs = {sample: set() for sample in samples}
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample", "original_gene_id", "output_gene_id", "decision"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("gene ID mapping lacks required columns")
        for row in reader:
            sample = row["sample"]
            original, output = row["original_gene_id"], row["output_gene_id"]
            decision = row["decision"]
            if sample not in mapping or not original or not output:
                raise ValueError(f"invalid mapping row: {row}")
            if decision not in {"PASS", "NOCODING"}:
                raise ValueError(f"invalid decision: {decision}")
            if decision == "PASS" and original != output:
                raise ValueError(f"PASS mapping must retain original ID: {original}")
            if original in mapping[sample] or output in outputs[sample]:
                raise ValueError(f"duplicate mapping or output ID: {sample}|{original}")
            mapping[sample][original] = row
            outputs[sample].add(output)
    return mapping


def attrs(text):
    return dict(item.split("=", 1) for item in text.split(";") if "=" in item)


def gff_rows(path):
    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                yield number, line, None, {}
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"invalid GFF3 row: {path}:{number}")
            yield number, line, fields, attrs(fields[8])


def index_gff(path):
    """Index IDs, then resolve ownership without requiring parent-first order."""
    genes, nodes = {}, {}
    source_rows = 0
    for number, line, fields, data in gff_rows(path):
        if fields is None:
            continue
        source_rows += 1
        feature_id = data.get("ID", "")
        parents = tuple(filter(None, data.get("Parent", "").split(",")))
        if fields[2] == "gene":
            if not feature_id or feature_id in genes:
                raise ValueError(f"missing or duplicate gene ID: {path}:{number}")
            start, end = int(fields[3]), int(fields[4])
            if start < 1 or end < start:
                raise ValueError(f"invalid gene coordinates: {path}:{number}")
            genes[feature_id] = dict(chrom=fields[0], start=start, end=end,
                                     strand=fields[6], gene_id=feature_id)
        elif not parents and fields[2] not in {"region", "chromosome", "contig", "supercontig"}:
            if not data.get("geneID"):
                raise ValueError(f"unsupported root feature {fields[2]}: {path}:{number}; expected gene hierarchy")
        if feature_id:
            node = (fields[2], parents, tuple(filter(None, data.get("geneID", "").split(","))))
            if feature_id in nodes and nodes[feature_id] != node:
                raise ValueError(f"conflicting feature ID: {path}:{feature_id}")
            nodes[feature_id] = node

    owners, active = {}, set()

    def resolve(feature_id):
        if feature_id in owners:
            return owners[feature_id]
        if feature_id in genes:
            owners[feature_id] = {feature_id}
            return owners[feature_id]
        if feature_id in active:
            raise ValueError(f"cyclic Parent hierarchy: {path}:{feature_id}")
        if feature_id not in nodes:
            raise ValueError(f"dangling Parent or geneID: {path}:{feature_id}")
        active.add(feature_id)
        _, parents, direct_genes = nodes[feature_id]
        result = set()
        for parent in parents + direct_genes:
            result.update(resolve(parent))
        active.remove(feature_id)
        owners[feature_id] = result
        return result

    for feature_id in nodes:
        resolve(feature_id)
    # Validate anonymous child features as well.
    for _, _, fields, data in gff_rows(path):
        if fields is not None:
            for parent in filter(None, (data.get("Parent", "") + "," + data.get("geneID", "")).split(",")):
                resolve(parent)
    # Keep genomic container ancestors (e.g. region) referenced by gene rows.
    def mark_containers(feature, gene, active):
        for parent in nodes[feature][1]:
            if parent in active:
                raise ValueError(f"cyclic Parent hierarchy: {path}:{parent}")
            if parent in genes:
                raise ValueError(f"nested gene roots are unsupported: {path}:{parent}")
            owners[parent].add(gene)
            mark_containers(parent, gene, active | {parent})

    for gene in genes:
        mark_containers(gene, gene, {gene})
    return genes, owners, source_rows


def extract_models(path, output_path, selected, mapping=None):
    genes, owners, source_rows = index_gff(path)
    missing = set(selected) - genes.keys()
    if missing:
        raise ValueError(f"selected genes absent from {path}: {sorted(missing)[:10]}")
    selected = set(selected)
    renamed = {gene: mapping[gene]["output_gene_id"] for gene in selected} if mapping is not None else {}
    retained = {feature for feature, roots in owners.items() if roots & selected}
    output_ids = [renamed.get(feature, feature) for feature in retained]
    if len(output_ids) != len(set(output_ids)):
        raise ValueError(f"gene rename conflicts with feature ID in {path}")
    temporary = output_path.with_name("." + output_path.name + ".tmp")
    count = 0
    with temporary.open("w", encoding="utf-8", newline="") as output:
        for _, line, fields, data in gff_rows(path):
            if fields is None:
                output.write(line)
                continue
            feature_id = data.get("ID", "")
            roots = owners.get(feature_id, set()).copy()
            if not feature_id:
                for parent in filter(None, (data.get("Parent", "") + "," + data.get("geneID", "")).split(",")):
                    roots.update(owners.get(parent, set()))
            if not roots & selected:
                continue
            updates = {}
            if feature_id in renamed:
                updates["ID"] = renamed[feature_id]
            for key in ("Parent", "geneID"):
                if key in data:
                    kept = [renamed.get(p, p) for p in data[key].split(",") if p in retained]
                    updates[key] = ",".join(kept)
            if mapping is not None and fields[2] == "gene":
                updates["PGGT_decision"] = mapping[feature_id]["decision"]
                updates["PGGT_original_gene_id"] = quote(feature_id, safe=".:^*$@!+_?-|%")
            if any(data.get(key) != value for key, value in updates.items()):
                items = []
                for item in fields[8].split(";"):
                    if not item:
                        continue
                    key = item.split("=", 1)[0]
                    items.append(key + "=" + updates.pop(key) if key in updates else item)
                items.extend(key + "=" + value for key, value in updates.items())
                fields[8] = ";".join(items)
                line = "\t".join(fields) + "\n"
            output.write(line)
            count += 1
    temporary.replace(output_path)
    with Path(path).open(encoding="utf-8") as handle:
        stopped = any(line.startswith("##FASTA") for line in handle)
    return len(selected), count, source_rows, stopped
