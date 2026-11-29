"""
Build the human gene x article table for the literature analysis from a PubTator3 snapshot.

Reads the snapshot's raw `gene.gz` (gene2pubtator3) and `ncbi_gene_info.gz` (NCBI
gene_info), checks each against the sha256 in its download manifest, and keeps one row
per (PMID, human Entrez gene) under the rules in the config file:

1. text-mined annotations only: the row's resource list includes `PubTator3`
   (the 2022 table held only GNormPlus text-mining rows);
2. single-gene concepts only: multi-gene ids such as `5595;5594` are dropped
   (the 2022 table held none);
3. human genes only: the Entrez id has tax_id 9606 in the same snapshot's gene_info;
4. one row per (PMID, gene), checked rather than enforced: the snapshot holds one
   row per pair, whose `mentions` field lists every surface form;
5. articles annotated with more than `max_genes_per_pmid` human genes are dropped
   (gene-list papers).

Writes, under `out_dir`:
- `human_genes.feather`: columns `pmid`, `concept_id` (the Entrez Gene id) and
  `mentions` (PubTator's |-separated surface forms, read by the notebook's alias filters);
- `genes.tsv`: Entrez id, symbol and gene type of every human gene in the table, from
  the same gene_info;
- `filter_summary.json`: inputs and their verified hashes, the config, the rows each
  rule removed, and the outputs' hashes.

Usage: python filter_genes.py <config.toml>
"""

import gzip
import hashlib
import json
import sys
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as csv
import pyarrow.feather as feather

HUMAN_TAX_ID = 9606
GENE_COLUMNS = ["pmid", "type", "concept_id", "mentions", "resource"]


class HashingReader:
    """Wraps a binary file so its sha256 is computed while it is read."""

    def __init__(self, fp):
        self.fp = fp
        self.sha256 = hashlib.sha256()
        self.closed = False

    def read(self, size=-1):
        chunk = self.fp.read(size)
        self.sha256.update(chunk)
        return chunk

    def readable(self):
        return True

    def close(self):
        self.closed = True


def manifest_sha256(raw: Path) -> dict:
    manifest = raw.with_name(raw.name.removesuffix(".gz") + ".manifest.json")
    record = json.loads(manifest.read_text())
    if Path(record["output_path"]).name != raw.name:
        raise ValueError(f"{manifest} describes {record['output_path']}, not {raw}")
    return {"path": str(raw), "manifest": str(manifest), "url": record["url"],
            "size_bytes": record["size_bytes"], "sha256": record["sha256"],
            "downloaded_at": record["downloaded_at"]}


def stream_tsv(raw: Path, columns, types, header: bool):
    """Yield record batches from a gzipped TSV and return its sha256 when exhausted."""
    with open(raw, "rb") as fh:
        hashing = HashingReader(fh)
        with gzip.GzipFile(fileobj=hashing) as gz:
            reader = csv.open_csv(
                gz,
                read_options=csv.ReadOptions(column_names=None if header else columns,
                                             block_size=1 << 26),
                parse_options=csv.ParseOptions(delimiter="\t", quote_char=False,
                                               escape_char=False),
                convert_options=csv.ConvertOptions(column_types=types,
                                                   include_columns=list(types)),
            )
            yield from reader
        # read any bytes the gzip reader left unread (trailing padding) so the hash
        # covers the whole file
        while hashing.read(1 << 20):
            pass
    return hashing.sha256.hexdigest()


def verify(name: str, expected: dict, actual: str):
    if actual != expected["sha256"]:
        raise SystemExit(f"{name}: sha256 {actual} does not match manifest {expected['sha256']}")


def human_genes(path: Path, expected: dict) -> pd.DataFrame:
    types = {"#tax_id": pa.int64(), "GeneID": pa.int64(), "Symbol": pa.string(),
             "type_of_gene": pa.string()}
    keep = []
    gen = stream_tsv(path, None, types, header=True)
    while True:
        try:
            batch = next(gen)
        except StopIteration as stop:
            digest = stop.value
            break
        keep.append(batch.filter(pc.equal(batch["#tax_id"], HUMAN_TAX_ID)))
    verify("gene_info", expected, digest)
    table = pa.Table.from_batches(keep)
    genes = table.to_pandas().rename(columns={"GeneID": "entrez", "Symbol": "symbol"})
    genes = genes[["entrez", "symbol", "type_of_gene"]]
    if genes.entrez.duplicated().any():
        raise SystemExit("gene_info: duplicated human GeneID")
    return genes


def gene_rows(path: Path, expected: dict, human: np.ndarray, counts: dict) -> pd.DataFrame:
    types = {name: pa.string() for name in GENE_COLUMNS}
    types["pmid"] = pa.int64()
    kept = []
    gen = stream_tsv(path, GENE_COLUMNS, types, header=False)
    while True:
        try:
            batch = next(gen)
        except StopIteration as stop:
            digest = stop.value
            break
        counts["input_rows"] += batch.num_rows
        if pc.any(pc.not_equal(batch["type"], "Gene")).as_py():
            raise SystemExit("gene.gz: a row's type is not Gene")

        # the resource field is a |-separated list of sources
        text_mined = pc.match_substring_regex(batch["resource"], r"(^|\|)PubTator3(\||$)")
        text_mined = text_mined.to_numpy(zero_copy_only=False)
        counts["removed_not_text_mined"] += int((~text_mined).sum())
        batch = batch.filter(pa.array(text_mined))

        single = pc.match_substring_regex(batch["concept_id"], r"^[0-9]+$")
        counts["removed_multi_gene_concept"] += int(pc.sum(pc.invert(single)).as_py() or 0)
        batch = batch.filter(single)

        ids = pc.cast(batch["concept_id"], pa.int64()).to_numpy()
        is_human = np.isin(ids, human)
        counts["removed_not_human"] += int((~is_human).sum())
        is_human = pa.array(is_human)
        kept.append(pa.table({"pmid": batch["pmid"].filter(is_human),
                              "concept_id": pa.array(ids).filter(is_human),
                              "mentions": batch["mentions"].filter(is_human)}))
    verify("gene", expected, digest)
    return pa.concat_tables(kept).to_pandas()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def main(config_arg: str):
    config_path = Path(config_arg)
    config = tomllib.loads(config_path.read_text())
    snapshot = Path(config["snapshot_dir"])
    out_dir = Path(config["out_dir"])
    max_genes = int(config["max_genes_per_pmid"])
    out_dir.mkdir(parents=True, exist_ok=True)

    inputs = {"gene": manifest_sha256(snapshot / "raw" / "gene.gz"),
              "gene_info": manifest_sha256(snapshot / "raw" / "ncbi_gene_info.gz")}

    genes = human_genes(Path(inputs["gene_info"]["path"]), inputs["gene_info"])
    counts = {"input_rows": 0, "removed_not_text_mined": 0, "removed_multi_gene_concept": 0,
              "removed_not_human": 0}
    table = gene_rows(Path(inputs["gene"]["path"]), inputs["gene"],
                      genes.entrez.to_numpy(), counts)

    if table.duplicated(["pmid", "concept_id"]).any():
        raise SystemExit("gene.gz: a (PMID, gene) pair appears on more than one row")

    per_pmid = table.groupby("pmid").size()
    over = per_pmid.index[per_pmid > max_genes]
    dropped = table.pmid.isin(over)
    counts["removed_gene_list_articles"] = int(dropped.sum())
    counts["gene_list_articles"] = len(over)
    table = table[~dropped].sort_values(["pmid", "concept_id"]).reset_index(drop=True)
    counts["output_rows"] = len(table)
    counts["output_pmids"] = int(table.pmid.nunique())
    counts["output_genes"] = int(table.concept_id.nunique())

    removed = sum(v for k, v in counts.items() if k.startswith("removed_"))
    if counts["input_rows"] - removed != counts["output_rows"]:
        raise SystemExit(f"row accounting does not balance: {counts}")

    out_table = out_dir / "human_genes.feather"
    feather.write_feather(pa.Table.from_pandas(table, preserve_index=False), out_table,
                          compression="zstd")
    out_genes = out_dir / "genes.tsv"
    genes[genes.entrez.isin(table.concept_id.unique())].sort_values("entrez").to_csv(
        out_genes, sep="\t", index=False)

    summary = {
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "script": {"path": Path(__file__).name, "sha256": sha256_file(Path(__file__))},
        "config": {"path": config_path.name, "sha256": sha256_file(config_path), **config},
        "inputs": {k: {**v, "sha256_verified": True} for k, v in inputs.items()},
        "human_genes_in_gene_info": len(genes),
        "counts": counts,
        "outputs": {p.name: {"sha256": sha256_file(p), "size_bytes": p.stat().st_size}
                    for p in (out_table, out_genes)},
        "versions": {"python": sys.version.split()[0], "pandas": pd.__version__,
                     "pyarrow": pa.__version__, "numpy": np.__version__},
    }
    (out_dir / "filter_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
