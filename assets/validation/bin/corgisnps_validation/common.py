"""File I/O, CSV writing and formatting helpers."""

import csv
import gzip
import importlib.util
import logging
from typing import Dict, Iterable, List, Optional, Set, TextIO, Tuple

LOG = logging.getLogger("corgisnps_validation")


def is_gzip(path: str) -> bool:
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def open_text(path: str) -> TextIO:
    if is_gzip(path):
        return gzip.open(path, "rt", newline="")
    return open(path, "r", newline="")


def read_table(path: str) -> List[Dict[str, str]]:
    """Read a CSV or TSV (delimiter detected from the header line; plain or gzipped)."""
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            raise ValueError("{} is empty".format(path))
        delimiter = "\t" if first.count("\t") > first.count(",") else ","
        handle.seek(0)
        rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items() if k is not None}
                for row in csv.DictReader(handle, delimiter=delimiter)]
    LOG.info("Read %d rows from %s", len(rows), path)
    return rows


def require_columns(rows: List[Dict[str, str]], columns: Iterable[str], path: str) -> None:
    missing = [c for c in columns if rows and c not in rows[0]]
    if missing:
        raise SystemExit("{} is missing required column(s): {}".format(path, ", ".join(missing)))


def peek_header_and_first_chrom(path: str) -> Tuple[List[str], Optional[str]]:
    with open_text(path) as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        if header is None:
            raise ValueError("{} is empty".format(path))
        first = next(reader, None)
    chrom = first[header.index("CHROM")].strip() if first is not None and "CHROM" in header else None
    return header, chrom


def read_fasta_contigs(path: str) -> List[str]:
    with open_text(path) as handle:
        contigs = [line[1:].strip().split()[0] for line in handle if line.startswith(">")]
    if not contigs:
        raise SystemExit("No FASTA records found in {}".format(path))
    return contigs


def vcf_sample_names(path: str) -> List[str]:
    """Sample names from a VCF's #CHROM line."""
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return [s.strip() for s in line.rstrip("\r\n").split("\t")[9:]]
            if not line.startswith("#"):
                break
    raise ValueError("No #CHROM header line in {}".format(path))


def load_module(path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise SystemExit("Cannot import {}".format(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)  # type: ignore[union-attr]
    return module


def fmt_bool(value: Optional[bool]) -> str:
    return "NA" if value is None else ("TRUE" if value else "FALSE")


def fmt_set(values: Optional[Set[str]]) -> str:
    if values is None:
        return "NA"
    return ";".join(sorted(values)) if values else "none"


def write_rows(path: str, rows: List[Dict], fieldnames: Optional[List[str]] = None) -> None:
    """Write dict rows; columns are `fieldnames` then any other keys in order of first appearance."""
    fields = list(fieldnames or [])
    for row in rows:
        fields.extend(k for k in row if k not in fields)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or ["sample"], restval="NA")
        writer.writeheader()
        writer.writerows(rows)
    LOG.info("Wrote %s (%d rows)", path, len(rows))
