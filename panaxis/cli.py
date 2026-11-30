"""Command-line TSV input, coordinate publication, and HOG lookup."""

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from . import __version__
from .coordinates import GeneLocus, _build_axis
from .report import write_report


def _open_text(path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open(encoding="utf-8-sig", newline="")


def _table(handle, required):
    reader = csv.DictReader(handle, delimiter="\t")
    header = reader.fieldnames or []
    if not required <= set(header) or len(header) != len(set(header)):
        raise ValueError(f"{handle.name}: expected unique headers including {', '.join(sorted(required))}.")
    return reader


def _read_gene_loci(path):
    fields = {"accession", "gene", "hog", "chromosome", "position"}
    with _open_text(path) as handle:
        reader = _table(handle, fields)
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: wrong number of columns.")
            chromosome = row["chromosome"].strip()
            chromosome = None if chromosome in {"", "."} else chromosome
            value = row["position"].strip()
            try:
                position = None if value in {"", "."} else int(value)
            except ValueError as error:
                raise ValueError(f"{path}:{reader.line_num}: invalid position {value!r}.") from error
            if (chromosome is not None and position is None) or (position is not None and position < 1):
                raise ValueError(f"{path}:{reader.line_num}: expected a positive position for a mapped locus.")
            yield GeneLocus(
                row["accession"].strip(), row["gene"].strip(), row["hog"].strip(),
                chromosome, position,
            )


def _write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "supporting_accessions": json.dumps(
                row["supporting_accessions"], ensure_ascii=False,
            )})


def _build(args):
    destination = args.output_dir
    if destination.exists():
        raise FileExistsError(f"Output directory already exists: {destination}")
    inventory = None
    if args.hog_inventory is not None:
        with _open_text(args.hog_inventory) as handle:
            inventory = {line.strip() for line in handle if line.strip()}
    coordinates, candidates, summary, accession_paths = _build_axis(
        _read_gene_loci(args.genes), hog_inventory=inventory, chromosome_order=args.chromosome_order,
        min_local_support=args.min_local_support, keep_paths=not args.no_report,
    )
    summary["panaxis_version"] = __version__
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent, prefix=".panaxis-") as folder:
        staging = Path(folder) / "output"
        staging.mkdir()
        _write_table(staging / "coordinates.tsv", coordinates)
        _write_table(staging / "candidates.tsv", candidates)
        (staging / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        if not args.no_report:
            write_report(staging, coordinates, candidates, summary, accession_paths)
        if destination.exists():
            raise FileExistsError(f"Output directory already exists: {destination}")
        staging.rename(destination)
    print(f"{summary['n_hogs']:,} HOGs, {summary['n_placed']:,} placed on "
          f"{len(summary['chromosomes'])} chromosomes: {destination}")
    if not args.no_report:
        print(f"Report: {destination / 'report.html'}")


def _locate(args):
    requested = set(args.hogs)
    matches = {}
    with _open_text(args.coordinates) as handle:
        reader = _table(handle, {"hog", "chromosome", "rank"})
        for row in reader:
            if row["hog"] in requested:
                if row["hog"] in matches:
                    raise ValueError(f"Coordinate table has more than one row for {row['hog']!r}.")
                matches[row["hog"]] = row
        missing = requested - matches.keys()
        if missing:
            raise ValueError(f"HOGs absent from the coordinate table: {', '.join(sorted(missing))}")
        writer = csv.DictWriter(sys.stdout, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(matches[hog] for hog in args.hogs)


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="panaxis",
        description="A reference-independent gene-level coordinate system for population-scale pangenomics.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="Build chromosome axes from a gene-locus table.")
    build.add_argument("--genes", type=Path, required=True, help="Input gene-locus TSV or TSV.GZ.")
    build.add_argument("--output-dir", type=Path, required=True, help="New directory for results.")
    build.add_argument("--hog-inventory", type=Path, help="Optional full inventory with one HOG per line.")
    build.add_argument("--chromosome-order", nargs="+", help="Ordered chromosome labels. Defaults to lexical order.")
    build.add_argument("--min-local-support", type=int, default=2, metavar="N",
                       help="Minimum distinct accessions for a local order edge (default: 2).")
    build.add_argument("--no-report", action="store_true", help="Write coordinate tables without figures or HTML.")
    build.set_defaults(run=_build)
    locate = commands.add_parser("locate", help="Look up one or more HOGs in the primary coordinate table.")
    locate.add_argument("coordinates", type=Path, help="Primary coordinate table, TSV or TSV.GZ.")
    locate.add_argument("hogs", nargs="+", metavar="HOG")
    locate.set_defaults(run=_locate)
    args = parser.parse_args(argv)
    try:
        args.run(args)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(2, f"panaxis: {error}\n")
    return 0
