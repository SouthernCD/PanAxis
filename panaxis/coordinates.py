"""Build population-wide HOG coordinates from harmonized original gene loci."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import chain

from .consensus import assemble_consensus, infer_chromosome_order


@dataclass(frozen=True)
class GeneLocus:
    """One original gene occurrence. Chromosome and position may be unknown."""

    accession: str
    gene: str
    hog: str
    chromosome: str | None
    position: int | None


def build_coordinates(loci, *, hog_inventory=None, chromosome_order=None, min_local_support=2):
    """Build one gene-order axis per homologous chromosome.

    Parameters
    ----------
    loci : iterable of GeneLocus
        Original gene occurrences, including all HOG copies on unplaced
        scaffolds. Chromosome names and positional directions are harmonized
        before calling. Gene identifiers must be unique within an accession.
    hog_inventory : iterable of str or None
        Optional complete HOG inventory. It must cover every observed HOG.
        Inventory-only HOGs are retained with missing coordinates.
    chromosome_order : iterable of str or None
        Display and tie-break order for the observed chromosomes. The default
        is lexical order.
    min_local_support : int
        Minimum number of distinct accessions for a local precedence edge.

    Returns
    -------
    coordinates, candidates, summary : tuple
        Lists of records with one primary row per HOG and all candidate rows,
        respectively, and a dictionary of run parameters and counts. The
        1-based primary rank counts HOGs with coordinates on each axis.
        Unplaced HOGs have missing chromosome and rank.
    """
    coordinates, candidates, summary, _ = _build_axis(
        loci, hog_inventory=hog_inventory, chromosome_order=chromosome_order,
        min_local_support=min_local_support,
    )
    return coordinates, candidates, summary


def _build_axis(loci, *, hog_inventory=None, chromosome_order=None, min_local_support=2, keep_paths=False):
    """Build coordinates and optionally retain accession paths for the report."""
    if min_local_support < 1:
        raise ValueError("min_local_support must be positive.")
    copies = defaultdict(Counter)
    grouped = defaultdict(lambda: defaultdict(list))
    seen_genes = set()
    observed_hogs = set()
    for locus in loci:
        if not locus.accession or not locus.gene or not locus.hog:
            raise ValueError("Accession, gene, and HOG identifiers must be nonempty.")
        gene_id = (locus.accession, locus.gene)
        if gene_id in seen_genes:
            raise ValueError(f"Duplicate gene {locus.gene!r} in accession {locus.accession!r}.")
        seen_genes.add(gene_id)
        copies[locus.accession][locus.hog] += 1
        observed_hogs.add(locus.hog)
        if locus.chromosome is not None:
            if not locus.chromosome or locus.position is None or locus.position < 1:
                raise ValueError(f"Gene {locus.gene!r} needs a chromosome and positive position.")
            grouped[locus.chromosome][locus.accession].append((locus.position, locus.gene, locus.hog))
    if not grouped:
        raise ValueError("At least one gene on a harmonized chromosome is required.")
    inventory = set(hog_inventory) if hog_inventory is not None else observed_hogs
    missing = observed_hogs - inventory
    if missing:
        raise ValueError(f"HOG inventory omits {len(missing)} observed HOGs (e.g. {min(missing)!r}).")
    chromosomes = list(chromosome_order) if chromosome_order is not None else sorted(grouped)
    if len(chromosomes) != len(grouped) or set(chromosomes) != set(grouped):
        raise ValueError("Chromosome order must list each observed chromosome exactly once.")

    accessions = sorted(copies)
    stages = []
    accession_paths = {acc: {} for acc in accessions} if keep_paths else {}
    for chromosome in chromosomes:
        loci_by_accession = grouped.pop(chromosome)
        paths = {
            acc: [hog for _, _, hog in sorted(loci_by_accession.get(acc, ()))]
            for acc in accessions
        }
        if keep_paths:
            for acc, path in paths.items():
                accession_paths[acc][chromosome] = path
        # The backbone uses genome-wide copy counts, including unplaced loci.
        anchors = set.intersection(*(
            {hog for hog in paths[acc] if copies[acc][hog] == 1} for acc in accessions
        ))
        stages.append(infer_chromosome_order(
            chromosome, paths, core_anchors=anchors, min_local_support=min_local_support,
        ))

    coordinates, candidates = assemble_consensus(stages, inventory)
    for row in chain(coordinates, candidates):
        if row["position"] is None:
            row["chromosome_hint"] = row["chromosome"] if row["n_chromosome_support"] else None
            row["chromosome"] = None
            if "rank" in row:
                row["rank"] = None
        else:
            row["chromosome_hint"] = None
    placed = Counter(row["chromosome"] for row in coordinates if row["chromosome"] is not None)
    summary = {
        "accessions": accessions,
        "min_local_support": min_local_support,
        "n_genes": len(seen_genes),
        "n_hogs": len(coordinates),
        "n_placed": sum(placed.values()),
        "n_unplaced": len(coordinates) - sum(placed.values()),
        "chromosomes": [
            {
                "chromosome": result.chromosome,
                "n_core_anchors": len(result.backbone),
                "n_placed": placed[result.chromosome],
                "n_local_conflicts_removed": sum(map(len, result.local_removed_edges.values())),
            }
            for result in stages
        ],
    }
    return coordinates, candidates, summary, accession_paths
