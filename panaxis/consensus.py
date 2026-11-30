"""Infer chromosome-wise consensus HOG orders from oriented accession paths."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from heapq import heapify, heappop, heappush
from math import floor
from statistics import median


@dataclass(frozen=True)
class Placement:
    """One candidate location relative to the chromosome's backbone."""

    hog: str
    position: float | None
    left_anchor: str | None = None
    right_anchor: str | None = None
    paired_accessions: tuple[str, ...] = ()
    wide_interval_accessions: tuple[str, ...] = ()
    one_sided_accessions: tuple[str, ...] = ()
    core_anchor: bool = False
    local_order_accessions: tuple[str, ...] = ()

    @property
    def evidence_weight(self):
        return (
            len(self.paired_accessions)
            + 0.5 * len(self.wide_interval_accessions)
            + 0.25 * len(self.one_sided_accessions)
        )


@dataclass
class ChromosomeConsensus:
    """Backbone, possible placements, and the edges removed to break cycles."""

    chromosome: str
    accessions: tuple[str, ...]
    backbone: tuple[str, ...]
    placements: list[Placement]
    removed_edges: dict[tuple[str, str], tuple[str, ...]]
    chromosome_support: dict[str, int] = field(default_factory=dict)
    local_removed_edges: dict[int, dict[tuple[str, str], tuple[str, ...]]] = field(default_factory=dict)


def _adjacency_support(paths):
    support = defaultdict(set)
    for acc, path in paths.items():
        counts = Counter(path)
        # Adjacent tandem copies collapse to one run. Dispersed copies remain
        # available for placement but cannot unambiguously anchor this path.
        unambiguous = [hog for hog in path if counts[hog] == 1]
        for edge in zip(unambiguous, unambiguous[1:]):
            support[edge].add(acc)
    return support


def _reaches(graph, start, target):
    stack = [start]
    seen = {start}
    while stack:
        node = stack.pop()
        if node == target:
            return True
        for neighbor in graph[node]:
            if neighbor not in seen:
                seen.add(neighbor)
                stack.append(neighbor)
    return False


def _remove_cycles(nodes, support):
    graph = {hog: {} for hog in sorted(nodes)}
    removed = {}
    # Keep the best-supported edges first. The reverse vote breaks ties in
    # support among edges with stronger and weaker directional agreement.
    edges = sorted(support, key=lambda edge: (
        -len(support[edge]), len(support.get(edge[::-1], ())), edge,
    ))
    for source, target in edges:
        if _reaches(graph, target, source):
            removed[source, target] = tuple(sorted(support[source, target]))
        else:
            graph[source][target] = len(support[source, target])
    return graph, removed


def _longest_backbone(graph, min_backbone_support):
    if not graph:
        return ()
    indegrees = dict.fromkeys(graph, 0)
    for neighbors in graph.values():
        for target in neighbors:
            indegrees[target] += 1

    ready = [hog for hog in graph if indegrees[hog] == 0]
    scores = dict.fromkeys(graph, (0, 0, 1))
    previous = {}
    while ready:
        node = ready.pop()
        shared, total, length = scores[node]
        for target, support in graph[node].items():
            score = (
                shared + (support if support >= min_backbone_support else 0),
                total + support,
                length + 1,
            )
            if score > scores[target]:
                scores[target] = score
                previous[target] = node
            indegrees[target] -= 1
            if indegrees[target] == 0:
                ready.append(target)

    node = max(scores, key=scores.get)
    path = [node]
    while node in previous:
        node = previous[node]
        path.append(node)
    return tuple(reversed(path))


def _path_locations(path, ranks):
    """Yield a position and the quarter votes supported by each occurrence."""
    counts = Counter(path)
    anchor_indices = [
        index for index, hog in enumerate(path) if hog in ranks and counts[hog] == 1
    ]
    next_anchor = iter(anchor_indices)
    right = next(next_anchor, len(path))
    left = -1
    for index, hog in enumerate(path):
        is_anchor = index == right
        if is_anchor:
            right = next(next_anchor, len(path))
        low = ranks[path[left]] if left >= 0 else None
        high = ranks[path[right]] if right < len(path) else None
        rank = ranks.get(hog)
        if low is not None and high is not None and low < high:
            projected = low + (high - low) * (index - left) / (right - left)
            if rank is not None and low < rank < high:
                votes = 4 if high - low == 2 else 2
                yield hog, float(rank), votes, True
            else:
                votes = 4 if high - low == 1 else 2
                yield hog, projected, votes, False
        elif low is not None and high is None:
            if rank == low + 1:
                yield hog, float(rank), 1, True
            else:
                yield hog, low + (index - left) / (len(path) - left), 1, False
        elif low is None and high is not None:
            if rank == high - 1:
                yield hog, float(rank), 1, True
            else:
                yield hog, high - 1 + (index + 1) / (right + 1), 1, False
        if is_anchor:
            left = index


def _order_within_gap(placements, observations, min_local_support):
    by_hog = {placement.hog: placement for placement in placements}
    paths = {
        acc: [hog for _, hog in sorted(entries)]
        for acc, entries in observations.items()
    }
    support = {
        edge: accessions for edge, accessions in _adjacency_support(paths).items()
        if len(accessions) >= min_local_support
    }
    if not support:
        return placements, {}
    graph, removed = _remove_cycles(by_hog, support)
    indegrees = dict.fromkeys(graph, 0)
    local_support = defaultdict(set)
    for node, neighbors in graph.items():
        for neighbor in neighbors:
            indegrees[neighbor] += 1
            local_support[node].update(support[node, neighbor])
            local_support[neighbor].update(support[node, neighbor])
    ready = [(by_hog[hog].position, hog) for hog, degree in indegrees.items() if degree == 0]
    heapify(ready)
    ordered = []
    gap = floor(placements[0].position)
    while ready:
        _, hog = heappop(ready)
        position = gap + (len(ordered) + 1) / (len(by_hog) + 1)
        ordered.append(replace(
            by_hog[hog], position=position,
            local_order_accessions=tuple(sorted(local_support[hog])),
        ))
        for neighbor in graph[hog]:
            indegrees[neighbor] -= 1
            if indegrees[neighbor] == 0:
                heappush(ready, (by_hog[neighbor].position, neighbor))
    return ordered, removed


def _candidate_placements(paths, backbone, *, min_local_support=None):
    ranks = {hog: index for index, hog in enumerate(backbone, start=1)}
    anchored = min_local_support is not None
    observations = defaultdict(lambda: defaultdict(list))
    for acc, path in paths.items():
        for hog, position, votes, on_backbone in _path_locations(path, ranks):
            if anchored and hog in ranks and not on_backbone:
                continue
            slot = int(position) if on_backbone else floor(position)
            observations[hog, slot, on_backbone][acc].append((votes, position))

    if anchored:
        for hog, rank in ranks.items():
            observations.setdefault((hog, rank, True), {})

    placements = []
    by_gap = defaultdict(list)
    local_paths = defaultdict(lambda: defaultdict(list))
    located_hogs = {hog for hog, _, _ in observations}
    for (hog, slot, on_backbone), by_accession in sorted(observations.items()):
        supporters = {4: [], 2: [], 1: []}
        positions = {4: [], 2: [], 1: []}
        for acc, entries in sorted(by_accession.items()):
            best_votes = max(votes for votes, _ in entries)
            supporters[best_votes].append(acc)
            estimates = [value for votes, value in entries if votes == best_votes]
            positions[best_votes].append(median(estimates))
            if anchored and not on_backbone and best_votes == 4 and len(set(estimates)) == 1:
                local_paths[slot][acc].append((estimates[0], hog))

        if on_backbone:
            position = float(slot)
            left_index, right_index = slot - 2, slot
        else:
            # Integer coordinates belong to backbone HOGs. Place insertions
            # strictly inside their projected gap, including exact projections.
            position = max(slot + 1e-6, median(positions[4] or positions[2] or positions[1]))
            left_index, right_index = slot - 1, slot
        left_anchor = backbone[left_index] if left_index >= 0 else None
        right_anchor = backbone[right_index] if right_index < len(backbone) else None
        placement = Placement(
            hog, position, left_anchor, right_anchor,
            tuple(supporters[4]), tuple(supporters[2]), tuple(supporters[1]),
            core_anchor=anchored and on_backbone,
            local_order_accessions=tuple(supporters[4]) if anchored and on_backbone else (),
        )
        if anchored and not on_backbone:
            by_gap[slot].append(placement)
        else:
            placements.append(placement)
    local_removed = {}
    for slot, entries in sorted(by_gap.items()):
        ordered, removed = _order_within_gap(entries, local_paths[slot], min_local_support)
        placements.extend(ordered)
        if removed:
            local_removed[slot] = removed
    # A disconnected HOG still has a display chromosome but lacks a location.
    observed_hogs = {hog for path in paths.values() for hog in path}
    placements.extend(Placement(hog, None) for hog in sorted(observed_hogs - located_hogs))
    return placements, local_removed


def infer_chromosome_order(
    chromosome, paths, min_backbone_support=2, *,
    core_anchors=None, min_local_support=2, method="anchored",
):
    """Infer one chromosome's order with a fixed core and local accession graphs.

    Workflow
    --------
    Rank common single-copy anchors by their median within-core rank. Keep
    their order fixed, project other occurrences into these intervals, and
    resolve local precedence conflicts within each interval.

    Parameters
    ----------
    chromosome : str
        Name of the homologous chromosome.
    paths : mapping of str to sequence of str
        One oriented HOG path per accession, sorted in chromosomal order from
        original annotations. Harmonize chromosome identities and directions
        upstream. Keep repeat occurrences in the input. An empty path is allowed.
    min_backbone_support : int
        Primary path support threshold when using method="adjacency".
    core_anchors : iterable of str or None
        Supply HOGs already verified to occur exactly once on this chromosome
        in each nonempty path. To exclude copies elsewhere in the genome,
        pass a genome-wide single-copy set for this chromosome. The default
        computes single-copy support from the supplied chromosome paths.
    min_local_support : int
        Distinct accessions required for an edge within an anchor interval.
        Only accession paths with both adjacent anchors vote on local order.
    method : {"anchored", "adjacency"}
        Use the fixed-anchor method or reproduce the previous whole-chromosome
        adjacency path as a comparison baseline.

    Returns
    -------
    ChromosomeConsensus
        Backbones, candidate placements, and rejected edges. In anchored mode
        a chromosome lacking shared anchors keeps only zero-score placeholders.
        No files are read or written.
    """
    if min(min_backbone_support, min_local_support) < 1:
        raise ValueError("Support thresholds must be positive.")
    if method not in {"anchored", "adjacency"}:
        raise ValueError("method must be 'anchored' or 'adjacency'.")
    chromosome_support = Counter(hog for path in paths.values() for hog in set(path))
    if method == "anchored":
        single_copy = [
            {hog for hog, count in Counter(path).items() if count == 1}
            for path in paths.values() if path
        ]
        shared = set.intersection(*single_copy) if single_copy else set()
        anchors = shared if core_anchors is None else set(core_anchors)
        if not anchors <= shared:
            raise ValueError(f"{chromosome}: core anchors must be single-copy in every nonempty path.")
        anchor_ranks = defaultdict(list)
        for path in paths.values():
            for rank, hog in enumerate(hog for hog in path if hog in anchors):
                anchor_ranks[hog].append(rank)
        backbone = tuple(sorted(anchors, key=lambda hog: (
            median(anchor_ranks[hog]), sum(anchor_ranks[hog]), hog,
        )))
        placements, local_removed = _candidate_placements(
            paths, backbone, min_local_support=min_local_support,
        )
        return ChromosomeConsensus(
            chromosome, tuple(sorted(paths)), backbone, placements, {}, dict(chromosome_support), local_removed,
        )

    paths = {
        acc: tuple(hog for index, hog in enumerate(path) if index == 0 or hog != path[index - 1])
        for acc, path in paths.items()
    }
    nodes = {hog for path in paths.values() for hog in path}
    graph, removed = _remove_cycles(nodes, _adjacency_support(paths))
    backbone = _longest_backbone(graph, min_backbone_support)
    placements, _ = _candidate_placements(paths, backbone)
    return ChromosomeConsensus(
        chromosome, tuple(sorted(paths)), backbone, placements, removed, dict(chromosome_support),
    )


def assemble_consensus(chromosome_results, all_hogs, fallback_chromosome=None):
    """Select one placement per HOG across independently inferred chromosomes.

    Parameters
    ----------
    chromosome_results : iterable of ChromosomeConsensus
        Results in the desired chromosome display order. Chromosome names must
        be unique. Use all accessions across which scores should be comparable.
    all_hogs : iterable of str
        Full HOG inventory. HOGs absent from the input paths are included.
    fallback_chromosome : str or None
        Display chromosome for HOGs absent from all paths. The first supplied
        chromosome is the default. These HOGs have no inferred position.

    Returns
    -------
    order, candidates : tuple of lists of dict
        The final unique HOG order and an audit table of candidate positions.
        Scores are on a 0–100 scale using the union of input accessions as the
        denominator. A tight pair of flanks contributes one vote. A pair
        spanning additional backbone HOGs contributes half a vote, and a
        single flank contributes a quarter vote. Each accession contributes
        at most once per candidate. Core anchors take precedence over projected
        candidates. Chromosome, interval, and local order support are recorded
        separately. Zero-score placeholders are retained in the final order.
    """
    results = list(chromosome_results)
    chromosomes = [result.chromosome for result in results]
    if not chromosomes or len(chromosomes) != len(set(chromosomes)):
        raise ValueError("Provide at least one result and unique chromosome names.")
    if fallback_chromosome is None:
        fallback_chromosome = chromosomes[0]
    chromosome_index = {chromosome: index for index, chromosome in enumerate(chromosomes)}
    if fallback_chromosome not in chromosome_index:
        raise ValueError("fallback_chromosome must be among the supplied chromosomes.")

    accessions = {acc for result in results for acc in result.accessions}
    chromosome_support = {result.chromosome: result.chromosome_support for result in results}
    by_hog = defaultdict(list)
    for result in results:
        for placement in result.placements:
            by_hog[placement.hog].append((result.chromosome, placement))
    for hog in set(all_hogs) - by_hog.keys():
        by_hog[hog].append((fallback_chromosome, Placement(hog, None)))

    order = []
    candidates = []
    for hog, locations in sorted(by_hog.items()):
        locations.sort(key=lambda entry: (
            not entry[1].core_anchor, -entry[1].evidence_weight, -len(entry[1].paired_accessions),
            entry[1].position is None, chromosome_index[entry[0]],
            float("inf") if entry[1].position is None else entry[1].position,
        ))
        for index, (chromosome, placement) in enumerate(locations):
            supporters = (
                *placement.paired_accessions, *placement.wide_interval_accessions,
                *placement.one_sided_accessions,
            )
            if placement.paired_accessions:
                evidence = "two_flanks"
            elif placement.wide_interval_accessions:
                evidence = "wide_interval"
            elif supporters:
                evidence = "one_flank"
            elif placement.core_anchor:
                evidence = "core_rank_only"
            else:
                evidence = "placeholder"
            row = {
                "hog": hog, "chromosome": chromosome, "position": placement.position,
                "left_anchor": placement.left_anchor, "right_anchor": placement.right_anchor,
                "score": 100 * placement.evidence_weight / max(1, len(accessions)),
                "n_support": len(supporters), "n_tight_flanks": len(placement.paired_accessions),
                "n_wide_interval": len(placement.wide_interval_accessions),
                "n_chromosome_support": chromosome_support[chromosome].get(hog, 0),
                "n_local_order_support": len(placement.local_order_accessions),
                "core_anchor": placement.core_anchor,
                "supporting_accessions": tuple(sorted(supporters)),
                "evidence": evidence, "selected": index == 0,
            }
            candidates.append(row)
            if index == 0:
                order.append(row.copy())

    order.sort(key=lambda row: (
        chromosome_index[row["chromosome"]], row["position"] is None,
        row["position"], row["hog"],
    ))
    ranks = Counter()
    for row in order:
        ranks[row["chromosome"]] += 1
        row["rank"] = ranks[row["chromosome"]]
    return order, candidates


@dataclass(frozen=True)
class CollinearityBlock:
    """Ordered rank pairs and collinear path statistics for one chromosome pair."""

    pairs: tuple[tuple[int, int], ...]
    strand: str
    pvalue: float
    score: float


def _score_collinear_paths(points, order, direction, max_gap, gap_penalty):
    """Propagate anchor-chain scores in one orientation and retain predecessor links."""
    x_order = [direction * points[index][0] for index in order]
    scores = [50.0] * len(points)
    parent = [-1] * len(points)
    used = set()
    for index in order:
        x, y = points[index]
        x *= direction
        start = bisect_right(x_order, x)
        stop = bisect_left(x_order, x + max_gap, lo=start)
        best_gap = max_gap
        previous_x = x
        for cursor in range(start, stop):
            other = order[cursor]
            next_x, next_y = points[other]
            next_x *= direction
            delta_y = next_y - y
            if not 0 < delta_y < max_gap:
                continue
            if delta_y > best_gap and next_x > previous_x:
                break
            gain = 50 + (next_x - x + delta_y) * gap_penalty
            score = scores[index] + gain
            if gain > 0 and score > scores[other]:
                scores[other] = score
                parent[other] = index
                used.update((index, other))
                best_gap = min(best_gap, delta_y)
                previous_x = next_x
    return scores, parent, used


def find_collinear_blocks(
    loc_pair_list, min_size=5, max_gap=25, max_pvalue=1.0, min_score=50,
    gap_penalty=-1, coverage_ratio=0.8,
):
    """Find forward and reverse collinear chains for one chromosome pair.

    Uses the rank-based chaining logic from yxcompgen's synteny_block.py: fixed
    anchor grading, bounded transitions with gap penalties, and path selection
    by score and remaining coverage. Equal scores use input anchor order.

    Parameters
    ----------
    loc_pair_list : iterable of pairs of int
        Query and subject gene ranks. Distinct copies may share a rank on one
        axis. Supply one chromosome pair at a time.
    min_size, max_gap, max_pvalue, min_score : number
        Reporting filters and the exclusive maximum allowed rank gap on either
        axis. Extraction requires at least five anchors, as in the source.
    gap_penalty : float
        Non-positive cost per rank step on either axis.
    coverage_ratio : float
        Fraction of a chain that must remain after previously reported chains
        in the same orientation have claimed anchors. The cutoff is exclusive.

    Returns
    -------
    list of CollinearityBlock
        Rank pairs in increasing query order, strand, block compactness statistic
        (pvalue), and chain score. No files are read or written.
    """
    points = sorted(((x, y) for x, y in loc_pair_list), key=lambda pair: pair[0])
    x_values = [pair[0] for pair in points]
    times = [1] * len(points)
    blocks = []
    ascending = range(len(points))
    descending = sorted(ascending, key=lambda index: (-points[index][0], points[index][1]))
    for direction, order in ((1, ascending), (-1, descending)):
        scores, parent, active = _score_collinear_paths(points, order, direction, max_gap, gap_penalty)
        endpoints = sorted(active, key=lambda index: (-scores[index], index))
        for end in endpoints:
            if end not in active:
                continue
            remaining = []
            length = 0
            node = end
            while node != -1:
                length += 1
                if node in active:
                    remaining.append(node)
                node = parent[node]
            if length < 5 or len(remaining) / length <= coverage_ratio:
                active.remove(end)
                continue

            active.difference_update(remaining)
            pairs = tuple(sorted(points[index] for index in remaining))
            x_min, x_max = pairs[0][0], pairs[-1][0]
            y_min, y_max = min(y for _, y in pairs), max(y for _, y in pairs)
            width, height = x_max - x_min + 1, y_max - y_min + 1
            box = [
                index for index in range(bisect_left(x_values, x_min), bisect_right(x_values, x_max))
                if y_min <= points[index][1] <= y_max
            ]
            count = len(remaining)
            score = scores[end]
            # Count previous uses of all candidate anchors in this box.
            multiplicity = sum(times[index] for index in box)
            for index in box:
                times[index] += 1
            pvalue = round(
                (1 - score / count / 50) * (multiplicity - count + 1) / len(box)
                * (width - count + 1) * (height - count + 1) / width / height, 4,
            )
            if count >= min_size and pvalue <= min(max_pvalue, 1) and score >= min_score:
                blocks.append(CollinearityBlock(pairs, "+" if direction == 1 else "-", pvalue, score))
    return blocks


def compare_consensus_collinearity(consensus_order, accession_paths, **block_options):
    """Compare the consensus with one accession using every original HOG copy.

    Parameters
    ----------
    consensus_order : iterable of dict
        Main table from assemble_consensus. Only HOGs with a positive score
        are eligible anchors. Their full display ranks remain the query axis.
    accession_paths : mapping of str to sequence of str
        Chromosome-to-HOG paths in original accession order. Each occurrence,
        including tandem copies, counts as one accession rank.
    **block_options
        Keyword arguments forwarded to find_collinear_blocks.

    Returns
    -------
    dict
        Nonempty block lists keyed by (consensus chromosome, accession
        chromosome). The two axes use 1-based ranks.
    """
    consensus_by_hog = {
        row["hog"]: (row["chromosome"], row["rank"])
        for row in consensus_order if row["score"] > 0
    }
    pairs = defaultdict(list)
    for chromosome, path in accession_paths.items():
        for rank, hog in enumerate(path, start=1):
            if hog in consensus_by_hog:
                consensus_chr, consensus_rank = consensus_by_hog[hog]
                pairs[consensus_chr, chromosome].append((consensus_rank, rank))

    result = {}
    for chromosomes, anchors in sorted(pairs.items()):
        blocks = find_collinear_blocks(anchors, **block_options)
        if blocks:
            result[chromosomes] = blocks
    return result


def plot_collinearity_dotplot(segments, consensus_sizes, accession_sizes, accession_name):
    """Draw chromosome grids and top/left span depth for called collinear blocks.

    Parameters
    ----------
    segments : iterable of dict
        Rows contain consensus_chr, accession_chr, xstart, xend, ystart, yend,
        and layer (foreground or background). Local rank spans are inclusive.
    consensus_sizes, accession_sizes : mapping of str to int
        Chromosome lengths in gene ranks, in the desired display order.
    accession_name : str
        Label for the vertical axis.

    Returns
    -------
    matplotlib.figure.Figure
        Blue shows retained blocks over the gray full block set. The margins
        overlay retained depth in coral on full depth in gray.
    """
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.collections import LineCollection
    from matplotlib.ticker import MaxNLocator

    x_chromosomes, y_chromosomes = list(consensus_sizes), list(accession_sizes)
    x_edges = np.r_[0, np.cumsum(list(consensus_sizes.values()))]
    y_edges = np.r_[0, np.cumsum(list(accession_sizes.values()))]
    x_offsets, y_offsets = dict(zip(x_chromosomes, x_edges)), dict(zip(y_chromosomes, y_edges))
    all_lines, retained_lines = [], []
    depths = np.zeros((2, x_edges[-1] + 1)), np.zeros((2, y_edges[-1] + 1))
    for segment in segments:
        x_offset = x_offsets[segment["consensus_chr"]]
        y_offset = y_offsets[segment["accession_chr"]]
        x1, x2 = x_offset + segment["xstart"], x_offset + segment["xend"]
        y1, y2 = y_offset + segment["ystart"], y_offset + segment["yend"]
        line = [(x1 - 0.5, y1 - 0.5), (x2 - 0.5, y2 - 0.5)]
        all_lines.append(line)
        retained = segment["layer"] == "foreground"
        if retained:
            retained_lines.append(line)
        for values, first, last in ((depths[0], x1, x2), (depths[1], y1, y2)):
            lo, hi = sorted((first, last))
            values[0, lo - 1] += 1
            values[0, hi] -= 1
            if retained:
                values[1, lo - 1] += 1
                values[1, hi] -= 1

    fig = plt.figure(figsize=(8, 8))
    grid = fig.add_gridspec(
        2, 2, width_ratios=(0.065, 1), height_ratios=(0.065, 1),
        left=0.072, right=0.884, bottom=0.092, top=0.955, wspace=0.025, hspace=0.025,
    )
    main = fig.add_subplot(grid[1, 1])
    top = fig.add_subplot(grid[0, 1], sharex=main)
    left = fig.add_subplot(grid[1, 0], sharey=main)
    for x in x_edges[1:-1]:
        main.axvline(x, color="#999999", linewidth=0.5, zorder=0)
    for y in y_edges[1:-1]:
        main.axhline(y, color="#999999", linewidth=0.5, zorder=0)
    main.add_collection(LineCollection(all_lines, colors="#AEAEAE", linewidths=1.1))
    main.add_collection(LineCollection(retained_lines, colors="#1F77B4", linewidths=1.35))
    main.set_xlim(0, x_edges[-1])
    main.set_ylim(y_edges[-1], 0)
    main.set_xticks((x_edges[1:] + x_edges[:-1]) / 2, x_chromosomes)
    main.set_yticks((y_edges[1:] + y_edges[:-1]) / 2, y_chromosomes)
    main.yaxis.tick_right()
    main.yaxis.set_label_position("right")
    main.tick_params(length=0, pad=5)
    main.set_xlabel("Sorghum consensus HOG order", labelpad=9, fontsize=15)
    main.set_ylabel(accession_name, labelpad=10, fontsize=15)

    for axis, changes, horizontal in ((top, depths[0], True), (left, depths[1], False)):
        full, retained = np.cumsum(changes, axis=1)[:, :-1]
        edges = np.arange(len(full) + 1)
        for depth, color in ((full, "#AEAEAE"), (retained, "#F8766D")):
            axis.stairs(depth, edges, fill=True, color=color, linewidth=0,
                        orientation="vertical" if horizontal else "horizontal")
        depth_limit = max(1, int(full.max()))
        if horizontal:
            axis.set_ylim(0, depth_limit * 1.04)
            axis.tick_params(axis="x", bottom=False, labelbottom=False)
            axis.yaxis.set_major_locator(MaxNLocator(3, integer=True, prune="upper"))
        else:
            axis.set_xlim(depth_limit * 1.04, 0)
            axis.tick_params(axis="y", left=False, labelleft=False)
            axis.xaxis.set_major_locator(MaxNLocator(3, integer=True, prune="upper"))
        axis.tick_params(length=2, pad=1, labelsize=8)
        axis.spines[["top", "right"]].set_visible(False)
    return fig
