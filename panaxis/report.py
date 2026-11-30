"""Generate an offline SVG and HTML report from a PanAxis build."""

import csv
from collections import Counter, defaultdict
from html import escape
from pathlib import Path
from statistics import median

from .consensus import compare_consensus_collinearity, find_collinear_blocks


FORWARD = "#226d91"
REVERSE = "#bb4c3b"
FAINT = "#c5cdd4"
WINDOW_SIZE = 100
MIN_HIGHLIGHT_ANCHORS = 10
MAX_HIGHLIGHT_COMPACTNESS = 0.2


def _highlight(block):
    return len(block.pairs) >= MIN_HIGHLIGHT_ANCHORS and block.pvalue <= MAX_HIGHLIGHT_COMPACTNESS


def _svg(path, width, height, title, elements):
    content = "\n".join(elements)
    path.write_text(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'role="img" aria-label="{escape(title)}">\n'
        '<style>text{font-family:Arial,sans-serif;fill:#20313d}</style>\n'
        f'<title>{escape(title)}</title>\n'
        f'<rect width="{width}" height="{height}" fill="white"/>\n{content}\n</svg>\n',
        encoding="utf-8",
    )


def _text(x, y, label, *, size=12, anchor="start", transform=""):
    rotation = f' transform="{transform}"' if transform else ""
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '
            f'text-anchor="{anchor}"{rotation}>{escape(str(label))}</text>')


def _line(x1, y1, x2, y2, color, width=1):
    return (f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{color}" stroke-width="{width}"/>')


def _rect(x, y, width, height, fill):
    return (f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height:.2f}" '
            f'fill="{fill}"/>')


def _bands(sizes, start, width, gap=0):
    """Partition a display interval into bands weighted by chromosome size."""
    weights = {name: max(0, count) for name, count in sizes.items()}
    total = sum(weights.values()) or len(weights)
    if not any(weights.values()):
        weights = dict.fromkeys(weights, 1)
    scale = max(0, width - gap * (len(weights) - 1)) / total
    bands = {}
    for name, value in weights.items():
        span = value * scale
        bands[name] = (start, span)
        start += span + gap
    return bands


def _plot_rank(band, size, rank):
    start, span = band
    return start + span * (rank - 0.5) / size


def _short_label(name, limit=18):
    return name if len(name) <= limit else name[:limit - 1] + "…"


def _dotplot(path, accession, blocks, consensus_sizes, accession_sizes):
    side, start = 520, 67
    bx = _bands(consensus_sizes, start, side)
    by = _bands(accession_sizes, start, side)
    elements = [_rect(start, start, side, side, "#f8fafc")]
    for bands, horizontal in ((bx, False), (by, True)):
        for chrom, (offset, span) in bands.items():
            if span == 0:
                continue
            middle = offset + span / 2
            if horizontal:
                elements.append(_line(start, offset, start + side, offset, "#d3dbe1", 0.75))
                if span >= 22:
                    elements.append(_text(start + side + 7, middle + 4, _short_label(chrom, 12), size=10))
            else:
                elements.append(_line(offset, start, offset, start + side, "#d3dbe1", 0.75))
                if span >= 22:
                    elements.append(_text(middle, start + side + 16, _short_label(chrom, 12),
                                          size=10, anchor="middle"))
    for chr1, chr2, block in sorted(blocks, key=lambda entry: _highlight(entry[2])):
        rank_x1, rank_y1 = block.pairs[0]
        rank_x2, rank_y2 = block.pairs[-1]
        x1, x2 = (_plot_rank(bx[chr1], consensus_sizes[chr1], rank) for rank in (rank_x1, rank_x2))
        y1, y2 = (_plot_rank(by[chr2], accession_sizes[chr2], rank) for rank in (rank_y1, rank_y2))
        strong = _highlight(block)
        color = (REVERSE if block.strand == "-" else FORWARD) if strong else FAINT
        label = f"{chr1} × {chr2} · {block.strand} · {len(block.pairs)} anchors"
        elements.append(f'<g><title>{escape(label)}</title>{_line(x1,y1,x2,y2,color,1.7 if strong else 1)}</g>')
    elements.append(f'<rect x="{start}" y="{start}" width="{side}" height="{side}" fill="none" stroke="#9eabb5"/>')
    if not blocks:
        elements.append(_text(start + side / 2, start + side / 2, "No collinear blocks", anchor="middle"))
    elements.extend([
        _text(start + side / 2, 36, _short_label(accession, 55), size=19, anchor="middle"),
        _text(start + side / 2, 628, "Consensus HOG rank", size=14, anchor="middle"),
        _text(24, start + side / 2, "Accession gene rank", size=14, anchor="middle",
              transform=f"rotate(-90 24 {start + side / 2})"),
    ])
    _svg(path, 720, 650, f"Whole-genome collinearity with {accession}", elements)


def _track_color(value, maximum, dark):
    weight = min(value / maximum, 1)
    return "#" + "".join(f"{round(244 + weight * (color-244)):02x}" for color in dark)


def _evidence_tracks(path, coordinates, candidates, chromosomes):
    alternatives = Counter(row["hog"] for row in candidates if row["position"] is not None)
    windows = defaultdict(list)
    for row in coordinates:
        if row["rank"] is not None:
            windows[row["chromosome"], (row["rank"] - 1) // WINDOW_SIZE].append(row)
    evidence = []
    for (chrom, _), rows in windows.items():
        evidence.append((
            chrom, rows[0]["rank"], rows[-1]["rank"], len(rows),
            sum(row["core_anchor"] for row in rows) / len(rows),
            median(row["score"] for row in rows),
            sum(alternatives[row["hog"]] > 1 for row in rows) / len(rows),
        ))
    with path.with_suffix(".tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("chromosome", "first_rank", "last_rank", "n_hogs",
                         "core_anchor_fraction", "median_score", "alternative_location_fraction"))
        writer.writerows(evidence)
    row_y = {chrom: 52 + index * 26 for index, chrom in enumerate(chromosomes)}
    max_rank = max((row[2] for row in evidence), default=1)
    width = 300
    elements = [_text(5, y + 11, _short_label(chrom, 12), size=11) for chrom, y in row_y.items()]
    for panel, (title, maximum, dark, values) in enumerate([
        ("Core anchors", 1, (17, 119, 100), "0–100%"),
        ("Median position score", 100, (30, 89, 141), "0–100"),
        ("HOGs with alternative positions", 0.5, (174, 79, 38), "0–50%"),
    ]):
        x = 85 + panel * 330
        scale = width / max_rank
        elements.append(_text(x, 29, title, size=15))
        for chrom, start, end, n, *stats in evidence:
            val = stats[panel]
            fill = _track_color(val, maximum, dark)
            label = f"{chrom} ranks {start}–{end} ({n} HOGs): {val:.2f}" if panel == 1 else (
                f"{chrom} ranks {start}–{end} ({n} HOGs): {val:.1%}"
            )
            elements.append(f'<g><title>{escape(label)}</title>'
                            f'{_rect(x + (start-1)*scale,row_y[chrom],n*scale,15,fill)}</g>')
        axis_y = 52 + len(chromosomes) * 26
        elements.extend([_line(x, axis_y, x + width, axis_y, "#9eabb5"),
                         _text(x, axis_y + 17, "1", size=10),
                         _text(x + width, axis_y + 17, f"{max_rank:,}", size=10, anchor="end")])
        for i in range(20):
            elements.append(_rect(x+i*6, axis_y+31, 6, 9, _track_color(i*maximum/19, maximum, dark)))
        elements.append(_text(x+127, axis_y+40, values, size=10))
    if not evidence:
        elements.append(_text(590, 80, "No HOGs with coordinates", anchor="middle"))
    _svg(path, 1070, 52 + len(chromosomes)*26 + 53, "Chromosome evidence tracks", elements)


def _single_copy_ranks(paths):
    counts = Counter(hog for path in paths.values() for hog in path)
    return {
        chrom: {hog: index for index, hog in enumerate(path, 1) if counts[hog] == 1}
        for chrom, path in paths.items()
    }


def _cohort_plot(path, chromosomes, coordinates, accessions, accession_paths):
    """Draw collinear ribbons between consecutive input rows on shared bands."""
    consensus_sizes = dict.fromkeys(chromosomes, 0)
    reference_ranks = {chrom: {} for chrom in chromosomes}
    for row in coordinates:
        if row["rank"] is not None:
            chrom = row["chromosome"]
            consensus_sizes[chrom] += 1
            reference_ranks[chrom][row["hog"]] = row["rank"]
    sizes = [consensus_sizes] + [
        {chrom: len(accession_paths[acc][chrom]) for chrom in chromosomes} for acc in accessions
    ]
    # The bands are shared across rows, with each row's gene ranks rescaled.
    weights = {chrom: consensus_sizes[chrom] or max(row[chrom] for row in sizes) for chrom in chromosomes}
    bands = _bands(weights, 185, 985, gap=6)
    labels = ["Consensus", *accessions]
    row_step, row_start, bar_height = 26, 47, 6
    elements, bars = [], []
    for chrom, (x, span) in bands.items():
        if span > 30:
            elements.append(_text(x+span/2, 26, _short_label(chrom, 12), size=11, anchor="middle"))
    for index, name in enumerate(labels):
        y = row_start + index*row_step
        bars.append(f'<g><title>{escape(name)}</title>{_text(6,y+4,_short_label(name,26),size=11)}</g>')
        for chrom, (x, span) in bands.items():
            fill = ("#405a6b" if index == 0 else "#9babb6") if sizes[index][chrom] else "#eef1f3"
            bars.append(_rect(x, y-bar_height/2, span, bar_height, fill))
    ribbons = []
    previous = reference_ranks
    for index, acc in enumerate(accessions):
        current = _single_copy_ranks(accession_paths[acc])
        top = row_start + index*row_step + bar_height/2
        bottom = top + row_step-bar_height
        mid = (top + bottom)/2
        for chrom in chromosomes:
            before, after = previous[chrom], current[chrom]
            shared = [(rank, after[hog]) for hog, rank in before.items() if hog in after]
            for block in find_collinear_blocks(shared):
                x_start, y_start = block.pairs[0]
                x_end, y_end = block.pairs[-1]
                a, b = (_plot_rank(bands[chrom], sizes[index][chrom], r) for r in (x_start,x_end))
                c, d = (_plot_rank(bands[chrom], sizes[index+1][chrom], r) for r in (y_start,y_end))
                reverse = block.strand == "-"
                fill = REVERSE if reverse else FORWARD
                label = f"{labels[index]} × {acc} · {chrom} · {block.strand} · {len(block.pairs)} anchors"
                shape = (f"M {a:.2f} {top:.2f} C {a:.2f} {mid:.2f} {c:.2f} {mid:.2f} {c:.2f} {bottom:.2f} "
                         f"L {d:.2f} {bottom:.2f} C {d:.2f} {mid:.2f} {b:.2f} {mid:.2f} {b:.2f} {top:.2f} Z")
                opacity = 0.85 if reverse else 0.25
                ribbons.append((reverse, f'<path d="{shape}" fill="{fill}" stroke="{fill}" '
                                f'stroke-width=".45" opacity="{opacity}"><title>{escape(label)}</title></path>'))
        previous = current
    elements.extend(svg for _, svg in sorted(ribbons, key=lambda row: row[0]))
    elements.extend(bars)
    _svg(path, 1185, row_start+len(labels)*row_step, "Consensus and accession collinearity ribbons", elements)


def _report_html(summary, accession_stats, tables):
    cards = []
    index = []
    for accession, slug, total, reverse in accession_stats:
        label = escape(accession)
        index.append(f'<li><a href="#{slug}">{label}</a></li>')
        cards.append(f"""
        <article id="{slug}">
          <h3>{label}</h3>
          <p class="muted">{total:,} blocks · {reverse:,} highlighted reverse blocks</p>
          <a href="figures/{slug}.svg" aria-label="Open the {label} dotplot">
            <img src="figures/{slug}.svg" loading="lazy" width="720" height="650"
                 alt="Consensus versus {label} whole-genome dotplot">
          </a>
        </article>""")
    downloads = " · ".join(f'<a href="{path}">{label}</a>' for path, label in tables)
    return f"""<!doctype html>
<html lang="en">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>PanAxis report</title>
<style>
  :root {{ color: #20313d; background: #f4f7f9; font: 16px/1.5 system-ui, sans-serif; }}
  body {{ margin: 0 auto; max-width: 1180px; padding: 24px clamp(12px, 4vw, 42px) 50px; }}
  h1, h2, h3 {{ line-height: 1.2; margin: 0 0 .45rem; overflow-wrap: anywhere; }}
  h1 {{ font-size: clamp(32px, 5vw, 52px); }}
  h2 {{ font-size: 24px; }}
  p {{ margin: .4rem 0 .8rem; }}
  a {{ color: #185b7d; }}
  header, section {{ margin-bottom: 20px; }}
  section {{ background: white; border: 1px solid #dbe3e9; border-radius: 12px; padding: 18px; }}
  .muted {{ font-size: .91rem; color: #465b69; }}
  img {{ display: block; width: 100%; height: auto; }}
  .wide {{ overflow-x: auto; }}
  .wide img {{ min-width: 755px; }}
  .cards {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 325px), 1fr)); gap: 14px; }}
  article {{ border: 1px solid #dbe3e9; border-radius: 9px; padding: 12px; scroll-margin-top: 12px; }}
  ul {{ display: flex; flex-wrap: wrap; gap: 6px 14px; padding: 0; list-style: none; }}
  .key {{ display: inline-block; width: .85em; height: .25em; vertical-align: middle; }}
</style>
<header>
  <h1>PanAxis report</h1>
  <p>{len(accession_stats):,} accessions · {len(summary["chromosomes"]):,} chromosomes ·
     {summary["n_placed"]:,} placed HOGs · {summary["n_unplaced"]:,} unplaced HOGs</p>
  <p class="muted">{downloads}</p>
</header>
<main>
  <section aria-labelledby="evidence">
    <h2 id="evidence">Chromosome evidence</h2>
    <p>Core anchor fraction, median position score, and alternative location fraction in
       {WINDOW_SIZE}-HOG windows. Horizontal distance is measured in consensus HOG ranks.</p>
    <div class="wide"><a href="figures/chromosome_evidence.svg">
      <img src="figures/chromosome_evidence.svg" alt="Three chromosome evidence tracks">
    </a></div>
  </section>
  <section aria-labelledby="cohort">
    <h2 id="cohort">Cohort collinearity</h2>
    <p>The consensus is the top row. Ribbons link collinear blocks between adjacent rows
       on each homologous chromosome using shared HOGs with one copy on the
       displayed chromosomes in each row. Gene order is rescaled within each band.</p>
    <p class="muted"><span class="key" style="background:{FORWARD}"></span> Forward
       · <span class="key" style="background:{REVERSE}"></span> Reverse</p>
    <div class="wide"><a href="figures/cohort_collinearity.svg">
      <img src="figures/cohort_collinearity.svg" alt="Consensus-first stacked cohort collinearity">
    </a></div>
  </section>
  <section aria-labelledby="dotplots">
    <h2 id="dotplots">Accession comparisons</h2>
    <p>Every input accession is compared with the same consensus using original gene
       ranks. All chromosome pairs are considered. These accessions contributed to
       construction of the axis.</p>
    <p class="muted"><span class="key" style="background:{FORWARD}"></span> Forward
       · <span class="key" style="background:{REVERSE}"></span> Reverse
       · <span class="key" style="background:{FAINT}"></span> Other reported blocks.
       Highlights require at least {MIN_HIGHLIGHT_ANCHORS} anchors and a block compactness
       statistic of at most {MAX_HIGHLIGHT_COMPACTNESS}.</p>
    <nav aria-label="Jump to an accession"><ul>{"".join(index)}</ul></nav>
    <div class="cards">{"".join(cards)}</div>
  </section>
</main>
</html>
"""


def write_report(output_dir, coordinates, candidates, summary, accession_paths):
    """Write the static report, per-accession SVGs, and plotted data tables."""
    output_dir = Path(output_dir)
    figures = output_dir / "figures"
    figures.mkdir()
    chromosomes = [row["chromosome"] for row in summary["chromosomes"]]
    accessions = summary["accessions"]
    x_sizes = {row["chromosome"]: row["n_placed"] for row in summary["chromosomes"]}
    _evidence_tracks(figures / "chromosome_evidence.svg", coordinates, candidates, chromosomes)
    _cohort_plot(figures / "cohort_collinearity.svg", chromosomes, coordinates, accessions, accession_paths)
    accession_stats = []
    with (output_dir / "collinearity.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow((
            "accession", "consensus_chromosome", "accession_chromosome", "consensus_start_rank",
            "consensus_end_rank", "accession_first_rank", "accession_last_rank", "orientation",
            "n_anchors", "compactness", "score", "highlighted",
        ))
        for index, accession in enumerate(accessions, 1):
            slug = f"accession-{index:03d}"
            paths = accession_paths[accession]
            y_sizes = {chrom: len(paths[chrom]) for chrom in chromosomes}
            matches = compare_consensus_collinearity(coordinates, paths)
            blocks = [(a, b, block) for (a, b), found in matches.items() for block in found]
            n_reverse = 0
            for chrom1, chrom2, block in blocks:
                x1, y1 = block.pairs[0]
                x2, y2 = block.pairs[-1]
                highlight = _highlight(block)
                n_reverse += block.strand == "-" and highlight
                writer.writerow((accession, chrom1, chrom2, x1, x2, y1, y2, block.strand,
                                 len(block.pairs), block.pvalue, block.score, highlight))
            _dotplot(figures / f"{slug}.svg", accession, blocks, x_sizes, y_sizes)
            accession_stats.append((accession, slug, len(blocks), n_reverse))
    tables = []
    for stem, label in (("coordinates", "Coordinates"), ("candidates", "Candidate positions")):
        filename = f"{stem}.tsv"
        if not (output_dir / filename).is_file():
            filename += ".gz"
        tables.append((filename, label))
    tables.extend([
        ("summary.json", "Run summary"), ("collinearity.tsv", "Collinearity blocks"),
        ("figures/chromosome_evidence.tsv", "Evidence windows"),
    ])
    (output_dir / "report.html").write_text(_report_html(summary, accession_stats, tables), encoding="utf-8")
