#!/usr/bin/env python3
"""Build results/reports/index.html, the entry page for every HTML report.

Copies the MultiQC report and each sample's Cell Ranger web summary and CellBender report into
results/reports/ and writes an index with relative links, so the folder can be
downloaded on its own and opened from index.html. Pages that do not exist yet
are listed as not available. Safe to rerun at any stage.

Standard library only, so it runs with the system python3 after Cell Ranger
and before any analysis environment is set up.

    python3 report_index.py --ids WT MUT --results ../results
"""

import argparse
import csv
import html
import os
import shutil

REPORTS = "reports"
# Cell Ranger metrics shown on the index, from outs/metrics_summary.csv.
CR_METRICS = [
    "Estimated Number of Cells",
    "Mean Reads per Cell",
    "Median Genes per Cell",
    "Median UMI Counts per Cell",
    "Fraction Reads in Cells",
    "Sequencing Saturation",
    "Reads Mapped Confidently to Transcriptome",
]
CSS = (
    "body{font-family:-apple-system,Helvetica,Arial,sans-serif;max-width:1000px;margin:2em auto;padding:0 16px;color:#222}"
    "table{border-collapse:collapse;font-size:0.9em;margin:1em 0}td,th{border:1px solid #ccc;padding:4px 8px;text-align:right}"
    "th{background:#f3f3f3}td:first-child,th:first-child{text-align:left}img{max-width:100%}"
    "figure{margin:2em 0}figcaption{font-size:0.9em;color:#444;margin-top:0.5em}"
    "nav{font-size:0.9em;padding:0.5em 0;border-bottom:1px solid #ddd}nav a{margin-right:1em}.na{color:#999;margin-right:1em}"
    "td.links{text-align:left}"
)


def write_atomic(path, text):
    tmp = "{}.tmp.{}".format(path, os.getpid())
    with open(tmp, "w") as fh:
        fh.write(text)
    os.replace(tmp, path)


def html_page(title, sections):
    return ("<!doctype html><html><head><meta charset='utf-8'><title>{t}</title><style>{c}</style></head>"
            "<body><h1>{t}</h1>{b}</body></html>").format(t=html.escape(title), c=CSS, b="".join(sections))


def report_sources(sid, results):
    """Pages copied into results/reports/ for one sample, as {file name: (label, source path)}."""
    return {
        "{}_cellranger_web_summary.html".format(sid): ("Cell Ranger web summary", os.path.join(results, sid, "outs", "web_summary.html")),
        "{}_cellbender_report.html".format(sid): ("CellBender report", os.path.join(results, "cellbender", sid, "{}_cellbender_report.html".format(sid))),
    }


def sample_pages(sid, results):
    """Every page for one sample, in display order, as {file name: label}."""
    pages = {k: v[0] for k, v in report_sources(sid, results).items()}
    pages["{}_cellbender_diagnostics.html".format(sid)] = "CellBender diagnostics"
    return pages


def global_sources(results):
    """Pages covering every sample, copied into results/reports/, as {file name: (label, source path)}."""
    return {
        "multiqc_report.html": ("MultiQC report of FastQC on raw reads", os.path.join(results, "multiqc", "multiqc_report.html")),
    }


def copy_if_newer(src, dst):
    if os.path.exists(src) and (not os.path.exists(dst) or os.path.getmtime(src) > os.path.getmtime(dst)):
        shutil.copy2(src, dst)


def collect_reports(sid, results):
    """Copy a sample's Cell Ranger and CellBender HTML into results/reports/ when the source is newer."""
    rdir = os.path.join(results, REPORTS)
    os.makedirs(rdir, exist_ok=True)
    for name, (_, src) in report_sources(sid, results).items():
        copy_if_newer(src, os.path.join(rdir, name))


def link(results, name, label):
    if os.path.exists(os.path.join(results, REPORTS, name)):
        return "<a href='{}'>{}</a>".format(html.escape(name), label)
    return "<span class='na'>{} (not available)</span>".format(label)


def sample_links(sid, results, skip=None):
    """Links to one sample's pages, skipping `skip` (the page they are placed on)."""
    return [link(results, n, l) for n, l in sample_pages(sid, results).items() if n != skip]


def nav(sid, results, skip):
    return "<nav><a href='index.html'>Index</a>{}</nav>".format("".join(sample_links(sid, results, skip)))


def read_cr_metrics(sid, results):
    p = os.path.join(results, sid, "outs", "metrics_summary.csv")
    if not os.path.exists(p):
        return None
    with open(p, newline="") as fh:
        rows = list(csv.DictReader(fh))
    return rows[0] if rows else None


def build_index(ids, results):
    for sid in ids:
        collect_reports(sid, results)
    rdir = os.path.join(results, REPORTS)
    for name, (_, src) in global_sources(results).items():
        copy_if_newer(src, os.path.join(rdir, name))
    pages = list(sample_pages(ids[0], results).values()) if ids else []
    head = "".join("<th>{}</th>".format(html.escape(p)) for p in pages)
    rows = "".join(
        "<tr><td>{}</td>{}</tr>".format(html.escape(s), "".join("<td class='links'>{}</td>".format(l) for l in sample_links(s, results)))
        for s in ids)
    sections = [
        "<p>All pages linked here sit in this folder, so the folder can be copied elsewhere and opened from this page. "
        "Pages not yet produced are listed as not available.</p>",
        "<h2>Per-sample reports</h2>",
        "<table><tr><th>Sample</th>{}</tr>{}</table>".format(head, rows),
        "<h2>Across samples</h2>",
        "<ul>{}</ul>".format("".join("<li>{}</li>".format(link(results, n, l)) for n, l in
                                     [(n, v[0]) for n, v in global_sources(results).items()]
                                     + [("cellbender_summary.html", "CellBender summary across samples")])),
    ]
    metrics = {s: read_cr_metrics(s, results) for s in ids}
    have = [s for s in ids if metrics[s]]
    if have:
        head = "".join("<th>{}</th>".format(html.escape(s)) for s in have)
        body = "".join(
            "<tr><td>{}</td>{}</tr>".format(html.escape(m), "".join("<td>{}</td>".format(html.escape(metrics[s].get(m, ""))) for s in have))
            for m in CR_METRICS)
        sections += ["<h2>Cell Ranger metrics</h2>",
                     "<p>Key values from each sample's <code>outs/metrics_summary.csv</code>. The web summaries above give the full set.</p>",
                     "<table><tr><th>Metric</th>{}</tr>{}</table>".format(head, body)]
    out = os.path.join(rdir, "index.html")
    write_atomic(out, html_page("DR_GRCz11.111_regeneration: QC reports", sections))
    print("[index] {} sample(s) written to {}".format(len(ids), out))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ids", nargs="+", required=True)
    ap.add_argument("--results", default="../results")
    args = ap.parse_args()
    build_index(args.ids, args.results)


if __name__ == "__main__":
    main()
