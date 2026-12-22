"""Generate printable scaling charts and a standalone numerical explorer."""

import csv
import json
import math
from pathlib import Path
from sweep import CASES

ROOT = Path(__file__).parent
LABELS = [
    "ATAC flags",
    "ATAC fragments",
    "RNA MAPQ",
    "RNA junctions",
    "ONT HP1",
    "ONT yield",
]
HOSTS = {"local": "Core i7-13700K", "xeon": "Xeon E5-2690 v4 × 2"}
READERS = {
    "views": "BlazeSeq views",
    "batches": "BlazeSeq batches",
    "hts": "HTSlib",
    "noodles": "noodles",
}
STYLES = [
    ("#0063a5", ""),
    ("#a34100", "7 3"),
    ("#10724f", "2 3"),
    ("#7847a1", "10 3 2 3"),
]


def chart(host, rows, readers=READERS):
    data = {
        (r["workflow"], int(r["cores"]), r["reader"]): float(r["records_s"]) / 1e6
        for r in rows
    }
    cores = sorted({n for m, n, k in data})
    subtitle = "Physical cores    ·    Median of three passes"
    if host == "xeon":
        subtitle += "    ·    Shaded region uses both sockets"
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="610" viewBox="0 0 1080 610" font-family="DejaVu Sans, sans-serif" fill="#192933">',
        '<rect width="100%" height="100%" fill="white"/>',
    ]

    def label(x, y, t, size=13, align="start", weight=400):
        parts.append(
            f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{align}" font-size="{size}" font-weight="{weight}">{t}</text>'
        )

    def line(x1, y1, x2, y2, c="#ccd4da", dash="", width=1):
        parts.append(
            f'<path d="M{x1:.1f} {y1:.1f}L{x2:.1f} {y2:.1f}" stroke="{c}" stroke-dasharray="{dash or "none"}" stroke-width="{width}"/>'
        )

    label(22, 31, HOSTS[host] + "   /   Million records per second", 21, weight=700)
    label(22, 55, subtitle)
    for i, name in enumerate(readers.values()):
        x = 24 + i * 254
        line(x, 82, x + 38, 82, *STYLES[i], 3)
        label(x + 48, 87, name, 15)
    for index, (m, title) in enumerate(zip(CASES, LABELS)):
        left = 55 + 354 * (index % 3)
        base = 296 + 242 * (index // 3)
        label(left, base - 164, title, 16, weight=700)
        top = max(v for (mode, n, k), v in data.items() if mode == m)
        unit = 10 ** math.floor(math.log10(top / 4))
        step = math.ceil(top / 4 / unit) * unit

        def px(n):
            return left + 280 * (n - cores[0]) / (cores[-1] - cores[0])

        def py(v):
            return base - 142 * v / (4 * step)

        if host == "xeon":
            parts.append(
                f'<rect x="{px(14):.1f}" y="{base-142}" width="{px(28)-px(14):.1f}" height="142" fill="#edf1f5"/>'
            )
        for tick in range(5):
            y = py(tick * step)
            line(left, y, left + 280, y)
            label(left - 8, y + 4, f"{tick*step:g}", 12, "end")
        for n in cores:
            label(px(n), base + 20, n, 13, "middle")
        for i, k in enumerate(readers):
            color, dash = STYLES[i]
            last = None
            for n in cores:
                v = data[m, n, k]
                x, y = px(n), py(v)
                if last:
                    line(*last, x, y, color, dash, 2.4)
                parts.append(
                    f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="{color}"><title>{title} · {readers[k]} · {n} cores · {v:.4f} M/s</title></circle>'
                )
                last = x, y
    label(540, 592, "Physical cores available to the whole process", 15, "middle")
    parts.append("</svg>")
    return "\n".join(parts)


def main():
    rows = {}
    charts = []
    for host in HOSTS:
        with (ROOT / f"{host}.medians.csv").open() as f:
            rows[host] = list(csv.DictReader(f))
        svg = chart(host, rows[host])
        (ROOT / f"{host}.svg").write_text(svg + "\n")
        charts.append(svg)
    html = """<!doctype html><meta charset="utf-8"><title>BAM scaling</title>
<style>body{max-width:1080px;margin:1rem auto;font:16px system-ui;color:#192933}
svg{max-width:100%;height:auto}select{font:inherit;margin:0 1em .5em 0}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-bottom:1px solid #ccd4da;padding:.4em}</style>
<label>Host <select id="host"><option value="local">Core i7</option><option value="xeon">Xeon</option></select></label>
<section>CHARTS</section>
<label>Workflow <select id="mode"></select></label>
<label>Table metric <select id="metric">
<option value="seconds">Wall seconds</option><option value="records_s">Records/s</option>
<option value="cpu_seconds">CPU seconds</option><option value="busy">Busy cores</option>
<option value="speedup_4">Speedup vs own 4 cores</option>
<option value="peak_kib">Peak KiB</option><option value="ipc">IPC</option>
<option value="ins_record">Instructions/record</option></select></label>
<table><thead><tr><th>Cores</th><th>Views</th><th>Batches</th><th>HTSlib</th><th>noodles</th></tr></thead><tbody></tbody></table>
<p>Hardware counters were unavailable on the Xeon. Hover over points for throughput.</p>
<script>
const data=DATA,hostBox=document.querySelector('#host'),modeBox=document.querySelector('#mode'),metricBox=document.querySelector('#metric');
for(const m of new Set(data.local.map(r=>r.workflow)))modeBox.add(new Option(m,m))
function render(){
 document.querySelectorAll('svg').forEach((s,i)=>s.style.display=i===hostBox.selectedIndex?'block':'none')
 const rows=data[hostBox.value].filter(r=>r.workflow===modeBox.value),body=document.querySelector('tbody')
 body.replaceChildren()
 for(const n of new Set(rows.map(r=>r.cores))){
  const tr=body.insertRow()
  tr.insertCell().textContent=n
  for(const k of ['views','batches','hts','noodles']){
   const v=rows.find(r=>r.cores===n&&r.reader===k)[metricBox.value]
   tr.insertCell().textContent=v?Number(v).toLocaleString('en-US',{maximumFractionDigits:4}):'—'
  }
 }
}
document.addEventListener('change',render)
render()
</script>"""
    (ROOT / "scaling.html").write_text(
        html.replace("CHARTS", "".join(charts)).replace(
            "DATA", json.dumps(rows, separators=(",", ":"))
        )
    )


if __name__ == "__main__":
    main()
