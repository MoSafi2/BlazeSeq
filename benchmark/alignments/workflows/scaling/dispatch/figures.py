"""Generate small multiples and a self-contained sortable metrics table."""

import json
from analyze import rows, root, key

hosts = ["i7", "xeon"]
files = [("flags", "ATAC flags"), ("mapq", "RNA MAPQ"), ("hp1", "ONT HP1")]
names = {
    "previous": "Previous B",
    "B1": "B1",
    "B4": "B4",
    "W1": "W1",
    "W4": "W4",
    "W8": "W8",
    "P1": "P1",
    "P4": "P4",
    "P128": "P128",
    "P128L": "P128L",
    "hts": "HTSlib",
    "noodles": "noodles",
}


def chart(data):
    lookup = {(host, *key(r)): float(r["wall"]) for host in hosts for r in data[host]}
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="1010" viewBox="0 0 1160 1010" font-family="DejaVu Sans,sans-serif" fill="#192933">',
        '<rect width="100%" height="100%" fill="white"/>',
    ]

    def text(x, y, label, size=13, bold=400, anchor="start"):
        svg.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{bold}">{label}</text>'
        )

    text(18, 30, "Sequential BAM    /    Throughput relative to previous B", 22, 700)
    text(
        18,
        55,
        "Higher is faster. Values above 1 outperform the original producer. Each panel uses the same scale.",
    )
    upper = (
        max(
            1.6,
            max(
                lookup[h, m, n, "previous"] / lookup[h, m, n, k]
                for h, n in [("i7", 8), ("xeon", 8), ("xeon", 12), ("xeon", 28)]
                for m, _ in files
                for k in names
            ),
        )
        * 1.05
    )
    for i, (h, n) in enumerate([("i7", 8), ("xeon", 8), ("xeon", 12), ("xeon", 28)]):
        base = 118 + i * 225
        text(
            18,
            base - 25,
            ("Core i7" if h == "i7" else "Xeon") + f"    /    {n} cores",
            15,
            700,
        )
        for j, (m, title) in enumerate(files):
            x = 133 + j * 345
            text(x + 145, base - 25, title, 15, 700, "middle")
            for val in [0, 0.5, 1, 1.5, 2, 2.5, 3]:
                if val > upper:
                    continue
                xx = x + val * 274 / upper
                color = "#627180" if val == 1 else "#d3dce2"
                svg.append(
                    f'<path d="M{xx:.1f} {base-14}v182" stroke="{color}" stroke-width="1"/>'
                )
                text(round(xx), base + 183, f"{val:g}", 11, 400, "middle")
            for idx, (k, label) in enumerate(names.items()):
                y = base + idx * 15
                if not j:
                    text(115, y, label, 12, 400, "end")
                ratio = lookup[h, m, n, "previous"] / lookup[h, m, n, k]
                color = (
                    "#738291"
                    if k == "previous"
                    else "#0063a5"
                    if k[0] in "BW"
                    else "#147553"
                    if k[0] == "P"
                    else "#a34100"
                )
                width = ratio * 274 / upper
                svg.append(
                    f'<rect x="{x}" y="{y-10}" width="{width:.1f}" height="10" fill="{color}"><title>{label} · {lookup[h,m,n,k]:.3f} s</title></rect>'
                )
                text(round(x + width + 4), y, f"{ratio:.2f}", 11)
    text(
        18,
        998,
        "Blue   producer retires       Green   caller retires       Orange   peer libraries with the same core mask       Gray   previous B",
        12,
    )
    svg.append("</svg>")
    (root / "dispatch.svg").write_text("\n".join(svg) + "\n")


def main():
    data = {h: rows(root / (h + ".medians.csv")) for h in hosts}
    chart(data)
    html = """<!doctype html><meta charset="utf-8"><title>BGZF dispatch comparison</title>
<style>body{max-width:1180px;margin:1.2rem auto;font:15px system-ui;color:#192933}select{font:inherit;margin:0 1.2em .5em 0}table{border-collapse:collapse;font-variant-numeric:tabular-nums;width:100%}td,th{text-align:right;border-bottom:1px solid #ccd4da;padding:.38em}td:first-child,th:first-child{text-align:left}button{color:#164d78;background:none;border:none;cursor:pointer;font:inherit;font-weight:bold}caption{text-align:left;margin:1rem 0}h1{font-size:1.45rem}</style>
<h1>Sequential BAM dispatch</h1>
<label>Host and physical cores <select id="host"><option value="i7 8">Core i7 · 8</option><option value="xeon 8">Xeon · 8</option><option value="xeon 12">Xeon · 12</option><option value="xeon 28">Xeon · 28</option></select></label>
<label>Workflow <select id="mode"></select></label>
<table><caption>Click a heading to sort. Timings are medians. Higher speedup is better.</caption><thead><tr></tr></thead><tbody></tbody></table>
<p>B and W use producer-side retirement. W has more slots. P retires on the caller. P128L has additional capacity for compressed-byte groups. Matched peers use two fewer inflaters. Dashes mark unavailable counters.</p>
<p>Elapsed time covers the complete file. First-record latency uses separate processes. Speedup divides previous B time by each median. Spread is the full range divided by the minimum time.</p>
<script>
const data=DATA,hostBox=document.querySelector('#host'),modeBox=document.querySelector('#mode')
for(const m of new Set(data.i7.map(r=>r.workflow)))modeBox.add(new Option(m,m))
const fields={plan:"Path",wall:"Wall s",cpu:"CPU s",M_records_s:"M/s",speedup_previous:"Speedup",busy:"Busy cores",first_ms:"First ms",peak_kib:"Peak MiB",waits:"Waits",empty:"Empty",groups:"Groups",spread:"Spread %"}
let sortBy='wall',sign=1
for(const [k,v] of Object.entries(fields)){
 const b=document.createElement('button')
 b.textContent=v
 b.onclick=()=>{sign=sortBy===k?-sign:1;sortBy=k;render()}
 document.querySelector('thead tr').appendChild(document.createElement('th')).appendChild(b)
}
function render(){
 const [host,n]=hostBox.value.split(' '),body=document.querySelector('tbody')
 const rows=data[host].filter(r=>r.cores===n&&r.workflow===modeBox.value)
 rows.sort((a,b)=>{const x=a[sortBy],y=b[sortBy];if(!x||!y)return Number(!x)-Number(!y);return sign*(sortBy==='plan'?x.localeCompare(y):Number(x)-Number(y))})
 body.replaceChildren()
 for(const r of rows){
 const tr=body.insertRow()
 for(const k of Object.keys(fields)){
 const v=r[k],num=Number(v)*(k==='peak_kib'?1/1024:k==='spread'?100:1)
 tr.insertCell().textContent=k==='plan'?v:v===''?'—':num.toLocaleString('en-US',{maximumFractionDigits:3})
 }
 }
}
document.addEventListener('change',render)
render()
</script>"""
    (root / "dispatch.html").write_text(
        html.replace("DATA", json.dumps(data, separators=(",", ":")))
    )


if __name__ == "__main__":
    main()
