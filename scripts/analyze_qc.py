"""Parse FastQC zips, compare samples, plot, and write an HTML report."""
import argparse, base64, html, io, zipfile
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

def parse(path):
    with zipfile.ZipFile(path) as z:
        name = next(n for n in z.namelist() if n.endswith("fastqc_data.txt"))
        text = z.read(name).decode()
    mods, cur = {}, None
    for line in text.splitlines():
        if line.startswith(">>END_MODULE"): cur = None
        elif line.startswith(">>"):
            title, status = line[2:].split("\t")
            cur = mods[title] = {"status": status, "head": [], "rows": [], "extra": {}}
        elif cur is not None:
            if line.startswith("#"):
                parts = line[1:].split("\t")
                if parts[0] == "Total Deduplicated Percentage": cur["extra"]["dedup"] = float(parts[1])
                else: cur["head"] = parts
            else: cur["rows"].append(line.split("\t"))
    return mods

def table(m, title):
    mod = m.get(title, {"rows": []})
    return pd.DataFrame(mod["rows"], columns=mod["head"]) if mod["rows"] else None

def start(label):  # FastQC bins positions, e.g. "50-54"
    return int(str(label).split("-")[0])

def metrics(m):
    basic = dict(r[:2] for r in m["Basic Statistics"]["rows"])
    q = table(m, "Per base sequence quality")
    sq = table(m, "Per sequence quality scores").astype(float)
    ad = table(m, "Adapter Content")
    total = sq["Count"].sum()
    return {"Reads": int(basic["Total Sequences"]), "GC %": float(basic["%GC"]),
            "Mean Q": (sq["Quality"]*sq["Count"]).sum()/total,
            "Reads with mean Q>=30 %": 100*sq.loc[sq["Quality"] >= 30, "Count"].sum()/total,
            "Lowest median Q": q["Median"].astype(float).min(),
            "Max adapter %": ad.drop(columns="Position").astype(float).max().max() if ad is not None else 0.0,
            "Duplication %": 100-m["Sequence Duplication Levels"]["extra"]["dedup"]}

def assess(r, gc_ref):
    """Project thresholds (editable); they are not universal standards."""
    out = []
    if r["Lowest median Q"] < 25:
        out.append(("Quality falls at some positions (median Q < 25).", "Quality-trim (e.g. fastp --cut_tail)."))
    if r["Max adapter %"] > 5:
        out.append(("Adapter read-through above 5%.", "Trim adapters (fastp or cutadapt)."))
    if r["Duplication %"] > 30:
        out.append(("Duplication above 30%.", "Check input amount and PCR cycles. Judge by assay: high duplication is expected in RNA-seq and amplicon data."))
    if abs(r["GC %"]-gc_ref) > 4:
        out.append((f"GC is {r['GC %']-gc_ref:+.0f} points from the batch median.", "Screen for contamination (FastQ Screen or Kraken2)."))
    return out

def uri(fig):
    b = io.BytesIO(); fig.savefig(b, format="png", dpi=130, bbox_inches="tight")
    return "data:image/png;base64," + base64.b64encode(b.getvalue()).decode()

def save(fig, out, name):
    fig.savefig(out/f"{name}.png", dpi=130, bbox_inches="tight")
    u = uri(fig); plt.close(fig); return u

def lines(mods, title, xcol, ycol, ylabel, out, name, ref=None):
    fig, ax = plt.subplots(figsize=(9, 4))
    styles = ["-", "--", "-.", ":", "-", "--"]
    for i, (s, m) in enumerate(mods.items()):
        t = table(m, title)
        if t is None: continue
        y = t.drop(columns=xcol).astype(float).max(axis=1) if ycol is None else t[ycol].astype(float)
        ax.plot([start(v) if xcol == "Position" or xcol == "Base" else float(v) for v in t[xcol]], y,
                label=s, ls=styles[i % len(styles)])
    if ref: ax.axhline(ref, color="grey", lw=.8)
    ax.set(title=title, xlabel=xcol, ylabel=ylabel); ax.legend(fontsize=8)
    return save(fig, out, name)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fastqc_dir"); ap.add_argument("-o", "--out", default="results")
    ap.add_argument("--note", default="", help="text shown at the top of the report")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(exist_ok=True, parents=True)
    zips = sorted(Path(a.fastqc_dir).glob("*_fastqc.zip"))
    if not zips: raise SystemExit("No *_fastqc.zip files found.")
    mods = {z.name.removesuffix("_fastqc.zip"): parse(z) for z in zips}
    df = pd.DataFrame({s: metrics(m) for s, m in mods.items()}).T.astype({"Reads": int})
    df.index.name = "Sample"
    df.round(2).to_csv(out/"sample_metrics.csv")
    flags = pd.DataFrame({s: {k: v["status"] for k, v in m.items() if k != "Basic Statistics"}
                          for s, m in mods.items()}).T
    flags.to_csv(out/"fastqc_flags.csv")

    figs = [lines(mods, "Per base sequence quality", "Base", "Mean", "Mean Phred score", out, "quality", 30),
            lines(mods, "Adapter Content", "Position", None, "% reads with adapter", out, "adapter", 5),
            lines(mods, "Per sequence GC content", "GC Content", "Count", "Reads", out, "gc")]
    cols = ["Reads with mean Q>=30 %", "Max adapter %", "Duplication %", "GC %"]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), sharex=True)
    for ax, c in zip(axes.flat, cols):
        ax.bar(df.index, df[c]); ax.set_title(c); ax.tick_params(axis="x", rotation=45)
    fig.tight_layout(); figs.append(save(fig, out, "comparison"))
    code = flags.apply(lambda c: c.map({"pass": 0, "warn": 1, "fail": 2})).astype(float)
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.imshow(code, cmap=matplotlib.colors.ListedColormap(["#8fd19e", "#ffd966", "#f28b82"]), vmin=0, vmax=2, aspect="auto")
    ax.set_xticks(range(len(code.columns)), code.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(code)), code.index)
    for i in range(len(code)):
        for j in range(len(code.columns)):
            ax.text(j, i, flags.iat[i, j][0].upper(), ha="center", va="center", fontsize=8)
    ax.set_title("FastQC module status (P pass, W warn, F fail)")
    figs.append(save(fig, out, "status"))

    gc_ref = df["GC %"].median()
    found = {s: assess(r, gc_ref) for s, r in df.iterrows()}
    summary = "".join(
        f"<tr><td>{html.escape(s)}</td><td>{'Review' if f else 'No issue flagged'}</td>"
        f"<td>{'<br>'.join(x for x,_ in f) or '—'}</td><td>{'<br>'.join(y for _,y in f) or 'Proceed to alignment.'}</td></tr>"
        for s, f in found.items())
    n = sum(bool(f) for f in found.values())
    style = "body{font:15px/1.5 sans-serif;max-width:960px;margin:auto;padding:20px}table{border-collapse:collapse;font-size:13px;width:100%}td,th{border:1px solid #bbb;padding:5px}img{max-width:100%}div{overflow-x:auto}"
    captions = ["Higher is better; the grey line marks Q30.", "Rising curves mean inserts shorter than the read length.",
                "A second peak or shoulder can indicate a foreign source.", "Side-by-side sample comparison.",
                "FastQC flags are prompts to investigate, not verdicts."]
    body = "".join(f"<p><img src='{u}' alt='{c}'><br>{c}</p>" for u, c in zip(figs, captions))
    (out/"qc_report.html").write_text(f"""<!doctype html><meta charset='utf-8'><meta name='viewport' content='width=device-width'>
<title>NGS quality assessment</title><style>{style}</style><h1>NGS quality assessment report</h1>
<p><b>{html.escape(a.note)}</b></p>
<h2>Summary</h2><p>{len(df)} samples assessed; {n} need review.</p>
<div><table><tr><th>Sample</th><th>Verdict</th><th>Findings</th><th>Action</th></tr>{summary}</table></div>
<h2>Metrics</h2><div>{df.round(1).to_html()}</div>
<h2>Figures</h2>{body}
<h2>Methods and limits</h2><p>Metrics come from FastQC output. Review thresholds: lowest median Q &lt; 25; adapter &gt; 5%;
duplication &gt; 30%; GC more than 4 points from the batch median. Adjust them for the assay and organism.
Duplication is FastQC's estimate. These checks do not measure mapping rate or coverage. Rerun FastQC after any trimming.</p>""", encoding="utf-8")
    print(df.round(1).to_string()); print({s: [x for x,_ in f] for s, f in found.items()})

if __name__ == "__main__":
    main()
