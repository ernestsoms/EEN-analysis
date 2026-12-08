"""Parse the printed summary and significance tables in simulation_log.txt
into tidy CSV files.

The full per-replication CSVs written by een_simulation.R live on the
authors' machine; this parser recovers the summary statistics and paired
tests exactly as they were printed at the end of the final run
(code_version 218255-94308a), so that every number quoted in the
manuscript can be traced to a file.

Usage:  python3 parse_simulation_log.py simulation_log.txt out_dir
"""
import re
import sys
import csv
import os

METHODS = ["Adaptive LASSO", "EEN-D1", "EEN-D2", "EN-D2", "Elastic Net",
           "Fused LASSO", "LASSO", "Smooth-LASSO", "Sparse Fused LASSO",
           "Trend Filtering"]


def to_val(tok):
    if tok == "NA":
        return ""
    if tok in ("TRUE", "FALSE"):
        return tok
    return float(tok)


def parse_frame(lines, kind):
    """Parse a wrapped print(data.frame) block into a list of dict rows."""
    rows = {}
    cols_order = []
    i = 0
    while i < len(lines):
        header = lines[i].split()
        if not header:
            i += 1
            continue
        cols_order += header
        i += 1
        while i < len(lines) and re.match(r"^\s*\d+\s", lines[i]):
            ln = lines[i]
            m = re.match(r"^\s*(\d+)\s+(.*)$", ln)
            idx, rest = int(m.group(1)), m.group(2)
            vals = []
            if header[0] == "Method":
                name = next(mm for mm in sorted(METHODS, key=len, reverse=True)
                            if rest.startswith(mm))
                vals.append(name)
                rest = rest[len(name):]
                toks = rest.split()
                vals += [to_val(t) for t in toks]
            elif header[0] == "Metric":
                toks = rest.split()
                metric = toks[0]
                j = toks.index("vs")
                comp = " ".join(toks[1:j + 2])
                vals = [metric, comp] + [to_val(t) for t in toks[j + 2:]]
            elif header == ["Scenario"]:
                vals = [rest.strip()]
            else:
                vals = [to_val(t) for t in rest.split()]
            assert len(vals) == len(header), (header, ln)
            rows.setdefault(idx, {}).update(dict(zip(header, vals)))
            i += 1
    return [rows[k] for k in sorted(rows)], cols_order


def main(log_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    text = open(log_path, encoding="utf-8").read().splitlines()
    # start of each printed table
    marks = [(k, ln) for k, ln in enumerate(text)
             if re.match(r"^\S+ (summary|significance):$", ln)]
    all_sum, all_sig = [], []
    for n, (k, ln) in enumerate(marks):
        label, kind = ln[:-1].split(" ")
        end = marks[n + 1][0] if n + 1 < len(marks) else len(text)
        block = []
        for b in text[k + 1:end]:
            if b.startswith(("Sensitivity", "Saved:", "====", "Scenario:",
                             "  checkpoint", "  chunk", "Simulation complete",
                             "There were", "> ", "Warning")):
                break
            block.append(b)
        rows, cols = parse_frame(block, kind)
        for r in rows:
            r["Config"] = label
        (all_sum if kind == "summary" else all_sig).extend(rows)
        print(f"{label:28s} {kind:13s} rows={len(rows)}")
    for name, rows in (("parsed_summary.csv", all_sum),
                       ("parsed_significance.csv", all_sig)):
        cols = []
        for r in rows:
            for c in r:
                if c not in cols:
                    cols.append(c)
        with open(os.path.join(out_dir, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
