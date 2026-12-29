"""Rebuild Figures 1–6 and Tables S1–S4 from the saved results or a fresh run."""

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
args = argparse.ArgumentParser(description=__doc__)
args.add_argument("--fresh", action="store_true", help="Use the completed reruns in output/")
fresh = args.parse_args().fresh
src = root / ("output" if fresh else "analysis/results")
dest = root / "output"
dest.mkdir(exist_ok=True)
required = ["paired.csv", "power_summary.csv", "type1error_summary.csv", "target_counts.csv",
            "cox_pvalues.csv", "HGSOC_Cox_results.csv", "HGSOC_pvalues.csv",
            "qq_quantiles.csv" if fresh else "original_QQplot.png"]
missing = [name for name in required if not (src / name).is_file()]
if missing:
    sys.exit(f"Missing files in {src}: {', '.join(missing)}. See analysis/README.md.")
r = shutil.which("Rscript")
if not r:
    sys.exit("Install R and put Rscript on your PATH.")
for script in ("summarize", "draw"):
    out = dest / "figures" if script == "draw" else dest
    subprocess.run([sys.executable, f"analysis/plots/{script}.py", "--results", src,
                    "--out", out], cwd=root, check=True)
subprocess.run([r, "--vanilla", "analysis/tables.R", src], cwd=root, check=True)
if not fresh:
    for name in ["section4.txt", *(f"Table_S{i}.csv" for i in range(1, 5))]:
        if (src / name).read_text(encoding="utf-8") != (dest / name).read_text(encoding="utf-8"):
            sys.exit(f"Check {name} against the saved results.")
    print("All four tables and the Section 4 summary match the saved results.")
