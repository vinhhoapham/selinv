"""Put freshly computed tables into docs/PERFORMANCE.md, between <!-- table: NAME --> markers.

python3 bench/scaling/build_page.py     (needs Rscript with ggplot2, and bench/results/full*.csv)
"""
import re, subprocess

out = "bench/results/full-tables.md"
subprocess.run(["Rscript", "bench/scaling/report.R", "bench/results/full.csv", out, "docs/figures"], check=True)
tables = {}
for part in re.split(r"\n#### ", open(out).read())[1:]:
    name, body = part.split("\n", 1)
    tables[name.strip()] = body.strip()
page = open("docs/PERFORMANCE.md").read()
used = set()
def fill(m):
    used.add(m.group(1))
    return f"<!-- table: {m.group(1)} -->\n\n{tables[m.group(1)]}\n\n<!-- end -->"
page = re.sub(r"<!-- table: (.+?) -->.*?<!-- end -->", fill, page, flags=re.S)
open("docs/PERFORMANCE.md", "w").write(page)
print("filled:", ", ".join(sorted(used)), "| unused:", ", ".join(sorted(set(tables) - used)) or "none")
