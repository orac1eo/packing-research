import json
from pathlib import Path

p = Path("/tmp/r17c_in").read_text().splitlines()
s = json.loads(Path("experiments/runs/r16a_box/proof.json").read_text())
from r16_box import WALL, triples

for i, (ids, w) in enumerate(triples(s["normals"])):
    if {WALL[t] for t in ids} == {2, 5, 11}:
        old = p[45 + i].split()
        old[1] = "-1"
        p[45 + i] = " ".join(old)
for i in range(15, 45):
    row = p[i].split()
    if row[2] == "8" and row[6] == "9":
        row[5] = "0"
    p[i] = " ".join(row)
print("\n".join(p[15:]))
