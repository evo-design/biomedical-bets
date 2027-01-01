"""Merge the per-step number files into numbers.json (every number quoted on the page is traceable here)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
num = {
    "lookup": json.load(open(RES / "numbers_01.json")),
    "coloc": json.load(open(RES / "numbers_02.json")),
    "mr": json.load(open(RES / "numbers_03.json")),
    "gtex": json.load(open(RES / "numbers_04.json")),
}
with open(HERE / "numbers.json", "w") as f:
    json.dump(num, f, indent=1, sort_keys=True)
    f.write("\n")
print("wrote numbers.json")
