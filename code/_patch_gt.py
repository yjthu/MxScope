import glob
import json

EXP = {
    "clean": {"composition": "REPORTABLE", "differential": "REPORTABLE"},
    "lowdepth": {"composition": "WITH_CAVEATS", "differential": "NOT_REPORTABLE"},
    "highneg": {"composition": "WITH_CAVEATS", "differential": "NOT_REPORTABLE"},
    "markerleak": {"composition": "WITH_CAVEATS", "differential": "NOT_REPORTABLE"},
    "segarea": {"composition": "WITH_CAVEATS", "differential": "NOT_REPORTABLE"},
}
for p in glob.glob("data/synthetic_modes/*/ground_truth.json"):
    d = json.load(open(p, encoding="utf-8"))
    d["expected_verdict"] = EXP[d["mode"]]
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=2)
    print("patched", p)
