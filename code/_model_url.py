"""查 CellTypist 模型清单里某个模型的下载地址（开发用）。"""
import json
import os
from pathlib import Path

d = json.load(open(Path(os.path.expanduser("~")) / ".celltypist/data/models/models.json"))
for e in d["models"]:
    if e.get("filename") == "Adult_Mouse_Gut.pkl":
        print(e["url"])
        print(e.get("details"), e.get("No_celltypes"), e.get("version"))
