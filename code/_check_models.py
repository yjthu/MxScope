from celltypist.models import models_description

d = models_description()
print("columns:", list(d.columns))
col = d.columns[0]
print("first column:", col)
m = d[d[col].astype(str).str.contains("Mouse|Colon|Intest", case=False, regex=True)]
print(m.to_string(index=False) if len(m) else "no mouse/colon model")
print("total models:", len(d))
