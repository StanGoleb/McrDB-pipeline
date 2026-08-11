#!/usr/bin/env python3
import json, sys
from collections import Counter
rows={}
for line in open(sys.argv[1]):
    line=line.strip()
    if not line: continue
    try: d=json.loads(line)
    except: continue
    acc=d.get("accession");  bs=(d.get("assembly_info") or {}).get("biosample") or {}
    if not acc: continue
    a={x.get("name"):x.get("value") for x in bs.get("attributes",[])}
    rows[acc]=a
def top(field, n=12, norm=None):
    c=Counter()
    for a in rows.values():
        v=a.get(field)
        if v and str(v).lower() not in ("missing","not applicable","not collected","na","unknown","not provided","-"):
            c[norm(v) if norm else v]+=1
    return c.most_common(n)
print("=== HOST_DISEASE (nowe, kliniczne) ===")
for k,v in top("host_disease"): print(f"  {v:5} {k}")
print("\n=== ISOLATION_SOURCE (top) ===")
for k,v in top("isolation_source",10): print(f"  {v:5} {k}")
print("\n=== lat_lon obecne ===", sum(1 for a in rows.values() if a.get("lat_lon")))
