#!/usr/bin/env python3
import json, sys, sqlite3
from collections import Counter
JL=sys.argv[1] if len(sys.argv)>1 else "biosample.jsonl"
rows={}
for line in open(JL):
    line=line.strip()
    if not line: continue
    try: d=json.loads(line)
    except: continue
    acc=d.get("accession")
    if not acc: continue
    attrs={}
    bs=(d.get("assembly_info") or {}).get("biosample") or {}
    attrs["biosample_id"]=bs.get("accession")
    for a in bs.get("attributes",[]):
        attrs[a.get("name")]=a.get("value")
    rows[acc]=attrs
print(f"assembly z BioSample: {len(rows):,}")
def fill(keys):
    c=0
    for a in rows.values():
        if any(a.get(k) for k in keys): c+=1
    return c
print(f"  z hostem       : {fill(['host','host scientific name','isolation_source']):,}")
print(f"  z geo_loc      : {fill(['geo_loc_name','geographic location']):,}")
print(f"  z collection   : {fill(['collection_date','collection date']):,}")
print(f"  z lat_lon      : {fill(['lat_lon']):,}")
# najczestsze pola
allkeys=Counter()
for a in rows.values():
    for k in a: allkeys[k]+=1
print("  najczestsze atrybuty:", ", ".join(f"{k}({v})" for k,v in allkeys.most_common(12)))
