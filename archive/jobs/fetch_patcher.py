import os, time, requests, sys
from pathlib import Path

API_KEY = os.environ.get("NCBI_API_KEY")
EMAIL = os.environ.get("EDIRECT_EMAIL")
BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def eutils_request(endpoint, params):
    params['api_key'] = API_KEY
    params['email'] = EMAIL
    for i in range(5):
        try:
            r = requests.get(f"{BASE_URL}/{endpoint}.fcgi", params=params, timeout=30)
            if r.status_code == 200: return r.text
            if r.status_code == 429: time.sleep(10) # Too many requests
        except Exception as e:
            time.sleep(i * 5)
    return None

def patch_assembly(asm_id):
    print(f"[PROCESS] {asm_id}")
    # 1. Get GI list
    search = eutils_request("esearch", {"db": "assembly", "term": asm_id, "retmax": 1})
    if not search or "<Id>" not in search: return
    uid = search.split("<Id>")[1].split("</Id>")[0]
    
    # 2. Get Nuccore links
    links = eutils_request("elink", {"dbfrom": "assembly", "db": "nuccore", "id": uid, "linkname": "assembly_nuccore"})
    if not links or "<Id>" not in links: return
    acc_ids = [x.split("</Id>")[0] for x in links.split("<Id>")[1:]]
    
    # 3. Fetch each GenBank
    out_dir = Path(f"data/nuccore/gb_coex/{asm_id}")
    out_dir.mkdir(parents=True, exist_ok=True)
    
    for nid in acc_ids:
        # Sprawdzanie czy plik istnieje (pomińmy logikę NZ_ dla szybkości, sprawdzamy po prostu ID)
        # Pobieramy accession dla ID, żeby sprawdzić nazwę pliku
        acc_text = eutils_request("efetch", {"db": "nuccore", "id": nid, "rettype": "acc", "retmode": "text"})
        if not acc_text: continue
        acc_name = acc_text.strip().split()[0]
        
        target = out_dir / f"{acc_name}.gb"
        if target.exists() or Path(f"data/nuccore/gb/{asm_id}/{acc_name}.gb").exists():
            continue
            
        print(f"  [FETCHING] {acc_name}")
        gb_data = eutils_request("efetch", {"db": "nuccore", "id": nid, "rettype": "gb", "retmode": "text"})
        if gb_data and "LOCUS" in gb_data:
            with open(target, "w") as f: f.write(gb_data)
            time.sleep(0.1) # 10 req/s limit with API key

with open("tmp/assembly_fix/need_fetching.txt", "r") as f:
    for line in f:
        patch_assembly(line.strip())
