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
            r = requests.get(f"{BASE_URL}/{endpoint}.fcgi", params=params, timeout=40)
            if r.status_code == 200: return r.text
            if r.status_code == 429: time.sleep(10)
        except Exception:
            time.sleep(i * 5 + 2)
    return None

def patch_assembly(asm_id):
    try:
        print(f"[PROCESS] {asm_id}")
        search = eutils_request("esearch", {"db": "assembly", "term": asm_id, "retmax": 1})
        if not search or "<Id>" not in search: 
            print(f"  [ERROR] Nie znaleziono UID dla {asm_id}")
            return
        
        uid = search.split("<Id>")[1].split("</Id>")[0]
        links = eutils_request("elink", {"dbfrom": "assembly", "db": "nuccore", "id": uid, "linkname": "assembly_nuccore"})
        
        if not links or "<Id>" not in links:
            print(f"  [WARN] Brak powiązanych kontigów w nuccore dla {asm_id}")
            return
            
        acc_ids = [x.split("</Id>")[0] for x in links.split("<Id>")[1:]]
        out_dir = Path(f"data/nuccore/gb_coex/{asm_id}")
        out_dir.mkdir(parents=True, exist_ok=True)
        
        for nid in acc_ids:
            try:
                acc_text = eutils_request("efetch", {"db": "nuccore", "id": nid, "rettype": "acc", "retmode": "text"})
                if not acc_text or not acc_text.strip():
                    continue
                
                acc_name = acc_text.strip().split()[0]
                
                # Sprawdzanie czy już jest
                if (out_dir / f"{acc_name}.gb").exists() or \
                   (Path(f"data/nuccore/gb/{asm_id}") / f"{acc_name}.gb").exists() or \
                   (Path(f"data/nuccore/gb/{asm_id}") / f"NZ_{acc_name}.gb").exists():
                    continue
                
                print(f"  [FETCHING] {acc_name}")
                gb_data = eutils_request("efetch", {"db": "nuccore", "id": nid, "rettype": "gb", "retmode": "text"})
                
                if gb_data and "LOCUS" in gb_data:
                    with open(out_dir / f"{acc_name}.gb", "w") as f:
                        f.write(gb_data)
                    time.sleep(0.15)
            except Exception as e:
                print(f"  [ERR-CONTIG] Błąd przy ID {nid}: {e}")
                continue
    except Exception as e:
        print(f"[ERR-ASM] Krytyczny błąd assembly {asm_id}: {e}")

if __name__ == "__main__":
    need_file = Path("tmp/assembly_fix/need_fetching.txt")
    if need_file.exists():
        with open(need_file, "r") as f:
            ids = [line.strip() for line in f if line.strip()]
        for asm_id in ids:
            patch_assembly(asm_id)
