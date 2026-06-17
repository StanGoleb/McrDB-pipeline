"""Normalize NCBI collection_date strings to ISO-8601.

Returns (date_iso, year, precision) where:
  date_iso  : 'YYYY', 'YYYY-MM' or 'YYYY-MM-DD' (or None if undatable)
  year      : int or None
  precision : 'day' | 'month' | 'year' | 'range' | None
Raw value is always kept separately in the pipeline.
"""
import re

_MON = {m: i for i, m in enumerate(
    ['jan','feb','mar','apr','may','jun','jul','aug','sep','oct','nov','dec'], start=1)}

def _y(s):
    return 1900 <= int(s) <= 2035   # plausible collection year guard (pre-2010 = review)

def normalize_collection_date(raw):
    if raw is None:
        return (None, None, None)
    s = str(raw).strip()
    if not s:
        return (None, None, None)

    # ISO datetime "YYYY-MM-DDThh:mm:ssZ" -> keep the date part only
    m = re.match(r'(\d{4}-\d{2}-\d{2})[T ]\d', s)
    if m:
        s = m[1]

    # range "A/B" (BioSample) -> resolve only if both ends share a year
    if '/' in s:
        parts = [p.strip() for p in s.split('/')]
        years = []
        for p in parts:
            d, y, _ = normalize_collection_date(p)
            years.append(y)
        if len(years) == 2 and years[0] and years[1] and years[0] == years[1]:
            return (str(years[0]), years[0], 'range')
        return (None, None, 'range')   # ambiguous span -> keep raw only

    # YYYY-MM-DD
    m = re.fullmatch(r'(\d{4})-(\d{2})-(\d{2})', s)
    if m and _y(m[1]):
        return (s, int(m[1]), 'day')
    # YYYY-MM
    m = re.fullmatch(r'(\d{4})-(\d{2})', s)
    if m and _y(m[1]):
        return (s, int(m[1]), 'month')
    # YYYY
    m = re.fullmatch(r'(\d{4})', s)
    if m and _y(m[1]):
        return (s, int(m[1]), 'year')
    # DD-Mon-YYYY
    m = re.fullmatch(r'(\d{1,2})-([A-Za-z]{3})-(\d{4})', s)
    if m and m[2].lower() in _MON and _y(m[3]):
        return (f"{m[3]}-{_MON[m[2].lower()]:02d}-{int(m[1]):02d}", int(m[3]), 'day')
    # Mon-YYYY
    m = re.fullmatch(r'([A-Za-z]{3})-(\d{4})', s)
    if m and m[1].lower() in _MON and _y(m[2]):
        return (f"{m[2]}-{_MON[m[1].lower()]:02d}", int(m[2]), 'month')
    # YYYY-Mon  /  YYYY-Mon-DD  (rare)
    m = re.fullmatch(r'(\d{4})-([A-Za-z]{3})(?:-(\d{1,2}))?', s)
    if m and m[2].lower() in _MON and _y(m[1]):
        if m[3]:
            return (f"{m[1]}-{_MON[m[2].lower()]:02d}-{int(m[3]):02d}", int(m[1]), 'day')
        return (f"{m[1]}-{_MON[m[2].lower()]:02d}", int(m[1]), 'month')

    return (None, None, None)  # unparseable -> keep raw, flag


if __name__ == '__main__':
    import sys, collections
    prec = collections.Counter(); unparsed = []
    total = parsed = 0
    for line in sys.stdin:
        raw = line.rstrip('\n').split('\t')[0]
        if not raw.strip():
            continue
        total += 1
        iso, year, p = normalize_collection_date(raw)
        prec[p] += 1
        if p is None:
            unparsed.append(raw)
        else:
            parsed += 1
    print(f"distinct values tested : {total}")
    print(f"resolved to ISO/year   : {parsed}  ({100*parsed/total:.1f}%)")
    print("by precision:", dict(prec))
    print("unparseable (kept raw):", len(unparsed))
    for u in unparsed[:30]:
        print("   ?", u)
