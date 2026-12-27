import json
import urllib.parse
import urllib.request
from pathlib import Path

API_URL = "https://glycomotif.glyomics.org/glycomotif/api.php"


def mw_get(params: dict):
    params = {**params, "format": "json"}
    url = f"{API_URL}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "GlycanBindingAliasFetcher/1.0"},
    )
    with urllib.request.urlopen(req, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))


def fetch_all_pages_and_redirects():
    aliases = {}  # lower_alias -> canonical_title
    pages = set()
    apcontinue = None
    batch = 0

    print("1. Fetching all pages and aliases from the GlycoMotif MediaWiki API...")
    while True:
        params = {
            "action": "query",
            "list": "allpages",
            "aplimit": 500,
        }
        if apcontinue:
            params["apcontinue"] = apcontinue

        data = mw_get(params)
        for p in data.get("query", {}).get("allpages", []):
            title = p["title"].strip()
            pages.add(title)
            aliases[title.lower()] = title

        batch += 1
        if "continue" in data and "apcontinue" in data["continue"]:
            apcontinue = data["continue"]["apcontinue"]
            if batch >= 10:  # Safety limit: fetch at most 5,000 pages.
                break
        else:
            break

    print(f"   Fetched {len(pages)} page titles.")

    # Fetch redirects (synonym/alias mappings: alias -> target title).
    rdcontinue = None
    rd_count = 0
    print("2. Fetching redirects (synonym/alias mappings)...")
    while True:
        params = {
            "action": "query",
            "generator": "allpages",
            "gapfilterredir": "redirects",
            "gaplimit": 200,
            "prop": "info",
            "redirects": 1,
        }
        if rdcontinue:
            params["gapcontinue"] = rdcontinue

        data = mw_get(params)
        for r in data.get("query", {}).get("redirects", []):
            src = r.get("from", "").strip()
            dst = r.get("to", "").strip()
            if src and dst:
                aliases[src.lower()] = dst
                rd_count += 1

        if "continue" in data and "gapcontinue" in data["continue"]:
            rdcontinue = data["continue"]["gapcontinue"]
            if rd_count >= 5000:
                break
        else:
            break

    print(
        f"   Fetched {rd_count} redirect mappings; "
        f"{len(aliases)} aliases total."
    )
    return aliases


def test_against_unresolved(aliases: dict):
    unresolved_path = Path("unresolved_glycans.txt")
    if not unresolved_path.exists():
        print("unresolved_glycans.txt not found; skipping the matching test.")
        return

    items = [
        line.strip()
        for line in unresolved_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]

    hits = []
    for m in items:
        m_low = m.lower().strip()
        if m_low in aliases:
            hits.append((m, aliases[m_low]))
        else:
            # Remove common parenthetical text and try matching again.
            m_clean = m_low.split("(")[0].strip()
            if m_clean and m_clean in aliases:
                hits.append((m, aliases[m_clean]))

    print(
        f"\n3. Testing GlycoMotif matches against "
        f"{len(items)} unresolved glycan names:"
    )
    print(f"   Matches: {len(hits)}/{len(items)}")
    for raw, canonical in hits[:30]:
        print(f"   ✅ {raw[:45]:<45} -> {canonical}")


def main():
    aliases = fetch_all_pages_and_redirects()
    out_path = Path("glycomotif_aliases.json")
    out_path.write_text(
        json.dumps(aliases, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(f"Saved alias table -> {out_path}")
    test_against_unresolved(aliases)


if __name__ == "__main__":
    main()
