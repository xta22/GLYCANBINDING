import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

# 仅用于精确匹配（不再做危险的子串模糊匹配）
EXACT_ALIAS_MAP = {
    "slex": ("sialyl Lewis X", "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "sle(x)": ("sialyl Lewis X", "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "sialyl lewis x": ("sialyl Lewis X", "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "sialyl-lewis x": ("sialyl Lewis X", "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "sialyl lewis x (sle(x))": ("sialyl Lewis X", "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "slea": ("sialyl Lewis A", "Neu5Ac(a2-3)Gal(b1-3)[Fuc(a1-4)]GlcNAc"),
    "sialyl lewis a": ("sialyl Lewis A", "Neu5Ac(a2-3)Gal(b1-3)[Fuc(a1-4)]GlcNAc"),
    "lex": ("Lewis X", "Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "lewis x": ("Lewis X", "Gal(b1-4)[Fuc(a1-3)]GlcNAc"),
    "lacnac": ("N-acetyllactosamine", "Gal(b1-4)GlcNAc"),
    "gm1": ("GM1 ganglioside", "Gal(b1-3)GalNAc(b1-4)[Neu5Ac(a2-3)]Gal(b1-4)Glc"),
    "gm3": ("GM3 ganglioside", "Neu5Ac(a2-3)Gal(b1-4)Glc"),
    "neu5ac": ("N-acetylneuraminic acid", "Neu5Ac"),
    "galnac": ("N-acetylgalactosamine", "GalNAc"),
    "glcnac": ("N-acetylglucosamine", "GlcNAc"),
}

CLASS_ONLY_KEYWORDS = [
    "heparin", "heparan sulfate", "dermatan sulfate", "chondroitin",
    "hyaluronan", "fucoidan", "dextran sulfate", "glycosaminoglycan",
    "n-linked oligosaccharide", "o-glycan", "n-glycan", "glycopolymer", "chitosan"
]

MODIFIED_GUARD_WORDS = [
    "mimic", "analog", "truncated", "reduced", "subfraction", "biotinylated",
    "6-sulfo", "sulfo-", "modified", "polymer", "moiety of", "synthetic"
]

def normalize_query(text: str) -> str:
    t = text.lower().strip()
    t = t.replace("sulphate", "sulfate")
    return t

def fetch_pubchem(query_name: str, timeout: int = 8):
    encoded = urllib.parse.quote(query_name.strip())
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{encoded}/property/IsomericSMILES,InChIKey,MolecularFormula/JSON"
    )
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "GlycanPairingPilot/2.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            props = data.get("PropertyTable", {}).get("Properties", [])
            if props:
                p = props[0]
                smiles = p.get("SMILES") or p.get("IsomericSMILES") or p.get("CanonicalSMILES")
                if smiles:
                    return {
                        "pubchem_cid": p.get("CID"),
                        "smiles": smiles,
                        "inchikey": p.get("InChIKey"),
                        "formula": p.get("MolecularFormula"),
                    }
    except Exception:
        return None
    return None

def build_caption(r: dict, glycan_label: str) -> str:
    partner = r.get("binding_partner", "unknown partner")
    polarity = r.get("binding_polarity", "unknown")
    verb = "binds to" if polarity == "positive" else ("does not bind to" if polarity == "negative" else "may interact with")
    parts = [f"{glycan_label} {verb} {partner}"]
    if r.get("binding_mechanism"):
        parts.append(f"via {r['binding_mechanism']}")
    if r.get("quantitative_data"):
        q = r["quantitative_data"][0]
        if q.get("metric_type") and q.get("value") is not None:
            parts.append(f"({q['metric_type']} {q.get('operator', '=')} {q['value']} {q.get('unit', '')})")
    if r.get("biological_function"):
        parts.append(f"; function: {r['biological_function']}")
    return " ".join(parts).strip() + "."

def main():
    in_path = Path("extracted_mvp.jsonl")
    if not in_path.exists():
        in_path = Path("glycan_mvp_results/extracted_mvp.jsonl")
    out_path = Path("glycan_text_pairs_pilot_v2.jsonl")

    records = []
    with open(in_path, "r", encoding="utf-8") as f:
        for line in f:
            doc = json.loads(line)
            for r in doc.get("interactions", []):
                records.append({"doc_id": doc["doc_id"], **r})

    seen_mentions = {}
    pilot_records = []
    MAX_UNIQUE_QUERIES = 30

    for r in records:
        mention = (r.get("glycan_mention") or "").strip()
        if not mention:
            continue
        m_key = mention.lower()
        if m_key not in seen_mentions:
            if len(seen_mentions) >= MAX_UNIQUE_QUERIES:
                continue
            seen_mentions[m_key] = None
        pilot_records.append(r)

    print(f"开始对 {len(seen_mentions)} 个不重复糖类描述运行 v2 精准 Pairing ...")
    for idx, m_key in enumerate(list(seen_mentions.keys()), 1):
        m_norm = normalize_query(m_key)
        is_modified = any(w in m_norm for w in MODIFIED_GUARD_WORDS)
        is_class = any(k in m_norm for k in CLASS_ONLY_KEYWORDS)

        std_name, iupac, pc, conf, status = None, None, None, "unresolved", "unresolved"

        # 1) 精确词典匹配（防误匹配）
        if m_norm in EXACT_ALIAS_MAP:
            std_name, iupac = EXACT_ALIAS_MAP[m_norm]
            pc = fetch_pubchem(std_name)
            time.sleep(0.2)
            status = "matched_pubchem_exact" if pc else "matched_alias_iupac"
            conf = "exact"
        # 2) 包含修饰/拟糖/聚合物词：绝不硬配母核结构
        elif is_modified:
            status = "skipped_modified_or_derivative"
            conf = "unresolved"
        # 3) 尝试直接查 PubChem（仅当长度较短、不像一整句话时）
        elif len(m_norm) < 45:
            pc = fetch_pubchem(m_norm)
            time.sleep(0.2)
            if pc:
                std_name = m_norm
                status = "matched_pubchem_direct"
                conf = "class_only" if is_class else "exact"
            elif is_class:
                status = "matched_class_only"
                conf = "class_only"
        elif is_class:
            status = "matched_class_only"
            conf = "class_only"

        seen_mentions[m_key] = {
            "std_name": std_name,
            "iupac": iupac,
            "confidence": conf,
            "status": status,
            "pubchem": pc,
        }
        hit = "✅" if (pc and pc.get("smiles")) else ("🟡" if conf == "class_only" else ("🛡️" if status == "skipped_modified_or_derivative" else "⚪"))
        print(f"  [{idx:02d}/{len(seen_mentions)}] {hit} {m_key[:45]:<45} -> {status}")

    paired_smiles = 0
    with open(out_path, "w", encoding="utf-8") as fout:
        for r in pilot_records:
            m_key = r["glycan_mention"].strip().lower()
            info = seen_mentions[m_key]
            glycan_label = info["std_name"] or r["glycan_mention"]
            pair = {
                "pair_id": r.get("record_id"),
                "doc_id": r.get("doc_id"),
                "glycan_mention": r.get("glycan_mention"),
                "match_status": info["status"],
                "confidence": info["confidence"],
                "iupac_condensed": info["iupac"] or r.get("iupac_standardized"),
                "pubchem_cid": info["pubchem"]["pubchem_cid"] if info["pubchem"] else None,
                "smiles": info["pubchem"]["smiles"] if info["pubchem"] else None,
                "inchikey": info["pubchem"]["inchikey"] if info["pubchem"] else None,
                "polarity": r.get("binding_polarity"),
                "binding_partner": r.get("binding_partner"),
                "quantitative_data": r.get("quantitative_data"),
                "clip_caption": build_caption(r, glycan_label),
                "evidence_sentence": r.get("evidence_sentence"),
            }
            if pair["smiles"]:
                paired_smiles += 1
            fout.write(json.dumps(pair, ensure_ascii=False) + "\n")

    print("\n================ Pairing Pilot v2 Summary ================")
    print(f"- Unique glycans queried: {len(seen_mentions)}")
    print(f"- Total pilot pairs out:  {len(pilot_records)}")
    print(f"- With exact SMILES:      {paired_smiles}/{len(pilot_records)}")
    print(f"- Output saved to:        {out_path}")
    print("==========================================================")

if __name__ == "__main__":
    main()
