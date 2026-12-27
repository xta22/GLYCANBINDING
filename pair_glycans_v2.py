import json
import time
import urllib.parse
import urllib.request
from pathlib import Path


# For exact matching only (no more risky substring-based fuzzy matching).
EXACT_ALIAS_MAP = {
    "slex": (
        "sialyl Lewis X",
        "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "sle(x)": (
        "sialyl Lewis X",
        "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "sialyl lewis x": (
        "sialyl Lewis X",
        "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "sialyl-lewis x": (
        "sialyl Lewis X",
        "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "sialyl lewis x (sle(x))": (
        "sialyl Lewis X",
        "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "slea": (
        "sialyl Lewis A",
        "Neu5Ac(a2-3)Gal(b1-3)[Fuc(a1-4)]GlcNAc",
    ),
    "sialyl lewis a": (
        "sialyl Lewis A",
        "Neu5Ac(a2-3)Gal(b1-3)[Fuc(a1-4)]GlcNAc",
    ),
    "lex": (
        "Lewis X",
        "Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "lewis x": (
        "Lewis X",
        "Gal(b1-4)[Fuc(a1-3)]GlcNAc",
    ),
    "lacnac": (
        "N-acetyllactosamine",
        "Gal(b1-4)GlcNAc",
    ),
    "gm1": (
        "GM1 ganglioside",
        "Gal(b1-3)GalNAc(b1-4)[Neu5Ac(a2-3)]Gal(b1-4)Glc",
    ),
    "gm3": (
        "GM3 ganglioside",
        "Neu5Ac(a2-3)Gal(b1-4)Glc",
    ),
    "neu5ac": (
        "N-acetylneuraminic acid",
        "Neu5Ac",
    ),
    "galnac": (
        "N-acetylgalactosamine",
        "GalNAc",
    ),
    "glcnac": (
        "N-acetylglucosamine",
        "GlcNAc",
    ),
}

CLASS_ONLY_KEYWORDS = [
    "heparin",
    "heparan sulfate",
    "dermatan sulfate",
    "chondroitin",
    "hyaluronan",
    "fucoidan",
    "dextran sulfate",
    "glycosaminoglycan",
    "n-linked oligosaccharide",
    "o-glycan",
    "n-glycan",
    "glycopolymer",
    "chitosan",
]

MODIFIED_GUARD_WORDS = [
    "mimic",
    "analog",
    "truncated",
    "reduced",
    "subfraction",
    "biotinylated",
    "6-sulfo",
    "sulfo-",
    "modified",
    "polymer",
    "moiety of",
    "synthetic",
]


def normalize_query(text: str) -> str:
    t = text.lower().strip()
    t = t.replace("sulphate", "sulfate")
    return t


def fetch_pubchem(query_name: str, timeout: int = 8):
    encoded = urllib.parse.quote(query_name.strip())
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{encoded}/property/IsomericSMILES,InChIKey,MolecularFormula/JSON"
    )

    try:
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "GlycanPairingPilot/2.0"},
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            props = data.get("PropertyTable", {}).get("Properties", [])

            if props:
                p = props[0]
                smiles = (
                    p.get("SMILES")
                    or p.get("IsomericSMILES")
                    or p.get("CanonicalSMILES")
                )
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

    if polarity == "positive":
        verb = "binds to"
    elif polarity == "negative":
        verb = "does not bind to"
    else:
        verb = "may interact with"

    parts = [f"{glycan_label} {verb} {partner}"]

    if r.get("binding_mechanism"):
        parts.append(f"via {r['binding_mechanism']}")

    if r.get("quantitative_data"):
        q = r["quantitative_data"][0]
        if q.get("metric_type") and q.get("value") is not None:
            parts.append(
                f"({q['metric_type']} {q.get('operator', '=')} "
                f"{q['value']} {q.get('unit', '')})"
            )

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
    max_unique_queries = 30

    for r in records:
        mention = (r.get("glycan_mention") or "").strip()
        if not mention:
            continue

        m_key = mention.lower()
        if m_key not in seen_mentions:
            if len(seen_mentions) >= max_unique_queries:
                continue
            seen_mentions[m_key] = None

        pilot_records.append(r)

    print(
        f"Starting v2 exact pairing for "
        f"{len(seen_mentions)} unique glycan descriptions..."
    )

    for idx, m_key in enumerate(list(seen_mentions.keys()), 1):
        m_norm = normalize_query(m_key)
        is_modified = any(word in m_norm for word in MODIFIED_GUARD_WORDS)
        is_class = any(keyword in m_norm for keyword in CLASS_ONLY_KEYWORDS)

        std_name, iupac = None, None
        pc = None
        conf, status = "unresolved", "unresolved"

        # 1) Exact dictionary match (prevents false matches)
        if m_norm in EXACT_ALIAS_MAP:
            std_name, iupac = EXACT_ALIAS_MAP[m_norm]
            pc = fetch_pubchem(std_name)
            time.sleep(0.2)
            status = "matched_pubchem_exact" if pc else "matched_alias_iupac"
            conf = "exact"

        # 2) Never force a parent structure for modified glycans, mimics, or polymers
        elif is_modified:
            status = "skipped_modified_or_derivative"
            conf = "unresolved"

        # 3) Try a direct PubChem lookup only for short queries that do not look like full sentences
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

        if pc and pc.get("smiles"):
            hit = "✅"
        elif conf == "class_only":
            hit = "🟡"
        elif status == "skipped_modified_or_derivative":
            hit = "🛡️"
        else:
            hit = "⚪"

        print(
            f"  [{idx:02d}/{len(seen_mentions)}] "
            f"{hit} {m_key[:45]:<45} -> {status}"
        )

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
                "iupac_condensed": (
                    info["iupac"] or r.get("iupac_standardized")
                ),
                "pubchem_cid": (
                    info["pubchem"]["pubchem_cid"] if info["pubchem"] else None
                ),
                "smiles": (
                    info["pubchem"]["smiles"] if info["pubchem"] else None
                ),
                "inchikey": (
                    info["pubchem"]["inchikey"] if info["pubchem"] else None
                ),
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
