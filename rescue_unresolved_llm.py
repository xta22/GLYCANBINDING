import json
import os
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE_URL = "https://reallms.rescloud.iu.edu/direct/v1/chat/completions"
MODEL = "qwen3.8-27b"
API_KEY = os.environ.get("REALLMS_API_KEY") or os.environ.get("OPENAI_API_KEY") or ""

SYSTEM_PROMPT = (
    "You are a glycobiology nomenclature expert. Given a raw glycan mention from a PubMed paper, "
    "return ONLY a JSON object: {\"standard_name\": \"...\" or null, \"category\": \"exact_molecule\" | \"class_only\" | \"unresolved\"}. "
    "Rules:\n"
    "- If it refers to a single well-defined carbohydrate/oligosaccharide (even with typos, HTML tags, brackets, or Greek letters), "
    "give its standard English PubChem-searchable name (e.g. 'sialyl Lewis X', 'Lewis X', 'beta-lactose', 'blood group B tetrasaccharide', 'Neu5Ac').\n"
    "- If it is a general class, polymer, glycoprotein, mixture, or undefined code (e.g. 'oligosaccharides', 'asialofetuin', 'T300 product'), set standard_name to null and category accordingly.\n"
    "- Do NOT strip critical modifications like '6-sulfo' or 'O-linked'; only normalize spelling/formatting."
)


def call_llm(mention: str):
    payload = {
        "model": MODEL,
        "messages": [
            {"role": "system", "content": SYSTEM_PROMPT},
            {"role": "user", "content": f"Raw glycan mention: {mention}"},
        ],
        "temperature": 0.0,
        "max_tokens": 512,
    }
    headers = {"Content-Type": "application/json"}
    if API_KEY:
        headers["Authorization"] = f"Bearer {API_KEY}"

    req = urllib.request.Request(
        BASE_URL,
        data=json.dumps(payload).encode("utf-8"),
        headers=headers,
        method="POST",
    )

    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            content = (data["choices"][0]["message"].get("content") or "").strip()

            # Remove any <think>...</think> blocks that may be present.
            content = re.sub(
                r"<think>.*?</think>",
                "",
                content,
                flags=re.DOTALL,
            ).strip()

            # Extract the first JSON object using a regular expression.
            match = re.search(r"\{.*\}", content, flags=re.DOTALL)
            if not match:
                print(
                    f"    [WARN] no JSON found for '{mention[:25]}': "
                    f"{repr(content[:80])}"
                )
                return {"standard_name": None, "category": "unresolved"}

            return json.loads(match.group(0))

    except Exception as e:
        print(f"    [ERR] {type(e).__name__}: {e}")
        return {"standard_name": None, "category": "unresolved"}


def fetch_pubchem(query_name: str, timeout: int = 8):
    encoded = urllib.parse.quote(query_name.strip())
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{encoded}/property/IsomericSMILES,InChIKey,MolecularFormula/JSON"
    )

    try:
        req = urllib.request.Request(
            url,
            headers={"User-Agent": "GlycanRescue/1.1"},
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
                    }

    except Exception:
        return None

    return None


def main():
    if not API_KEY:
        raise SystemExit(
            "ERROR: API_KEY is not set. "
            "Please run: export REALLMS_API_KEY=..."
        )

    unresolved_path = Path("unresolved_glycans.txt")
    full_path = Path("glycan_text_pairs_full.jsonl")
    out_path = Path("glycan_text_pairs_full_rescued.jsonl")

    items = [
        line.strip()
        for line in unresolved_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    print(
        f"Using {MODEL} to normalize {len(items)} unresolved glycan "
        "descriptions and look them up in PubChem..."
    )

    rescue_map = {}
    rescued_count = 0

    for idx, mention in enumerate(items, 1):
        res = call_llm(mention)
        std_name = res.get("standard_name")
        pc = None

        if std_name and res.get("category") == "exact_molecule":
            pc = fetch_pubchem(std_name)
            time.sleep(0.15)

        if pc:
            rescued_count += 1
            rescue_map[mention.lower()] = {
                "std_name": std_name,
                "status": "matched_pubchem_llm_rescued",
                "confidence": "exact",
                "pubchem": pc,
            }
            print(
                f"  [{idx:03d}/{len(items):03d}] ✅ "
                f"{mention[:35]:<35} -> {std_name} "
                f"(CID:{pc['pubchem_cid']})"
            )
        else:
            print(
                f"  [{idx:03d}/{len(items):03d}] ⚪ "
                f"{mention[:35]:<35} -> {std_name or 'unresolved'}"
            )

    # Update the output and remove the generic/noise entries "sugar" and "l4".
    NOISE_BLACKLIST = {"sugar", "l4"}
    total_with_smiles = 0

    with open(full_path, "r", encoding="utf-8") as fin, open(
        out_path, "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            row = json.loads(line)
            m_key = (row.get("glycan_mention") or "").strip().lower()

            if m_key in NOISE_BLACKLIST:
                row["match_status"] = "unresolved"
                row["confidence"] = "unresolved"
                row["pubchem_cid"] = None
                row["smiles"] = None
                row["inchikey"] = None

            elif m_key in rescue_map:
                info = rescue_map[m_key]
                row["match_status"] = info["status"]
                row["confidence"] = info["confidence"]
                row["pubchem_cid"] = info["pubchem"]["pubchem_cid"]
                row["smiles"] = info["pubchem"]["smiles"]
                row["inchikey"] = info["pubchem"]["inchikey"]

            if row.get("smiles"):
                total_with_smiles += 1

            fout.write(json.dumps(row, ensure_ascii=False) + "\n")

    print("\n================ Rescue Summary ================")
    print(f"- Unique unresolved rescued: {rescued_count}/{len(items)}")
    print(f"- Final pairs with SMILES:   {total_with_smiles}/237")
    print(f"- Output saved to:           {out_path}")
    print("================================================")


if __name__ == "__main__":
    main()
