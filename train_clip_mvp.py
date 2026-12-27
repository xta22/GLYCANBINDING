import json
import os
import random
import urllib.request
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

BASE_URL = "https://reallms.rescloud.iu.edu/direct/v1/embeddings"
EMB_MODEL = "Qwen3-Embedding-8B"
API_KEY = os.environ.get("REALLMS_API_KEY") or os.environ.get("OPENAI_API_KEY") or ""


def set_seed(seed=42):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def get_text_embeddings(texts, cache_path="text_embs_qwen8b.npy"):
    if Path(cache_path).exists():
        print(f"Loaded cached text embeddings from {cache_path}")
        return np.load(cache_path)

    if not API_KEY:
        raise SystemExit("Please run `export REALLMS_API_KEY=...` before continuing.")

    print(f"Calling {EMB_MODEL} for {len(texts)} captions ...")
    payload = {"model": EMB_MODEL, "input": texts}
    req = urllib.request.Request(
        BASE_URL,
        data=json.dumps(payload).encode("utf-8"),
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {API_KEY}",
        },
        method="POST",
    )

    with urllib.request.urlopen(req, timeout=60) as resp:
        data = json.loads(resp.read().decode("utf-8"))

    embs = np.array([d["embedding"] for d in data["data"]], dtype=np.float32)
    np.save(cache_path, embs)
    print(f"Saved text embeddings {embs.shape} -> {cache_path}")
    return embs


def get_mol_features(smiles_list):
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem

        feats = []
        for s in smiles_list:
            mol = Chem.MolFromSmiles(s)
            if mol is None:
                feats.append(np.zeros(2048, dtype=np.float32))
            else:
                fp = AllChem.GetMorganFingerprintAsBitVect(
                    mol,
                    radius=2,
                    nBits=2048,
                )
                feats.append(np.array(fp, dtype=np.float32))

        print("Molecular encoder: RDKit Morgan Fingerprint (2048-d)")
        return np.vstack(feats)

    except ImportError:
        from sklearn.feature_extraction.text import TfidfVectorizer

        print("RDKit not found; falling back to SMILES character n-gram TF-IDF (512-d)")
        vec = TfidfVectorizer(
            analyzer="char",
            ngram_range=(2, 5),
            max_features=512,
        )
        return vec.fit_transform(smiles_list).toarray().astype(np.float32)


class ProjectionHead(nn.Module):
    def __init__(self, in_dim, out_dim=128):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, 256),
            nn.GELU(),
            nn.Dropout(0.1),
            nn.Linear(256, out_dim),
        )

    def forward(self, x):
        return F.normalize(self.net(x), dim=-1)


def multi_positive_infonce(img_z, txt_z, cids, temperature=0.07):
    logits = (img_z @ txt_z.T) / temperature
    cid_eq = (cids.unsqueeze(1) == cids.unsqueeze(0)).float()

    # Row-wise: given a text, find its matching molecule; all entries with the same CID are positives.
    target_t2m = cid_eq / cid_eq.sum(dim=1, keepdim=True).clamp(min=1)
    loss_t2m = -(target_t2m * F.log_softmax(logits.T, dim=1)).sum(dim=1).mean()

    # Column-wise: given a molecule, find its matching text.
    target_m2t = cid_eq / cid_eq.sum(dim=0, keepdim=True).clamp(min=1)
    loss_m2t = -(target_m2t * F.log_softmax(logits, dim=1)).sum(dim=1).mean()

    return 0.5 * (loss_t2m + loss_m2t)


@torch.no_grad()
def eval_retrieval(mol_proj, txt_proj, mol_x, txt_x, cids):
    mol_z = mol_proj(mol_x)
    txt_z = txt_proj(txt_x)
    sim_t2m = txt_z @ mol_z.T  # [N, N]

    r1, r5 = 0, 0
    for i in range(len(cids)):
        order = torch.argsort(sim_t2m[i], descending=True)
        top_cids = cids[order]
        if top_cids[0] == cids[i]:
            r1 += 1
        if cids[i] in top_cids[:5]:
            r5 += 1

    return r1 / len(cids), r5 / len(cids)


def main():
    set_seed(42)

    rows = [
        json.loads(line)
        for line in open("clip_ready_56.jsonl", encoding="utf-8")
        if line.strip()
    ]
    smiles_list = [r["smiles"] for r in rows]
    texts = [r["text"] for r in rows]
    cids_raw = [r["cid"] for r in rows]

    # Map each CID to an integer ID.
    cid_to_idx = {c: i for i, c in enumerate(sorted(set(cids_raw)))}
    cids = torch.tensor([cid_to_idx[c] for c in cids_raw], dtype=torch.long)

    mol_np = get_mol_features(smiles_list)
    txt_np = get_text_embeddings(texts)

    mol_x = torch.tensor(mol_np, dtype=torch.float32)
    txt_x = torch.tensor(txt_np, dtype=torch.float32)

    # Randomly split the data into 80% training and 20% validation; this is only to check that the pipeline runs.
    n = len(rows)
    perm = torch.randperm(n)
    split = int(n * 0.8)
    tr_idx, va_idx = perm[:split], perm[split:]

    mol_proj = ProjectionHead(mol_x.shape[1], 128)
    txt_proj = ProjectionHead(txt_x.shape[1], 128)
    opt = torch.optim.AdamW(
        list(mol_proj.parameters()) + list(txt_proj.parameters()),
        lr=1e-3,
        weight_decay=1e-2,
    )

    print(
        f"Starting MVP CLIP training: train={len(tr_idx)}, "
        f"val={len(va_idx)}, epochs=60 ..."
    )

    for epoch in range(1, 61):
        mol_proj.train()
        txt_proj.train()

        mz = mol_proj(mol_x[tr_idx])
        tz = txt_proj(txt_x[tr_idx])
        loss = multi_positive_infonce(mz, tz, cids[tr_idx])

        opt.zero_grad()
        loss.backward()
        opt.step()

        if epoch in (1, 15, 30, 45, 60):
            mol_proj.eval()
            txt_proj.eval()

            tr_r1, tr_r5 = eval_retrieval(
                mol_proj,
                txt_proj,
                mol_x[tr_idx],
                txt_x[tr_idx],
                cids[tr_idx],
            )
            va_r1, va_r5 = eval_retrieval(
                mol_proj,
                txt_proj,
                mol_x[va_idx],
                txt_x[va_idx],
                cids[va_idx],
            )

            print(
                f"  Epoch {epoch:02d} | loss={loss.item():.4f} "
                f"| Train R@1={tr_r1:.2f} R@5={tr_r5:.2f} "
                f"| Val R@1={va_r1:.2f} R@5={va_r5:.2f}"
            )

    torch.save(
        {
            "mol_proj": mol_proj.state_dict(),
            "txt_proj": txt_proj.state_dict(),
        },
        "clip_mvp_ckpt.pt",
    )
    print("Done! Saved checkpoint -> clip_mvp_ckpt.pt")


if __name__ == "__main__":
    main()
