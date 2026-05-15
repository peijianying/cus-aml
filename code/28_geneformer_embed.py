#!/usr/bin/env python
# ============================================================
# 28_geneformer_embed.py — Phase 4 / E12 Step 3
# Naldini Dx cells -> Geneformer V1-10M zero-shot cell embedding
# 使用 transformers 直接 forward（避免 EmbExtractor 的 csv 中转）
# ============================================================
import os, sys, time, pickle
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from transformers import BertModel
sys.path.insert(0, "/home/shpc_100809/paper/imeta/data/geneformer")
from geneformer import TranscriptomeTokenizer

OUTDIR = "/home/shpc_100809/paper/imeta/result/naldini/benchmark"
GFDIR = "/home/shpc_100809/paper/imeta/data/geneformer"
MODEL = os.path.join(GFDIR, "Geneformer-V1-10M")
H5AD = os.path.join(OUTDIR, "naldini_dx_gf.h5ad")

t0 = time.time()
torch.set_num_threads(36)

# ====== Step 1: tokenize ======
print("[1/3] tokenize via Geneformer V1 tokenizer")
tok_dir = os.path.join(OUTDIR, "tokenized")
os.makedirs(tok_dir, exist_ok=True)

# 把 h5ad 单独放一个目录（tokenizer 扫目录）
in_dir = os.path.join(OUTDIR, "tokenize_input")
os.makedirs(in_dir, exist_ok=True)
import shutil
target = os.path.join(in_dir, "naldini_dx.h5ad")
if not os.path.exists(target):
    shutil.copy(H5AD, target)

# h5ad 已经把 var.index = ensembl_id 和 obs["n_counts"] 准备好
tk = TranscriptomeTokenizer(
    custom_attr_name_dict={"full_cell": "full_cell",
                           "Patient_ID": "Patient_ID",
                           "Malignant": "Malignant"},
    nproc=8,
    model_version="V1",
    use_h5ad_index=True,
    collapse_gene_ids=True,
)
tk.tokenize_data(
    data_directory=in_dir,
    output_directory=tok_dir,
    output_prefix="naldini_dx",
    file_format="h5ad",
)
print(f"  tokenized in {time.time()-t0:.1f}s")

# ====== Step 2: load tokenized dataset + model ======
print("[2/3] load model + dataset")
from datasets import load_from_disk
ds = load_from_disk(os.path.join(tok_dir, "naldini_dx.dataset"))
print(f"  dataset: {len(ds)} cells")
print(f"  example input_ids len: {len(ds[0]['input_ids'])}")

model = BertModel.from_pretrained(MODEL, output_hidden_states=False)
model.eval()
device = "cpu"
model.to(device)

# load token dict for pad
with open(os.path.join(GFDIR, "geneformer/gene_dictionaries_30m/token_dictionary_gc30M.pkl"), "rb") as f:
    tok_dict = pickle.load(f)
pad_id = tok_dict.get("<pad>", 0)
print(f"  pad_token_id: {pad_id}")

# ====== Step 3: forward batch ======
print("[3/3] forward batch -> mean-pooled cell embedding")
BATCH = 32
MAX_LEN = 2048

def collate(batch):
    seqs = [b["input_ids"] for b in batch]
    L = max(len(s) for s in seqs)
    L = min(L, MAX_LEN)
    out_ids = np.full((len(seqs), L), pad_id, dtype=np.int64)
    mask = np.zeros((len(seqs), L), dtype=np.int64)
    for i, s in enumerate(seqs):
        s = s[:L]
        out_ids[i, :len(s)] = s
        mask[i, :len(s)] = 1
    return torch.from_numpy(out_ids), torch.from_numpy(mask)

embs = np.zeros((len(ds), model.config.hidden_size), dtype=np.float32)
cell_ids = []
t1 = time.time()
with torch.no_grad():
    for i in range(0, len(ds), BATCH):
        batch = [ds[j] for j in range(i, min(i+BATCH, len(ds)))]
        ids, mask = collate(batch)
        ids = ids.to(device); mask = mask.to(device)
        out = model(input_ids=ids, attention_mask=mask)
        # mean-pool over non-pad tokens
        h = out.last_hidden_state  # B x L x D
        m = mask.unsqueeze(-1).float()
        pooled = (h * m).sum(1) / m.sum(1).clamp(min=1)
        embs[i:i+len(batch)] = pooled.cpu().numpy()
        cell_ids.extend([b["full_cell"] for b in batch])
        if (i // BATCH) % 20 == 0:
            elapsed = time.time() - t1
            eta = elapsed / max(i+BATCH, 1) * (len(ds) - i - BATCH)
            print(f"  {i+len(batch)}/{len(ds)} ({elapsed:.0f}s elapsed, ETA {eta:.0f}s)")

print(f"  forward done in {time.time()-t1:.1f}s")
print(f"  total wall: {time.time()-t0:.1f}s")

# 保存
np.save(os.path.join(OUTDIR, "geneformer_emb.npy"), embs)
pd.DataFrame({"full_cell": cell_ids}).to_csv(
    os.path.join(OUTDIR, "geneformer_emb_cells.csv"), index=False)
print(f"[saved] geneformer_emb.npy ({embs.shape})")
