"""Zero-shot cell embeddings from Geneformer V1 (Theodoris et al., Nature 2023)."""

from __future__ import annotations

import hashlib
import io
import json
import pickle
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

import anndata as ad
import numpy as np
import scipy.sparse as sp

from ..config import results_dir

HF_REPO = "ctheodoris/Geneformer"
HF_REVISION = "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5"  # pinned commit of the model repo
MODEL_SUBFOLDER = "Geneformer-V1-10M"
TOKEN_DICT_FILE = "geneformer/gene_dictionaries_30m/token_dictionary_gc30M.pkl"
MEDIAN_DICT_FILE = "geneformer/gene_dictionaries_30m/gene_median_dictionary_gc30M.pkl"
MODEL_INPUT_SIZE = 2048
TARGET_SUM = 10_000
PAD_TOKEN = "<pad>"


class _DataOnlyUnpickler(pickle.Unpickler):
    """Unpickler restricted to plain data."""

    ALLOWED: ClassVar[set[tuple[str, str]]] = {
        ("numpy._core.multiarray", "scalar"),
        ("numpy.core.multiarray", "scalar"),
        ("numpy", "dtype"),
    }

    def find_class(self, module: str, name: str):
        if (module, name) in self.ALLOWED:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"Refusing to load {module}.{name} from a pickle file.")


def load_plain_pickle(path: Path) -> dict:
    with open(path, "rb") as f:
        obj = _DataOnlyUnpickler(io.BytesIO(f.read())).load()
    if not isinstance(obj, dict):
        raise TypeError(f"{path.name}: expected a dict, got {type(obj).__name__}")
    return obj


@dataclass(frozen=True)
class GeneVocabulary:
    token_of: dict[str, int]  # Ensembl id -> token id
    median_of: dict[str, float]  # Ensembl id -> median non-zero expression in pretraining

    @property
    def pad_id(self) -> int:
        return self.token_of[PAD_TOKEN]

    @classmethod
    def from_hub(cls) -> GeneVocabulary:
        from huggingface_hub import hf_hub_download

        tok = hf_hub_download(HF_REPO, TOKEN_DICT_FILE, revision=HF_REVISION)
        med = hf_hub_download(HF_REPO, MEDIAN_DICT_FILE, revision=HF_REVISION)
        return cls(
            token_of=load_plain_pickle(Path(tok)),
            median_of={k: float(v) for k, v in load_plain_pickle(Path(med)).items()},
        )


@dataclass(frozen=True)
class TokenisedCells:
    input_ids: list[np.ndarray]  # per cell, highest-ranked gene first
    count_coverage: float  # fraction of counts on genes in the vocabulary
    n_genes_in_vocab: int
    median_length: int


def rank_value_encode(
    counts: sp.spmatrix | np.ndarray,
    ensembl_ids: list[str],
    vocab: GeneVocabulary,
    max_len: int = MODEL_INPUT_SIZE,
    target_sum: float = TARGET_SUM,
) -> TokenisedCells:
    """Rank-value encoding: one ranked list of gene tokens per cell."""
    counts = sp.csr_matrix(counts, dtype=np.float64)
    totals = np.asarray(counts.sum(axis=1)).ravel()  # totals over all genes

    known = np.array([g in vocab.median_of and g in vocab.token_of for g in ensembl_ids])
    cols = np.flatnonzero(known)
    tokens = np.array([vocab.token_of[ensembl_ids[j]] for j in cols], dtype=np.int64)
    medians = np.array([vocab.median_of[ensembl_ids[j]] for j in cols], dtype=np.float64)

    sub = counts[:, cols].tocsr()
    input_ids: list[np.ndarray] = []
    for i in range(sub.shape[0]):
        lo, hi = sub.indptr[i], sub.indptr[i + 1]
        genes, values = sub.indices[lo:hi], sub.data[lo:hi]
        detected = values > 0
        genes, values = genes[detected], values[detected]
        scaled = values / totals[i] * target_sum / medians[genes]
        # descending; ties broken by column order
        order = np.lexsort((genes, -scaled))[:max_len]
        input_ids.append(tokens[genes[order]])

    total = totals.sum()
    return TokenisedCells(
        input_ids=input_ids,
        count_coverage=float(sub.sum() / total) if total > 0 else 0.0,
        n_genes_in_vocab=int(known.sum()),
        median_length=int(np.median([len(x) for x in input_ids])) if input_ids else 0,
    )


def pick_device() -> str:
    import torch

    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def embed_tokens(
    input_ids: list[np.ndarray],
    pad_id: int,
    model=None,
    batch_size: int = 64,
    device: str | None = None,
    layer: int = -2,
) -> np.ndarray:
    """Mean of the second-to-last layer over each cell's tokens."""
    import torch

    device = device or pick_device()
    if model is None:
        model = load_model()
    model = model.to(device).eval()

    out = np.zeros((len(input_ids), model.config.hidden_size), dtype=np.float32)
    # batch by length to limit padding
    order = np.argsort([-len(x) for x in input_ids], kind="stable")
    with torch.no_grad():
        for start in range(0, len(order), batch_size):
            idx = order[start : start + batch_size]
            longest = max(len(input_ids[i]) for i in idx)
            if longest == 0:
                continue
            ids = np.full((len(idx), longest), pad_id, dtype=np.int64)
            mask = np.zeros((len(idx), longest), dtype=np.int64)
            for row, i in enumerate(idx):
                n = len(input_ids[i])
                ids[row, :n] = input_ids[i]
                mask[row, :n] = 1
            ids_t = torch.from_numpy(ids).to(device)
            mask_t = torch.from_numpy(mask).to(device)
            hidden = model(
                input_ids=ids_t, attention_mask=mask_t, output_hidden_states=True
            ).hidden_states[layer]
            weights = mask_t.unsqueeze(-1).to(hidden.dtype)
            mean = (hidden * weights).sum(1) / weights.sum(1).clamp(min=1)
            out[idx] = mean.float().cpu().numpy()
    return out


def load_model():
    from transformers import BertModel

    return BertModel.from_pretrained(
        HF_REPO, subfolder=MODEL_SUBFOLDER, revision=HF_REVISION, add_pooling_layer=False
    )


def model_card() -> dict:
    return {
        "model": "Geneformer V1 (6 layers, 256-d, about 10M parameters)",
        "repository": f"https://huggingface.co/{HF_REPO}",
        "revision": HF_REVISION,
        "subfolder": MODEL_SUBFOLDER,
        "licence": "Apache-2.0",
        "use": "zero-shot cell embeddings: mean of second-to-last layer over the cell's genes",
        "input": f"rank value encoding, up to {MODEL_INPUT_SIZE} genes per cell",
    }


def geneformer_embeddings(
    adata: ad.AnnData,
    key_added: str = "X_geneformer",
    batch_size: int = 64,
    use_cache: bool = True,
) -> dict:
    """Embed all cells into ``adata.obsm[key_added]``, cached on disk."""
    cache = _cache_path(adata)
    info_extra = {}
    if use_cache and cache.exists():
        emb = np.load(cache)
        info_extra["from_cache"] = True
    else:
        vocab = GeneVocabulary.from_hub()
        cells = rank_value_encode(adata.layers["counts"], list(adata.var_names), vocab)
        device = pick_device()
        emb = embed_tokens(cells.input_ids, vocab.pad_id, batch_size=batch_size, device=device)
        cache.parent.mkdir(parents=True, exist_ok=True)
        np.save(cache, emb)
        info_extra = {
            "from_cache": False,
            "device": device,
            "count_coverage": round(cells.count_coverage, 4),
            "genes_in_vocabulary": cells.n_genes_in_vocab,
            "median_tokens_per_cell": cells.median_length,
        }
        cache.with_suffix(".json").write_text(json.dumps(info_extra))
    if info_extra.get("from_cache") and cache.with_suffix(".json").exists():
        saved = json.loads(cache.with_suffix(".json").read_text())
        info_extra = {**saved, "from_cache": True}
    adata.obsm[key_added] = emb
    return {**model_card(), "n_cells": int(adata.n_obs), "n_dims": int(emb.shape[1]), **info_extra}


def _cache_path(adata: ad.AnnData) -> Path:
    h = hashlib.sha256()
    h.update(HF_REVISION.encode())
    h.update("\n".join(adata.obs_names).encode())
    h.update("\n".join(adata.var_names).encode())
    return results_dir() / "cache" / f"geneformer_{h.hexdigest()[:16]}.npy"
