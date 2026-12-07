import pickle

import numpy as np
import pytest
import scipy.sparse as sp

from single_cell_omics_mcp.analysis import foundation as F

VOCAB = F.GeneVocabulary(
    token_of={"<pad>": 0, "<mask>": 1, "A": 2, "B": 3, "C": 4, "D": 5},
    median_of={"A": 1.0, "B": 1.0, "C": 10.0, "D": 1.0},
)
GENES = ["A", "B", "C", "D", "UNKNOWN"]


def encode(rows, **kw):
    return F.rank_value_encode(sp.csr_matrix(np.array(rows, dtype=float)), GENES, VOCAB, **kw)


def test_rank_by_median_scaled_expression():
    # raw counts rank C > A > B; C has a 10x higher median
    out = encode([[5, 3, 20, 0, 0]])
    assert out.input_ids[0].tolist() == [2, 3, 4]  # A, B, C


def test_zero_and_unknown_genes_dropped():
    out = encode([[0, 4, 0, 1, 99]])
    assert out.input_ids[0].tolist() == [3, 5]  # B, D
    assert out.n_genes_in_vocab == 4
    assert out.count_coverage == pytest.approx(5 / 104)


def test_depth_invariance():
    shallow = encode([[5, 3, 20, 1, 0]])
    deep = encode([[50, 30, 200, 10, 0]])
    assert shallow.input_ids[0].tolist() == deep.input_ids[0].tolist()


def test_truncation():
    out = encode([[5, 3, 20, 1, 0]], max_len=2)
    assert out.input_ids[0].tolist() == [2, 3]


def test_ties_and_empty_cells():
    out = encode([[2, 2, 0, 2, 0], [0, 0, 0, 0, 0]])
    assert out.input_ids[0].tolist() == [2, 3, 5]
    assert out.input_ids[1].tolist() == []


def test_restricted_unpickler(tmp_path):
    ok = tmp_path / "ok.pkl"
    ok.write_bytes(pickle.dumps({"ENSG1": 2, "ENSG2": np.int16(3)}))
    assert F.load_plain_pickle(ok) == {"ENSG1": 2, "ENSG2": 3}

    class Evil:
        def __reduce__(self):
            import os

            return (os.system, ("echo should-never-run",))

    bad = tmp_path / "bad.pkl"
    bad.write_bytes(pickle.dumps({"x": Evil()}))
    with pytest.raises(pickle.UnpicklingError):
        F.load_plain_pickle(bad)


@pytest.fixture(scope="module")
def tiny_bert():
    import torch
    from transformers import BertConfig, BertModel

    torch.manual_seed(0)
    cfg = BertConfig(
        vocab_size=6,
        hidden_size=16,
        num_hidden_layers=2,
        num_attention_heads=2,
        intermediate_size=32,
        max_position_embeddings=8,
        pad_token_id=0,
    )
    return BertModel(cfg, add_pooling_layer=False).eval()


def test_embedding_batch_invariance(tiny_bert):
    cells = [np.array([2, 3, 4, 5]), np.array([3]), np.array([5, 2])]
    together = F.embed_tokens(cells, pad_id=0, model=tiny_bert, device="cpu", batch_size=3)
    alone = np.vstack([F.embed_tokens([c], pad_id=0, model=tiny_bert, device="cpu") for c in cells])
    assert together.shape == (3, 16)
    np.testing.assert_allclose(together, alone, atol=1e-5)


def test_embedding_order_and_empty(tiny_bert):
    a = F.embed_tokens([np.array([2, 3, 4])], pad_id=0, model=tiny_bert, device="cpu")
    b = F.embed_tokens([np.array([4, 3, 2])], pad_id=0, model=tiny_bert, device="cpu")
    assert not np.allclose(a, b)
    empty = F.embed_tokens([np.array([], dtype=np.int64)], pad_id=0, model=tiny_bert, device="cpu")
    assert np.all(empty == 0)
