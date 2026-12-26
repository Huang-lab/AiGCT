"""Residue clean-up: which negatives are removed, and the TCGA top-up draw.

Built on a miniature repository so the rules can be checked without the
released database.
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from curation import residue  # noqa: E402

KEY = residue.KEY


def _variant(chrom, pos, gene, ref_aa, aa_pos, alt_aa):
    return {"GENOME_ASSEMBLY": "hg38", "CHROMOSOME": str(chrom), "POSITION": pos,
            "REFERENCE_NUCLEOTIDE": "G", "ALTERNATE_NUCLEOTIDE": "A",
            "GENE_SYMBOL": gene, "REFERENCE_AMINO_ACID": ref_aa,
            "AMINO_ACID_POSITION": aa_pos, "ALTERNATE_AMINO_ACID": alt_aa}


def _repo(tmp_path, variants, labels, filters):
    data = tmp_path / "data"
    (data / "CANCER").mkdir(parents=True)
    pd.DataFrame(variants).to_csv(data / "variant.csv", index=False)
    v = pd.DataFrame(variants).set_index("POSITION")
    lab = pd.DataFrame([{**{k: v.loc[p, k] if k != "POSITION" else p for k in KEY},
                         "LABEL_SOURCE": s, "RAW_LABEL": "", "BINARY_LABEL": b}
                        for p, s, b in labels])
    lab.to_csv(data / "CANCER" / "variant_effect_label.csv", index=False)
    pd.DataFrame([{"FILTER_CODE": f, **lab[lab.POSITION == p][KEY].iloc[0].to_dict()}
                  for p, f in filters]).to_csv(data / "CANCER" / "variant_filter_variant.csv",
                                               index=False)
    lab[KEY].assign(SCORE_SOURCE="X", RAW_SCORE=0.5, RANK_SCORE=0.5).to_csv(
        data / "CANCER" / "variant_effect_score.csv", index=False)
    return str(data)


def test_only_msk_and_tcga_negatives_on_a_positive_residue_are_found(tmp_path):
    variants = [
        _variant(17, 1, "TP53", "R", 273, "C"),   # hotspot
        _variant(17, 2, "TP53", "R", 273, "H"),   # MSK passenger, same residue -> removed
        _variant(17, 3, "TP53", "R", 274, "H"),   # MSK passenger, next residue -> kept
        _variant(3, 4, "PIK3CA", "M", 1004, "I"),  # hotspot
        _variant(3, 5, "PIK3CA", "M", 1004, "I"),  # TCGA passenger, same protein change -> removed
        _variant(2, 6, "SF3B1", "K", 666, "T"),   # AlphaMissense positive
        _variant(2, 7, "SF3B1", "K", 666, "E"),   # AlphaMissense negative -> kept as published
    ]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0), (3, "MSK_PASSENGER", 0),
              (4, "HOTSPOT", 1), (5, "TCGA_PASSENGER", 0), (6, "ALPHAMISSENSE_POS", 1),
              (7, "ALPHAMISSENSE_NEG", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER"), (3, "MSK_PASSENGER"),
               (4, "MSK_HOTSPOT"), (5, "TCGA_PASSENGER"), (6, "ALPHA_POS"), (7, "ALPHA_NEG")]
    data = _repo(tmp_path, variants, labels, filters)

    hit, pos_res = residue.collisions(data)
    assert sorted(hit.POSITION) == [2, 5]
    assert "SF3B1:K666" in pos_res

    residue._remove(data, hit)
    left = pd.read_csv(os.path.join(data, "CANCER", "variant_effect_label.csv"))
    assert sorted(left.POSITION) == [1, 3, 4, 6, 7]
    for name in ["variant_effect_score.csv", "variant_filter_variant.csv"]:
        t = pd.read_csv(os.path.join(data, "CANCER", name))
        assert not t.POSITION.isin([2, 5]).any()
    # the shared variant table is never shrunk
    assert len(pd.read_csv(os.path.join(data, "variant.csv"))) == len(variants)


def test_top_up_draw_is_reproducible_and_excludes_ineligible_variants():
    pool = pd.DataFrame({
        "#chr": ["1"] * 6, "pos(1-based)": [str(i) for i in range(10, 16)],
        "ref": ["G"] * 6, "alt": ["A"] * 6,
        "genename": ["G1", "G2", "TP53", "G4", "G5", "G6"],
        "aaref": ["A"] * 2 + ["R"] + ["A"] * 3, "aapos": ["1", "2", "273", "4", "5", "6"],
    })
    pos_res = {"TP53:R273"}
    on_res = residue._residue(pool, "genename", "aaref", "aapos").isin(pos_res)
    assert on_res.tolist() == [False, False, True, False, False, False]
    elig = pool[~on_res].sort_values(["#chr", "pos(1-based)", "ref", "alt"])
    a = elig.sample(2, random_state=18)
    b = elig.sample(2, random_state=18)
    assert a.index.tolist() == b.index.tolist()
    assert not a.genename.eq("TP53").any()
