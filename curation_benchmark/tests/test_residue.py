"""Residue clean-up: which negatives are removed, and the TCGA top-up draw.

Built on a miniature repository so the rules can be checked without the
released database.
"""
import os
import sys

import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from curation import residue  # noqa: E402

KEY = residue.KEY


def _variant(chrom, pos, gene, ref_aa, aa_pos, alt_aa):
    return {"GENOME_ASSEMBLY": "hg38", "CHROMOSOME": str(chrom), "POSITION": pos,
            "REFERENCE_NUCLEOTIDE": "G", "ALTERNATE_NUCLEOTIDE": "A",
            "GENE_SYMBOL": gene, "REFERENCE_AMINO_ACID": ref_aa,
            "AMINO_ACID_POSITION": aa_pos, "ALTERNATE_AMINO_ACID": alt_aa}


def _repo(tmp_path, variants, labels, filters, omit_from_variant_csv=(),
          float_position_in=()):
    data = tmp_path / "data"
    (data / "CANCER").mkdir(parents=True)
    all_v = pd.DataFrame(variants)
    all_v[~all_v.POSITION.isin(omit_from_variant_csv)].to_csv(data / "variant.csv", index=False)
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
    for name in float_position_in:
        t = pd.read_csv(data / "CANCER" / name)
        t["POSITION"] = t.POSITION.astype(float)
        t.to_csv(data / "CANCER" / name, index=False)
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


def _pool():
    pool = pd.DataFrame({
        "#chr": ["1"] * 6, "pos(1-based)": [str(i) for i in range(10, 16)],
        "ref": ["G"] * 6, "alt": ["A"] * 6,
        "genename": ["G1", "G2", "TP53", "G4", "G5", "G6"],
        "aaref": ["A"] * 2 + ["R"] + ["A"] * 3, "aapos": ["1", "2", "273", "4", "5", "6"],
    })
    pool["H19"] = pool["#chr"] + "_" + pool["pos(1-based)"] + "_" + pool.ref + "_" + pool.alt
    return pool


def test_top_up_draw_is_reproducible_and_excludes_ineligible_variants():
    # exercise draw_top_up itself, not a copy of its body: a test that rebuilds
    # the expression it is checking passes however the real one is changed
    pool = _pool()
    drawn_keys = {"1_10_G_A"}                      # pool row 0 was already drawn
    in_task = {"1_15_G_A"}                         # pool row 5 is already in the task
    pos_res = {"TP53:R273"}                        # pool row 2 sits on a positive residue
    elig = residue.eligible_top_up(pool, drawn_keys, in_task, pos_res)
    # 10 was drawn, 12 is TP53 R273, 15 is already in the task
    assert sorted(elig["pos(1-based)"]) == ["11", "13", "14"]

    a = residue.draw_top_up(pool, drawn_keys, in_task, pos_res, 2, 18)
    b = residue.draw_top_up(pool, drawn_keys, in_task, pos_res, 2, 18)
    assert a.H19.tolist() == b.H19.tolist()
    assert not a.genename.eq("TP53").any()
    assert not a.H19.isin(drawn_keys).any()


def test_top_up_refuses_to_draw_more_than_the_eligible_pool_holds():
    pool = _pool()
    with pytest.raises(residue.CurationError, match="eligible"):
        residue.draw_top_up(pool, set(), set(), {"TP53:R273"}, 99, 18)


def test_a_variant_in_a_protected_panel_is_exempt_and_keeps_its_membership(tmp_path):
    """ALPHA_NEG is published as it stands, so the rule must not shrink it.

    In the released database ALPHA_NEG overlaps MSK_PASSENGER in 20 variants
    and TCGA_PASSENGER in 2, so this is the real overlap, not a contrived one.
    """
    variants = [_variant(17, 1, "TP53", "R", 273, "C"),    # hotspot
                _variant(17, 2, "TP53", "R", 273, "H")]    # same residue, in two panels
    labels = [(1, "HOTSPOT", 1), (2, "ALPHAMISSENSE_NEG", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER"), (2, "ALPHA_NEG")]
    data = _repo(tmp_path, variants, labels, filters)

    hit, _ = residue.collisions(data)
    assert hit.empty, "a variant that is also in ALPHA_NEG must not be flagged"

    residue._remove(data, hit)
    fv = pd.read_csv(os.path.join(data, "CANCER", "variant_filter_variant.csv"))
    assert (fv.FILTER_CODE == "ALPHA_NEG").sum() == 1
    lab = pd.read_csv(os.path.join(data, "CANCER", "variant_effect_label.csv"))
    assert sorted(lab.POSITION) == [1, 2]


def test_remove_never_takes_a_variant_out_of_a_panel_it_does_not_own(tmp_path):
    variants = [_variant(17, 1, "TP53", "R", 273, "C"),
                _variant(17, 2, "TP53", "R", 273, "H")]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0)]
    # the passenger also carries a gene-panel membership that the rule does not own
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER"), (2, "ONCOG")]
    data = _repo(tmp_path, variants, labels, filters)

    hit, _ = residue.collisions(data)
    assert sorted(hit.POSITION) == [2]
    residue._remove(data, hit)
    fv = pd.read_csv(os.path.join(data, "CANCER", "variant_filter_variant.csv"))
    assert (fv.FILTER_CODE == "MSK_PASSENGER").sum() == 0
    assert (fv.FILTER_CODE == "ONCOG").sum() == 1, "ONCOG is not a negative panel"


def test_a_label_row_with_no_variant_csv_row_is_an_error_not_an_exemption(tmp_path):
    variants = [_variant(17, 1, "TP53", "R", 273, "C"),
                _variant(17, 2, "TP53", "R", 273, "H"),
                _variant(17, 3, "TP53", "R", 273, "L")]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0), (3, "MSK_PASSENGER", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER"), (3, "MSK_PASSENGER")]
    data = _repo(tmp_path, variants, labels, filters, omit_from_variant_csv=(3,))

    with pytest.raises(residue.CurationError, match="no variant.csv row"):
        residue.collisions(data)


def test_a_blank_amino_acid_annotation_is_an_error(tmp_path):
    # a blank collapses every row of a gene onto the same residue key, which
    # would make unrelated variants collide
    variants = [_variant(17, 1, "TP53", "", "", "C"),
                _variant(17, 2, "TP53", "", "", "H")]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER")]
    data = _repo(tmp_path, variants, labels, filters)

    with pytest.raises(residue.CurationError, match="blank"):
        residue.collisions(data)


def test_remove_refuses_to_leave_orphan_score_rows_behind(tmp_path):
    """A key that does not match must fail loudly, not remove nothing and exit 0."""
    variants = [_variant(17, 1, "TP53", "R", 273, "C"),
                _variant(17, 2, "TP53", "R", 273, "H")]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER")]
    data = _repo(tmp_path, variants, labels, filters,
                 float_position_in=("variant_effect_score.csv",))

    hit, _ = residue.collisions(data)
    assert len(hit) == 1
    residue._remove(data, hit)
    sco = pd.read_csv(os.path.join(data, "CANCER", "variant_effect_score.csv"))
    lab = pd.read_csv(os.path.join(data, "CANCER", "variant_effect_label.csv"))
    assert set(sco.POSITION.astype(int)) <= set(lab.POSITION.astype(int)), \
        "every score row must still have a label row"


def test_running_again_on_an_already_cleaned_repository_is_a_no_op(tmp_path):
    """The rule has to be safe to re-run: the database it patches is patched in place."""
    variants = [_variant(17, 1, "TP53", "R", 273, "C"),
                _variant(17, 2, "TP53", "R", 273, "H")]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER")]
    data = _repo(tmp_path, variants, labels, filters)

    hit, _ = residue.collisions(data)
    residue._remove(data, hit)
    before = {n: open(os.path.join(data, "CANCER", n)).read()
              for n in ["variant_effect_label.csv", "variant_effect_score.csv",
                        "variant_filter_variant.csv"]}

    again, _ = residue.collisions(data)
    assert again.empty
    residue._remove(data, again)
    after = {n: open(os.path.join(data, "CANCER", n)).read() for n in before}
    assert after == before


def test_the_removed_variants_are_written_down(tmp_path):
    variants = [_variant(17, 1, "TP53", "R", 273, "C"),
                _variant(17, 2, "TP53", "R", 273, "H")]
    labels = [(1, "HOTSPOT", 1), (2, "MSK_PASSENGER", 0)]
    filters = [(1, "MSK_HOTSPOT"), (2, "MSK_PASSENGER")]
    data = _repo(tmp_path, variants, labels, filters)

    hit, _ = residue.collisions(data)
    out = tmp_path / "residue_removed.csv"
    residue.write_removed(hit, str(out))
    got = pd.read_csv(out)
    assert list(got.columns) == residue.REMOVED_COLUMNS
    assert got.POSITION.tolist() == [2]
    assert got.GENE_SYMBOL.tolist() == ["TP53"]
