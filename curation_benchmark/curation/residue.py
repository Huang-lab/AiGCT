"""Residue-level clean-up of the CANCER negatives, applied to the repository.

The MSK hotspot list records one allele per hotspot residue. Other alleles at
the same residue can sit in a passenger list, so one residue carries both a
positive and a negative label (TP53 R273C hotspot / R273H passenger; PIK3CA
M1004I, the same protein change from two codons, on both sides). The
genomic variant-level overlap removal (`overlap.py`) cannot see these.

`patch` works on the released repository tables, after overlap removal, with
the one amino-acid annotation per variant that `variant.csv` holds:

1. Every MSK_PASSENGER or TCGA_PASSENGER variant whose residue (gene,
   reference amino acid, position) carries a positive CANCER variant is
   removed from the task's label, score and filter tables. 31 MSK and 1 TCGA
   in the released database. The AlphaMissense benchmark (ALPHA_NEG) is left
   as published, although Data S6 of Cheng et al. 2023 itself has three such
   residues (SF3B1 K666, TP53 G244, TP53 G262); a variant that is in ALPHA_NEG
   and in a passenger panel at once is therefore exempt (PROTECTED_FILTERS),
   and no ALPHA_NEG membership is ever deleted.
   The variants taken out are written to data/CANCER/residue_removed.csv, so
   the clean-up can still be checked after the tables have been rewritten.
2. TCGA_PASSENGER is a random 5,000 from a pool (the 5,909 of a random 6,000
   with a dbNSFP record). It is brought back to 5,000 by drawing from the
   pool variants that were not drawn and are eligible (not on a positive
   residue, not already in the task). A uniform draw from those equals
   excluding ineligible variants first and then sampling 5,000, so no bias is
   introduced. The new rows are built with the loader's own column mapping
   (`aigct.etl.repo_loader`), which is first checked to reproduce the released
   rows of the drawn TCGA variants exactly.

The shared variant.csv only gains rows for added variants; nothing is
deleted from it.

usage: python -m curation.residue <repo root> <TCGA pool csv> <TCGA drawn list> [--seed 18] [--dry-run]
  <repo root>       folder holding data/ (variant.csv, CANCER/...); modified in place
  <TCGA pool csv>   dbNSFP annotation of data/annotation/TCGA_passenger_hg19_annotation_rd6000.txt
  <TCGA drawn list> data/annotation/TCGA_passenger_hg19_annotation_rd5000.txt
"""
import argparse
import os

import numpy as np
import pandas as pd

KEY = ["GENOME_ASSEMBLY", "CHROMOSOME", "POSITION",
       "REFERENCE_NUCLEOTIDE", "ALTERNATE_NUCLEOTIDE"]
NEGATIVE_FILTERS = ["MSK_PASSENGER", "TCGA_PASSENGER"]
# Panels that stay exactly as their source study published them. A variant that
# is a member of one of these is exempt from the residue rule even when it is
# also an MSK or TCGA passenger: ALPHA_NEG overlaps MSK_PASSENGER in 20 variants
# and TCGA_PASSENGER in 2, so without the exemption the rule can shrink an
# external benchmark that both the README and this module promise to leave alone.
PROTECTED_FILTERS = ["ALPHA_NEG"]
TCGA_TARGET = 5000


class CurationError(RuntimeError):
    """A table did not change the way the residue rule requires."""


def _read(path):
    t = pd.read_csv(path, dtype={"CHROMOSOME": str}, keep_default_na=False, low_memory=False)
    if "POSITION" in t:
        t["POSITION"] = t.POSITION.astype(int)
    return t


def _residue(df, gene="GENE_SYMBOL", ref="REFERENCE_AMINO_ACID", pos="AMINO_ACID_POSITION"):
    return df[gene].astype(str) + ":" + df[ref].astype(str) + df[pos].astype(str)


def _key_strings(df):
    # agg(axis=1) over an empty frame gives back a frame, not a series, and every
    # caller here wants a series it can call .isin() on
    if len(df) == 0:
        return pd.Series([], dtype="object", index=df.index)
    return df[KEY].astype(str).agg("_".join, axis=1)


def collisions(data):
    """Negatives in NEGATIVE_FILTERS that sit on the residue of a positive.

    Every CANCER label row must have an amino-acid annotation in variant.csv.
    A row without one has no residue, so it would be exempt from the rule
    without anybody noticing; that is an error, not a silent pass.
    """
    task = os.path.join(data, "CANCER")
    lab = _read(os.path.join(task, "variant_effect_label.csv"))
    fv = _read(os.path.join(task, "variant_filter_variant.csv"))
    var = _read(os.path.join(data, "variant.csv"))
    n_lab = len(lab)
    lab = lab.merge(var[KEY + ["GENE_SYMBOL", "REFERENCE_AMINO_ACID",
                               "AMINO_ACID_POSITION", "ALTERNATE_AMINO_ACID"]],
                    on=KEY, how="left", indicator=True)
    missing = lab[lab._merge != "both"]
    if len(missing):
        raise CurationError(
            f"{len(missing)} of {n_lab} CANCER label rows have no variant.csv row, so they "
            f"carry no residue and would silently escape the rule; first: "
            f"{missing[KEY].head(3).to_dict('records')}")
    if len(lab) != n_lab:
        raise CurationError(
            f"variant.csv is not unique on {KEY}: the label table grew from {n_lab} to {len(lab)} "
            f"rows on the join, which would multiply the rows the rule removes")
    lab = lab.drop(columns="_merge")
    blank = lab[(lab.GENE_SYMBOL.astype(str).str.strip() == "")
                | (lab.REFERENCE_AMINO_ACID.astype(str).str.strip() == "")
                | (lab.AMINO_ACID_POSITION.astype(str).str.strip() == "")]
    if len(blank):
        raise CurationError(
            f"{len(blank)} CANCER label rows have a blank gene, reference amino acid or amino-acid "
            f"position; a blank collapses every such row in a gene onto one residue key")
    lab["RESIDUE"] = _residue(lab)
    pos_res = set(lab[lab.BINARY_LABEL.astype(int) == 1].RESIDUE)
    neg = lab[(lab.BINARY_LABEL.astype(int) == 0) & lab.RESIDUE.isin(pos_res)]
    members = fv[fv.FILTER_CODE.isin(NEGATIVE_FILTERS)][KEY].drop_duplicates()
    hit = neg.merge(members, on=KEY)
    protected = set(_key_strings(fv[fv.FILTER_CODE.isin(PROTECTED_FILTERS)]))
    keep = ~_key_strings(hit).isin(protected)
    if (~keep).any():
        for _, r in hit[~keep].iterrows():
            print(f"  exempt, member of {'/'.join(PROTECTED_FILTERS)}: "
                  f"{r.GENE_SYMBOL} p.{r.REFERENCE_AMINO_ACID}"
                  f"{r.AMINO_ACID_POSITION}{r.ALTERNATE_AMINO_ACID}")
    return hit[keep].reset_index(drop=True), pos_res


def _remove(data, drop):
    """Drop the flagged variants from the task tables, and check that it happened.

    Two things the unchecked version got wrong.  The filter table was matched on
    the variant key alone, so a variant that also sat in a panel outside
    NEGATIVE_FILTERS lost that membership too.  And the row counts were printed
    but never read, so a key that did not match (POSITION written as a float in
    one table, say) removed nothing, left orphan score rows behind, and still
    exited 0.
    """
    task = os.path.join(data, "CANCER")
    want = set(_key_strings(drop))
    removed = {}
    for name in ["variant_effect_label.csv", "variant_effect_score.csv",
                 "variant_filter_variant.csv"]:
        path = os.path.join(task, name)
        t = pd.read_csv(path, dtype={"CHROMOSOME": str}, keep_default_na=False, low_memory=False)
        if "POSITION" in t:
            t["POSITION"] = t.POSITION.astype("int64")
        hit = _key_strings(t).isin(want)
        if name == "variant_filter_variant.csv":
            # never take a variant out of a panel the rule is not allowed to touch
            hit &= t.FILTER_CODE.isin(NEGATIVE_FILTERS)
        t[~hit].to_csv(path, index=False)
        removed[name] = int(hit.sum())
        print(f"  {name}: removed {removed[name]} rows")

    if removed["variant_effect_label.csv"] != len(drop):
        raise CurationError(
            f"variant_effect_label.csv lost {removed['variant_effect_label.csv']} rows but "
            f"{len(drop)} variants were flagged; the key did not match")
    for name in ["variant_effect_label.csv", "variant_effect_score.csv"]:
        t = pd.read_csv(os.path.join(task, name), dtype={"CHROMOSOME": str},
                        keep_default_na=False, low_memory=False)
        if "POSITION" in t:
            t["POSITION"] = t.POSITION.astype("int64")
        left = int(_key_strings(t).isin(want).sum())
        if left:
            raise CurationError(f"{name} still holds {left} rows for removed variants")
    fv = pd.read_csv(os.path.join(task, "variant_filter_variant.csv"),
                     dtype={"CHROMOSOME": str}, keep_default_na=False, low_memory=False)
    fv["POSITION"] = fv.POSITION.astype("int64")
    left = fv[_key_strings(fv).isin(want) & fv.FILTER_CODE.isin(NEGATIVE_FILTERS)]
    if len(left):
        raise CurationError(
            f"variant_filter_variant.csv still holds {len(left)} negative-panel rows "
            f"for removed variants")
    return removed


def _to_repo(df, data):
    """Pool rows -> repository rows, with the loader's column mapping."""
    from aigct.etl.repo_loader import COLUMN_NAME_MAP, VEP_COLUMN_LIST

    d = df.replace(".", np.nan).rename(columns={"#chr": "chr", "pos(1-based)": "pos",
                                                "hg19_pos(1-based)": "hg19_pos",
                                                "hg18_pos(1-based)": "hg18_pos"})
    d = d.rename(columns=COLUMN_NAME_MAP)
    d["GENOME_ASSEMBLY"] = "hg38"
    d["POSITION"] = d.POSITION.astype(int)
    d["LABEL_SOURCE"], d["RAW_LABEL"], d["BINARY_LABEL"] = "TCGA_PASSENGER", np.nan, 0
    d["PRIOR_GENOME_ASSEMBLY"] = d.PRIOR_CHROMOSOME.notna().map({True: "hg19", False: np.nan})
    d["PRIOR_PRIOR_GENOME_ASSEMBLY"] = d.PRIOR_PRIOR_CHROMOSOME.notna().map({True: "hg18", False: np.nan})
    d["ALLELE_FREQUENCY"], d["ALLELE_FREQUENCY_SOURCE"] = np.nan, np.nan
    registered = set(_read(os.path.join(data, "variant_effect_source.csv")).CODE)
    scores = []
    for vc in VEP_COLUMN_LIST:
        if vc["raw_score"] not in d.columns or vc["CODE"] not in registered:
            continue
        s = d[d[vc["rank_score"]].notna()]
        scores.append(s[KEY].assign(SCORE_SOURCE=vc["CODE"],
                                    RAW_SCORE=s[vc["raw_score"]].astype(float),
                                    RANK_SCORE=s[vc["rank_score"]].astype(float)))
    scores = pd.concat(scores).drop_duplicates()
    # as the loader: a (variant, source) pair with two different values is dropped
    scores = scores[~scores.duplicated(KEY + ["SCORE_SOURCE"], keep=False)]
    return d, scores


def _check_mapping(data, pool, drawn_keys):
    """The mapping must reproduce the released score rows of the drawn TCGA variants."""
    task = os.path.join(data, "CANCER")
    lab = _read(os.path.join(task, "variant_effect_label.csv"))
    sco = _read(os.path.join(task, "variant_effect_score.csv"))
    tcga = lab[lab.LABEL_SOURCE == "TCGA_PASSENGER"][KEY]
    _, chk = _to_repo(pool[pool.H19.isin(drawn_keys)], data)
    chk, ref = chk.merge(tcga, on=KEY), sco.merge(tcga, on=KEY)
    for c in ["RAW_SCORE", "RANK_SCORE"]:
        ref[c] = pd.to_numeric(ref[c])
    j = chk.merge(ref, on=KEY + ["SCORE_SOURCE"], how="outer", suffixes=("_new", "_db"),
                  indicator=True)
    both = j[j._merge == "both"]
    bad = sum((~np.isclose(both[f"{c}_new"], both[f"{c}_db"], atol=1e-9, equal_nan=True)).sum()
              for c in ["RAW_SCORE", "RANK_SCORE"])
    extra = int((j._merge != "both").sum())
    print(f"  mapping check: {len(both)} released score rows reproduced, "
          f"{extra} unmatched, {bad} value mismatches")
    assert extra == 0 and bad == 0, "loader mapping does not reproduce the released rows"


def eligible_top_up(pool, drawn_keys, in_task, pos_res):
    """The undrawn pool variants that may replace a removed TCGA passenger.

    Separate from top_up_tcga so a test can exercise this code rather than a
    copy of it: eligibility is the part of the draw that decides whether the
    replacement set is still a uniform sample.
    """
    cand = pool[~pool.H19.isin(drawn_keys)].copy()
    cand["H38"] = cand["#chr"] + "_" + cand["pos(1-based)"] + "_" + cand.ref + "_" + cand.alt
    on_res = _residue(cand, "genename", "aaref", "aapos").isin(pos_res)
    already = cand.H38.isin(in_task)
    elig = cand[~on_res & ~already]
    # text order first, so the seeded draw does not depend on the pool's row order
    elig = elig.sort_values(["#chr", "pos(1-based)", "ref", "alt"])
    print(f"  pool {len(pool)}, undrawn {len(cand)}, on a positive residue {int(on_res.sum())}, "
          f"already in task {int(already.sum())}, eligible {len(elig)}")
    return elig


def draw_top_up(pool, drawn_keys, in_task, pos_res, need, seed):
    elig = eligible_top_up(pool, drawn_keys, in_task, pos_res)
    if len(elig) < need:
        raise CurationError(f"only {len(elig)} eligible pool variants for {need} replacements")
    return elig.sample(need, random_state=seed)


def top_up_tcga(data, pool_path, drawn_path, pos_res, seed, dry_run):
    task = os.path.join(data, "CANCER")
    fv = _read(os.path.join(task, "variant_filter_variant.csv"))
    have = int((fv.FILTER_CODE == "TCGA_PASSENGER").sum())
    need = TCGA_TARGET - have
    print(f"TCGA_PASSENGER: {have} in filter, target {TCGA_TARGET}")
    if need <= 0:
        return
    pool = pd.read_csv(pool_path, dtype=str, low_memory=False)
    pool["H19"] = pool["hg19_chr"] + "_" + pool["hg19_pos(1-based)"] + "_" + pool.ref + "_" + pool.alt
    pool = pool.drop_duplicates("H19")
    drawn = pd.read_csv(drawn_path, sep=r"\s+", header=None, names=["c", "p", "r", "a"], dtype=str)
    drawn_keys = set(drawn.c + "_" + drawn.p + "_" + drawn.r + "_" + drawn.a)
    assert pool.H19.isin(drawn_keys).sum() == len(drawn_keys), "drawn list not inside the pool"
    _check_mapping(data, pool, drawn_keys)

    lab = _read(os.path.join(task, "variant_effect_label.csv"))
    in_task = set(lab[KEY[1:]].astype(str).agg("_".join, axis=1))
    pick = draw_top_up(pool, drawn_keys, in_task, pos_res, need, seed)
    for _, p in pick.iterrows():
        print(f"  seed {seed} draws {p.H38} (hg19 {p.H19}) {p.genename} p.{p.aaref}{p.aapos}{p.aaalt}")
    if dry_run:
        return
    rows, scores = _to_repo(pick, data)
    from aigct.repository import TABLE_DEFS
    adds = [("variant_effect_label.csv", rows[TABLE_DEFS["VARIANT_EFFECT_LABEL"].columns]),
            ("variant_effect_score.csv", scores),
            ("variant_filter_variant.csv", rows[KEY].assign(FILTER_CODE="TCGA_PASSENGER")[fv.columns])]
    for name, t in adds:
        with open(os.path.join(task, name), "a", encoding="utf-8", newline="") as f:
            t.to_csv(f, header=False, index=False)
        print(f"  {name}: added {len(t)} rows")
    var = _read(os.path.join(data, "variant.csv"))
    new = rows.merge(var[KEY], on=KEY, how="left", indicator=True)
    new = new[new._merge == "left_only"]
    with open(os.path.join(data, "variant.csv"), "a", encoding="utf-8", newline="") as f:
        new[TABLE_DEFS["VARIANT"].columns].to_csv(f, header=False, index=False)
    print(f"  variant.csv: added {len(new)} rows")


REMOVED_COLUMNS = KEY + ["LABEL_SOURCE", "GENE_SYMBOL", "REFERENCE_AMINO_ACID",
                         "AMINO_ACID_POSITION", "ALTERNATE_AMINO_ACID"]


def write_removed(hit, path):
    """Record which variants the rule took out.

    Once the rule has run, the database no longer holds the rows it removed, so
    without this file the clean-up cannot be checked or undone by anyone who
    did not keep the pre-patch copy.
    """
    hit.sort_values(["GENE_SYMBOL", "AMINO_ACID_POSITION"])[REMOVED_COLUMNS].to_csv(
        path, index=False)
    print(f"  removal list written to {path}")


def patch(root, pool_path, drawn_path, seed=18, dry_run=False, removed_path=None):
    data = os.path.join(root, "data")
    hit, pos_res = collisions(data)
    print(f"negatives on a positive residue: {len(hit)}")
    for code, n in hit.LABEL_SOURCE.value_counts().items():
        print(f"  {code}: {int(n)}")
    for _, r in hit.sort_values(["GENE_SYMBOL", "AMINO_ACID_POSITION"]).iterrows():
        print(f"    {r.LABEL_SOURCE:15s} {r.GENE_SYMBOL} p.{r.REFERENCE_AMINO_ACID}"
              f"{r.AMINO_ACID_POSITION}{r.ALTERNATE_AMINO_ACID}")
    write_removed(hit, removed_path or os.path.join(data, "CANCER", "residue_removed.csv"))
    if not dry_run:
        _remove(data, hit)
    top_up_tcga(data, pool_path, drawn_path, pos_res, seed, dry_run)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("pool")
    ap.add_argument("drawn")
    ap.add_argument("--seed", type=int, default=18)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--removed-path", default=None,
                    help="where to write the list of removed variants "
                         "(default data/CANCER/residue_removed.csv)")
    a = ap.parse_args()
    patch(a.root, a.pool, a.drawn, a.seed, a.dry_run, a.removed_path)
