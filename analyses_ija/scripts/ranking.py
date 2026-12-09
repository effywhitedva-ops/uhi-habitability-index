"""Facility-specific per-draw ranks (copied definition, not the official script).

Why copy the definition: analysis/topN_membership_v61.py asserts bit-identity
against the released CSVs and cannot be pointed at a spliced score matrix. The
ranking rule itself is the published one: split transiting==1 (JWST) vs 0 (ELT)
before ranking each draw; dead scores (UHI==0) get rank n_pos+1 and never count
toward P(top 10).
"""
import numpy as np
import pandas as pd


def ranks_from_matrix(M, rows=None):
    """M has shape (n_planets, n_draws). Return ranks, P(top 10), median rank.

    Ties are broken by a stable argsort, as in official finalize.
    If `rows` is given, only those row indices are ranked (and only those
    ranks are returned, in the same order as `rows`). Rows that are zero in
    every draw never enter a top-10 and do not change the ranks of the others,
    so splice_and_score may drop them for speed. The definition is unchanged.
    """
    if rows is not None:
        M = M[np.asarray(rows)]
    npos = (M > 0).sum(0)
    order = np.argsort(-M, axis=0, kind="stable")
    rk = np.empty_like(order)
    np.put_along_axis(
        rk, order,
        np.arange(1, M.shape[0] + 1)[:, None].repeat(M.shape[1], 1),
        axis=0,
    )
    alive = M > 0
    rk_eff = np.where(alive, rk, npos[None, :] + 1)
    p_top10 = (alive & (rk <= 10)).mean(1)
    rank_med = np.median(rk_eff, 1)
    return rk_eff, p_top10, rank_med


def facility_ranks(draws_dict, planets, transiting, rel_csv):
    """Build a JWST/ELT table from a rocky draws dict keyed by visit index."""
    idx = np.array(sorted(draws_dict))
    M = np.vstack([draws_dict[i] for i in idx])
    pl = np.asarray(planets)[idx]
    tr = np.asarray(transiting)[idx]
    rel = rel_csv.set_index("planet")
    rows = []
    for fac, fv in (("JWST", 1), ("ELT", 0)):
        sel = tr == fv
        Mf, pf = M[sel], pl[sel]
        _, p10, rmed = ranks_from_matrix(Mf)
        sub = rel.loc[pf]
        df = pd.DataFrame({
            "facility": fac,
            "planet": pf,
            "UHI_rank": sub.UHI_rank.values,
            "P_alive": sub.P_alive.values,
            "P_top10_fac": p10,
            "rank_med_fac": rmed,
        })
        df = df.sort_values("UHI_rank", ascending=False).reset_index(drop=True)
        df["nominal_pos"] = np.arange(1, len(df) + 1)
        rows.append(df)
    return pd.concat(rows, ignore_index=True)


def splice_and_score(M, names, planet, new_scores):
    """Replace one planet's score vector and recompute its P(top 10) and median rank.

    Other planets whose baseline (and therefore also spliced) scores are all
    zero cannot occupy a top-10 slot, so they are omitted from the argsort.
    The target is always kept, even if its new scores are all zero.
    """
    names = np.asarray(names)
    hit = np.where(names == planet)[0]
    if len(hit) != 1:
        raise ValueError(f"{planet} appears {len(hit)} times in the facility matrix")
    i = int(hit[0])
    live = (M > 0).any(axis=1)
    live[i] = True
    rows = np.where(live)[0]
    M2 = M[rows].copy()
    # Index of the target inside the reduced matrix.
    j = int(np.where(rows == i)[0][0])
    M2[j, :] = new_scores
    _, p10, rmed = ranks_from_matrix(M2)
    return float(p10[j]), float(rmed[j])
