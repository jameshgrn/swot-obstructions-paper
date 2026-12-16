"""Unique original-fragment length joined by height-ordered EU removals.

The metric contracts absent cuts before establishing the program baseline,
counts a fragment once after it joins another fragment, and includes whole
height ties. It does not determine regulatory free-flowing-river status.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
from numba import njit
from scipy import sparse
from scipy.sparse.csgraph import connected_components

# Stable indices in the full prepared scientific input, not row positions in
# the filtered public network table. All three connections are open before baseline.
EXCLUDED = {1961, 19902, 20381}

@njit(cache=False)
def find(parent, a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]
        a = parent[a]
    return a

@njit(cache=False)
def eu_cross(h, price, eligible, offsets, left, right, weights, target=25000.):
    """Contract absent cuts, reset fragment identity, then scan whole ties."""
    n = len(weights)
    parent = np.arange(n)
    mass = weights.copy()
    for u in range(len(h)):
        if not np.isfinite(h[u]):
            for k in range(offsets[u], offsets[u + 1]):
                a, b = find(parent, left[k]), find(parent, right[k])
                if a != b:
                    parent[b] = a; mass[a] += mass[b]
    # Every contracted component is ONE original pre-program fragment.
    size = np.ones(n, dtype=np.int64)
    take = np.flatnonzero(eligible & np.isfinite(h))
    order = take[np.argsort(h[take])]
    total = 0.; cost = 0.; cursor = 0
    while cursor < len(order):
        height = h[order[cursor]]
        stop = cursor + 1
        while stop < len(order) and h[order[stop]] == height: stop += 1
        preceding = total
        for u in order[cursor:stop]:
            cost += price[u]
            for k in range(offsets[u], offsets[u + 1]):
                a, b = find(parent, left[k]), find(parent, right[k])
                if a == b: continue
                before = (mass[a] if size[a] >= 2 else 0.) + (mass[b] if size[b] >= 2 else 0.)
                if size[a] < size[b]: a, b = b, a
                parent[b] = a; mass[a] += mass[b]; size[a] += size[b]
                total += mass[a] - before
        cursor = stop
        if total >= target:
            return np.array([height, cursor, cost, total, preceding])
    return np.array([np.nan, len(order), cost, total, total])

def crossing(w, fullheight, fullprice):
    ids = w["ids"]
    z = eu_cross(fullheight[ids], fullprice[ids], w["eligible"], w["offsets"],
                 w["left"], w["right"], w["weights"])
    assert np.isfinite(z[0]) and z[4] < 25000. <= z[3]
    return dict(world=w["world"], included_through_height_m=z[0], strict_cutoff_m=float(np.nextafter(z[0], np.inf)),
                units=int(z[1]), modeled_cost_usd_2020=z[2], joined_length_km=z[3], preceding_joined_length_km=z[4])

def contract(w,fullheight):
    """Independent connected-components baseline, with excluded rows removed."""
    h=fullheight[w["ids"]]
    absent=~np.isfinite(h)|np.isin(w["ids"],list(EXCLUDED))
    edgeunit=np.repeat(np.arange(len(h)),np.diff(w["offsets"]))
    take=absent[edgeunit]
    graph=sparse.coo_matrix((np.ones(int(take.sum())),(w["left"][take],w["right"][take])),shape=(len(w["weights"]),len(w["weights"]))).tocsr()
    n,labels=connected_components(graph,directed=False)
    weights=np.bincount(labels,weights=w["weights"],minlength=n)
    paid=np.flatnonzero(~absent);keep=(~absent)[edgeunit]
    offsets=np.r_[0,np.cumsum(np.diff(w["offsets"])[paid])].astype(np.int64)
    out=dict(world=w["world"],ids=w["ids"][paid],weights=weights,offsets=offsets,
        left=labels[w["left"][keep]],right=labels[w["right"][keep]],eligible=w["eligible"][paid],
        parent_fragment=labels,absent_ids=w["ids"][absent])
    assert not set(out["ids"])&EXCLUDED
    np.testing.assert_allclose(weights.sum(),w["weights"].sum(),rtol=0,atol=1e-7)
    return out

def traversal(w,selected):
    edgeunit=np.repeat(np.arange(len(w["ids"])),np.diff(w["offsets"]))
    keep=selected[edgeunit]
    graph=sparse.coo_matrix((np.ones(int(keep.sum())),(w["left"][keep],w["right"][keep])),shape=(len(w["weights"]),len(w["weights"]))).tocsr()
    n,labels=connected_components(graph,directed=False)
    sizes=np.bincount(labels,minlength=n)
    total=float(w["weights"][sizes[labels]>=2].sum())
    return total,labels,sizes

def load_prepared_worlds(input_folder):
    """Load the three concrete prepared EU metric worlds without geography work."""
    folder = Path(input_folder)
    with np.load(folder / "eu_sword_fragments.npz", allow_pickle=False) as z:
        eligible = z["eligible"].astype(bool)
        worlds = [dict(world="SWORD", ids=np.arange(len(eligible)),
                       weights=z["fragment_weights"], offsets=z["edge_offsets"].astype(np.int64),
                       left=z["edge_left"].astype(np.int64), right=z["edge_right"].astype(np.int64),
                       eligible=eligible)]
    with np.load(folder / "eu_mhv_component_weights.npz", allow_pickle=False) as clipped:
        for filename, name, field in [("mhv_sword_extent.npz", "MHV_SWORD_extent", "footprint"),
                                      ("mhv_full_basins.npz", "MHV_full_basins", "full")]:
            with np.load(folder / filename, allow_pickle=False) as z:
                ids = z["units"].astype(np.int64)
                worlds.append(dict(world=name, ids=ids, weights=clipped[field],
                                   offsets=np.arange(len(ids)+1), left=z["edge_left"].astype(np.int64),
                                   right=z["edge_right"].astype(np.int64), eligible=eligible[ids]))
    return worlds
