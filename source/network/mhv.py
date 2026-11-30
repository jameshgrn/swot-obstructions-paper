"""MERIT Hydro Vector graph calculations using fixed obstruction positions."""
from __future__ import annotations
import numpy as np
import pandas as pd
import numba
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from .graph import NetworkEngine

@numba.njit(cache=False)
def collapse(n, left, right):
    parent = np.arange(n, dtype=np.int64)
    size = np.ones(n, dtype=np.int64)
    for k in range(len(left)):
        a, b = left[k], right[k]
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        while parent[b] != b:
            parent[b] = parent[parent[b]]
            b = parent[b]
        if a != b:
            if size[a] < size[b]:
                a, b = b, a
            parent[b] = a
            size[a] += size[b]
    for i in range(n):
        a = i
        while parent[a] != a:
            a = parent[a]
        parent[i] = a
    return parent

def native_graph(links, positions):
    """Split native links at fixed barriers, preserving zero-mass routing."""
    assert np.array_equal(links.link_index, np.arange(len(links)))
    roots_with_barriers = positions.root_link_index.to_numpy(np.int64)
    keep = links.touched_by_SWORD.to_numpy(bool) | np.isin(links.root_link_index, roots_with_barriers)
    chosen = links.loc[keep]
    ids = chosen.link_index.to_numpy(np.int64)
    nlink = len(links)
    cut_count = np.bincount(positions.link_index.to_numpy(np.int64), minlength=nlink)
    nseg = 1 + cut_count[ids]
    first = np.full(nlink, -1, dtype=np.int64)
    first[ids] = np.r_[0, np.cumsum(nseg)[:-1]]
    last = np.full(nlink, -1, dtype=np.int64)
    last[ids] = first[ids] + nseg - 1
    total = int(nseg.sum())
    seg_start = np.zeros(total, dtype=float)
    seg_end = np.repeat(chosen.length_geodesic_km.to_numpy(float), nseg)
    sorted_pos = positions.sort_values(["link_index", "station_from_downstream_km", "hydraulic_unit_id"])
    local_order = sorted_pos.groupby("link_index").cumcount().to_numpy(np.int64)
    left = first[sorted_pos.link_index.to_numpy(np.int64)] + local_order
    right = left + 1
    station = sorted_pos.station_from_downstream_km.to_numpy(float)
    length = links.length_geodesic_km.to_numpy(float)[sorted_pos.link_index.to_numpy(np.int64)]
    assert ((station >= -1e-8) & (station <= length + 1e-8)).all()
    station = np.clip(station, 0, length)
    seg_end[left] = station
    seg_start[right] = station
    full_mass = seg_end - seg_start
    lower = np.repeat(chosen.footprint_lower_km.to_numpy(float), nseg)
    upper = np.repeat(chosen.footprint_upper_km.to_numpy(float), nseg)
    footprint_mass = np.maximum(0, np.minimum(seg_end, upper) - np.maximum(seg_start, lower))
    roots, local_system = np.unique(chosen.root_link_index, return_inverse=True)
    system = np.repeat(local_system.astype(np.int64), nseg)
    down = links.down_link_index.to_numpy(np.int64)
    connected = ids[(down[ids] >= 0) & keep[np.maximum(down[ids], 0)]]
    always_left = first[connected]
    always_right = last[down[connected]]
    representatives = collapse(total, always_left, always_right)
    unique, component = np.unique(representatives, return_inverse=True)
    comp_system = system[unique]
    assert np.array_equal(comp_system[component], system)
    # Engines use hydraulic-unit order. Spatial order only defines segments.
    order = np.argsort(sorted_pos.hydraulic_unit_id.to_numpy(np.int64))
    unit_ids = sorted_pos.hydraulic_unit_id.to_numpy(np.int64)[order]
    edges = np.column_stack([left[order], right[order]])
    members = [np.array([i], dtype=np.int64) for i in range(len(unit_ids))]
    engines, oracle = {}, {}
    for name, mass in (("MHV_SWORD_footprint", footprint_mass), ("MHV_full_tributaries", full_mass)):
        cmass = np.bincount(component, weights=mass, minlength=len(unique))
        slength = np.bincount(system, weights=mass, minlength=len(roots))
        # A single matched point can yield a zero-length minimal subtree.
        # Such systems have exactly zero mass. A harmless denominator of one
        # avoids 0/0 while preserving their zero contribution and barrier count.
        denominator = np.where(slength > 0, slength, 1.0)
        engines[name] = NetworkEngine(members, np.arange(len(unit_ids)+1), np.arange(len(unit_ids)), cmass, comp_system, denominator, float(mass.sum()), component[edges[:,0]], component[edges[:,1]])
        oracle[name] = {"mass":mass, "system":system, "system_length":slength, "always_left":always_left, "always_right":always_right, "edges":edges, "units":unit_ids, "roots":roots}
    np.testing.assert_allclose(full_mass.sum(), chosen.length_geodesic_km.sum(), rtol=1e-13, atol=1e-6)
    np.testing.assert_allclose(footprint_mass.sum(), (chosen.footprint_upper_km-chosen.footprint_lower_km).sum(), rtol=1e-13, atol=1e-6)
    return engines, oracle

def independent_dci(data, opened):
    """Independent SciPy graph traversal on uncollapsed native segments."""
    active = data["edges"][opened]
    left = np.r_[data["always_left"], active[:,0]]
    right = np.r_[data["always_right"], active[:,1]]
    n = len(data["mass"])
    graph = sparse.coo_matrix((np.ones(len(left), dtype=np.int8), (left, right)), shape=(n,n)).tocsr()
    count, component = connected_components(graph, directed=False)
    cmass = np.bincount(component, weights=data["mass"], minlength=count)
    representative = np.full(count, n, dtype=np.int64)
    np.minimum.at(representative, component, np.arange(n))
    system = data["system"][representative]
    assert np.array_equal(system[component], data["system"])
    use = cmass > 0
    return float(np.sum(cmass[use]**2 / data["system_length"][system[use]]) / data["mass"].sum())

def load_engine(p):
    a = np.load(p)
    n = len(a["units"])
    e = NetworkEngine([np.array([i], dtype=np.int64) for i in range(n)], np.arange(n+1), np.arange(n), a["component_mass"], a["component_system"], a["system_length"], float(a["total_length"]), a["edge_left"], a["edge_right"])
    return e, a["units"]
