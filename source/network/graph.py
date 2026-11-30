"""Grouped-edge physical-connectivity kernel for the scientific source archive.

The ordinary processed-input workflow uses analysis/connectivity.py. This
array-based engine is retained for the uncertainty and alternative-hydrography
algorithms below. Construct it explicitly from prepared arrays; importing this
module does not load data or run simulations.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from numba import njit

@dataclass
class Scenario:
    excluded_composites: frozenset[int]
    included_n: int
    base_gain: float
    all_open_gain: float
    heads: np.ndarray
    low_gain_after: np.ndarray
    low_count_after: np.ndarray
    high_gain_from: np.ndarray

@njit
def uf_find(parent: np.ndarray, value: int) -> int:
    root = value
    while parent[root] != root:
        root = parent[root]
    while parent[value] != value:
        nxt = parent[value]
        parent[value] = root
        value = nxt
    return root

@njit
def uf_add(
    parent: np.ndarray,
    mass: np.ndarray,
    component_system: np.ndarray,
    system_length: np.ndarray,
    total_length: float,
    edge_left: np.ndarray,
    edge_right: np.ndarray,
    element_id: int,
) -> float:
    left = uf_find(parent, edge_left[element_id])
    right = uf_find(parent, edge_right[element_id])
    if left == right:
        return 0.0
    system = component_system[left]
    contribution = 2.0 * mass[left] * mass[right] / system_length[system] / total_length
    if mass[left] < mass[right]:
        swap = left
        left = right
        right = swap
    parent[right] = left
    mass[left] += mass[right]
    return contribution

@njit
def graph_curves(
    heads: np.ndarray,
    member_offsets: np.ndarray,
    member_elements: np.ndarray,
    component_mass: np.ndarray,
    component_system: np.ndarray,
    system_length: np.ndarray,
    total_length: float,
    edge_left: np.ndarray,
    edge_right: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
    n_components = len(component_mass)
    parent = np.arange(n_components, dtype=np.int64)
    mass = component_mass.copy()
    base_gain = 0.0
    included_count = 0
    for unit in range(len(heads)):
        if np.isfinite(heads[unit]):
            included_count += 1
        else:
            for cursor in range(member_offsets[unit], member_offsets[unit + 1]):
                base_gain += uf_add(
                    parent,
                    mass,
                    component_system,
                    system_length,
                    total_length,
                    edge_left,
                    edge_right,
                    member_elements[cursor],
                )

    included = np.empty(included_count, dtype=np.int64)
    cursor = 0
    for unit in range(len(heads)):
        if np.isfinite(heads[unit]):
            included[cursor] = unit
            cursor += 1
    order_local = np.argsort(heads[included])
    order = included[order_local]

    parent_low = parent.copy()
    mass_low = mass.copy()
    unique_heads = np.empty(included_count, dtype=np.float64)
    low_gain = np.empty(included_count, dtype=np.float64)
    low_count = np.empty(included_count, dtype=np.int64)
    groups = 0
    cumulative = 0.0
    cursor = 0
    while cursor < included_count:
        head = heads[order[cursor]]
        stop = cursor
        while stop < included_count and heads[order[stop]] == head:
            unit = order[stop]
            for edge_cursor in range(member_offsets[unit], member_offsets[unit + 1]):
                cumulative += uf_add(
                    parent_low,
                    mass_low,
                    component_system,
                    system_length,
                    total_length,
                    edge_left,
                    edge_right,
                    member_elements[edge_cursor],
                )
            stop += 1
        unique_heads[groups] = head
        low_gain[groups] = cumulative
        low_count[groups] = stop
        groups += 1
        cursor = stop

    parent_high = parent.copy()
    mass_high = mass.copy()
    high_gain = np.empty(groups, dtype=np.float64)
    cumulative = 0.0
    group_index = groups - 1
    cursor = included_count - 1
    while cursor >= 0:
        head = heads[order[cursor]]
        stop = cursor
        while stop >= 0 and heads[order[stop]] == head:
            unit = order[stop]
            for edge_cursor in range(member_offsets[unit], member_offsets[unit + 1]):
                cumulative += uf_add(
                    parent_high,
                    mass_high,
                    component_system,
                    system_length,
                    total_length,
                    edge_left,
                    edge_right,
                    member_elements[edge_cursor],
                )
            stop -= 1
        high_gain[group_index] = cumulative
        group_index -= 1
        cursor = stop

    all_open_gain = low_gain[groups - 1] if groups else 0.0
    return (
        unique_heads[:groups],
        low_gain[:groups],
        low_count[:groups],
        high_gain[:groups],
        base_gain,
        all_open_gain,
    )

@dataclass
class NetworkEngine:
    unit_members: list[np.ndarray]
    member_offsets: np.ndarray
    member_elements: np.ndarray
    component_mass: np.ndarray
    component_system: np.ndarray
    system_length: np.ndarray
    total_length: float
    edge_left: np.ndarray
    edge_right: np.ndarray

    def scenario(self, heads: np.ndarray) -> Scenario:
        unique_heads, low_gain, low_count, high_gain, base_gain, all_open_gain = graph_curves(heads.astype(float), self.member_offsets, self.member_elements, self.component_mass, self.component_system, self.system_length, self.total_length, self.edge_left, self.edge_right)
        excluded = frozenset(np.flatnonzero(~np.isfinite(heads)).astype(int).tolist())
        return Scenario(excluded_composites=excluded, included_n=int(np.isfinite(heads).sum()), base_gain=float(base_gain), all_open_gain=float(all_open_gain), heads=unique_heads, low_gain_after=low_gain, low_count_after=low_count, high_gain_from=high_gain)
