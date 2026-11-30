"""River-length-weighted DCI changes on the processed, fixed river graph.

Opening a connection joins physical river fragments. A union of lengths a and b
adds 2*a*b/(system_length*global_length) to global DCI. Connections that close a
cycle add no further gain. Zero-length routing components retain their topology.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


class UnionFind:
    def __init__(self, lengths, systems, system_lengths):
        self.parent = np.arange(len(lengths))
        self.mass = np.asarray(lengths, dtype=float).copy()
        self.systems = systems
        self.system_lengths = system_lengths
        self.global_length = float(system_lengths.sum())

    def copy(self):
        other = UnionFind(self.mass, self.systems, self.system_lengths)
        other.parent = self.parent.copy()
        return other

    def root(self, index):
        while self.parent[index] != index:
            self.parent[index] = self.parent[self.parent[index]]
            index = self.parent[index]
        return index

    def open(self, left, right):
        left, right = self.root(left), self.root(right)
        if left == right:
            return 0.0
        system = self.systems[left]
        if system != self.systems[right]:
            raise ValueError("A connection crosses river systems")
        gain = 2 * self.mass[left] * self.mass[right] / self.system_lengths[system] / self.global_length
        if self.mass[left] < self.mass[right]:
            left, right = right, left
        self.parent[right] = left
        self.mass[left] += self.mass[right]
        return gain


class RiverNetwork:
    def __init__(self, folder: Path, obstructions: pd.DataFrame):
        connections = pd.read_csv(folder / "connections.csv", dtype={"obstruction_id": str}, keep_default_na=False)
        edges = pd.read_csv(folder / "edges.csv").sort_values("edge_id")
        fragments = pd.read_csv(folder / "fragments.csv").sort_values("fragment_id")
        systems = pd.read_csv(folder / "systems.csv").sort_values("graph_system_id")
        for frame, column in [(connections, "connection_id"), (edges, "edge_id"),
                              (fragments, "fragment_id"), (systems, "graph_system_id")]:
            if not np.array_equal(frame[column], np.arange(len(frame))):
                raise ValueError(f"Nonconsecutive graph indices: {column}")
        self.members = [np.array([int(v) for v in ids.split(";")]) for ids in connections.edge_ids]
        if not np.array_equal(np.sort(np.concatenate(self.members)), np.arange(len(edges))):
            raise ValueError("Every graph edge must belong to exactly one connection")
        self.edges = edges[["left_fragment_id", "right_fragment_id"]].to_numpy(int)
        self.ids = connections.obstruction_id.to_numpy(str)
        records = obstructions.set_index("obstruction_id", verify_integrity=True)
        if set(self.ids) - {""} != set(records.index):
            raise ValueError("Graph obstruction IDs differ from the released network")
        self.height = np.array([records.at[k, "structural_height_m"] if k else np.nan for k in self.ids])
        self.system_lengths = systems.length_km.to_numpy(float)
        self.baseline = UnionFind(fragments.length_km.to_numpy(float),
                                  fragments.graph_system_id.to_numpy(int), self.system_lengths)
        if (self.baseline.mass < 0).any():
            raise ValueError("Negative physical river length")
        np.testing.assert_allclose(
            np.bincount(self.baseline.systems, weights=self.baseline.mass, minlength=len(systems)),
            self.system_lengths, rtol=0, atol=1e-8,
        )
        # Connections without a retained obstruction are open before baseline.
        for i in np.flatnonzero(~np.isfinite(self.height)):
            self.open_connection(self.baseline, i)

    def open_connection(self, state, index):
        return sum(state.open(*self.edges[e]) for e in self.members[index])

    def curves(self, thresholds):
        """Separate below-threshold and at-or-above-threshold programs."""
        included = np.flatnonzero(np.isfinite(self.height))
        order = included[np.argsort(self.height[included])]
        ordered_height = self.height[order]
        heights, starts, counts = np.unique(ordered_height, return_index=True, return_counts=True)
        low, high = np.zeros(len(heights)), np.zeros(len(heights))
        state, gain = self.baseline.copy(), 0.0
        for group, (start, count) in enumerate(zip(starts, counts, strict=True)):
            for index in order[start:start + count]:
                gain += self.open_connection(state, index)
            low[group] = gain
        self.all_open_gain = float(low[-1])
        state, gain = self.baseline.copy(), 0.0
        for group in range(len(heights) - 1, -1, -1):
            for index in order[starts[group]:starts[group] + counts[group]][::-1]:
                gain += self.open_connection(state, index)
            high[group] = gain
        self._heights, self._low, self._high = heights, low, high
        self._counts = np.cumsum(counts)
        return self.at(thresholds)

    def at(self, thresholds):
        thresholds = np.asarray(thresholds, dtype=float)
        index = np.searchsorted(self._heights, thresholds, side="left")
        below = np.r_[0., self._low][index] / self.all_open_gain * 100
        above = np.r_[self._high, 0.][index] / self.all_open_gain * 100
        count = np.r_[0, self._counts][index]
        return pd.DataFrame({
            "height_threshold_m": thresholds, "recovery_below_pct": below,
            "recovery_at_or_above_pct": above,
            "recovery_requiring_both_pct": 100 - below - above,
            "obstruction_count_below": count,
            "obstruction_count_at_or_above": self._counts[-1] - count,
        })

    def balance_height(self):
        """Use the study's 0.1 m bracket and 0.001 m refinement convention."""
        grid = np.round(np.arange(0, 60.01, .1), 6)
        result = self.at(grid)
        difference = result.recovery_below_pct - result.recovery_at_or_above_pct
        crossings = np.flatnonzero(np.signbit(difference.to_numpy()[:-1]) != np.signbit(difference.to_numpy()[1:]))
        if len(crossings) != 1:
            raise ValueError("Expected one balance crossing between 0 and 60 m")
        fine = np.round(grid[crossings[0]] + np.arange(101) * .001, 6)
        result = self.at(fine)
        return float(fine[np.argmin(abs(result.recovery_below_pct - result.recovery_at_or_above_pct))])

    def focal_gains(self):
        """Open each obstruction alone from the same baseline, including all its edges."""
        rows = []
        for connection, obstruction_id in enumerate(self.ids):
            if not obstruction_id:
                continue
            # Only the few baseline roots touched by this connection need a copy.
            roots = {self.baseline.root(int(v)) for e in self.members[connection] for v in self.edges[e]}
            local_parent = {r: r for r in roots}
            mass = {r: self.baseline.mass[r] for r in roots}
            gain = 0.0
            for edge in self.members[connection]:
                left, right = [self.baseline.root(int(v)) for v in self.edges[edge]]
                while local_parent[left] != left:
                    left = local_parent[left]
                while local_parent[right] != right:
                    right = local_parent[right]
                if left == right:
                    continue
                system = self.baseline.systems[left]
                gain += 2 * mass[left] * mass[right] / self.system_lengths[system] / self.system_lengths.sum()
                local_parent[right] = left
                mass[left] += mass[right]
            rows.append((obstruction_id, gain))
        return pd.DataFrame(rows, columns=["obstruction_id", "focal_gain (g_i)"])
