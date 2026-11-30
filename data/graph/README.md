# Processed river graph

These four CSVs are the compact SWORD connectivity inputs. Identifiers in this
folder are graph indices. In particular, `graph_system_id` is separate from the
official SWORD `subnetwork_id` in Data S1. `obstruction_id` links to
[network_obstructions.csv](../Data_S1/network_obstructions.csv).

| File | Field | Meaning |
| --- | --- | --- |
| connections.csv | connection_id | Consecutive connection index, starting at zero |
| connections.csv | obstruction_id | Retained study obstruction ID, or blank for a connection open before baseline |
| connections.csv | edge_ids | Semicolon-separated edge IDs opened together by this connection |
| edges.csv | edge_id | Consecutive edge index, starting at zero |
| edges.csv | left_fragment_id, right_fragment_id | The two fragment indices joined by opening the edge |
| fragments.csv | fragment_id | Consecutive physical fragment index, starting at zero |
| fragments.csv | length_km | Physical river length in the fragment, in kilometers |
| fragments.csv | graph_system_id | Index of the connected river system containing the fragment |
| systems.csv | graph_system_id | Consecutive connected-system index, starting at zero |
| systems.csv | length_km | Total physical river length in the system, in kilometers |

Every edge occurs in exactly one connection. Some obstructions have more than
one edge, all of which open together. All connections with a blank obstruction ID
are opened before calculating the retained-obstruction baseline. They do not count
as removals or contribute removal costs.

Fragment lengths retain the study's physical-length rules, including zero-length
routing components. SWORD type 6 contributes no physical length, while retaining
routing connections. Opening a connection can close a loop without adding DCI gain.
The calculation uses both endpoint fragments and never substitutes one representative
edge for a connection with multiple edges.

Within each river system, DCI is the sum of squared connected-fragment lengths
divided by squared total system length. Global DCI weights each system by its
share of global river length. Consequently, joining fragments of lengths `a` and
`b` adds `2*a*b / (system_length*global_length)` to global DCI. The recovery
denominator is the gain from opening all retained obstructions relative to the
retained-obstruction baseline.

For a height threshold `H`, the below-threshold program removes physical heights
strictly less than `H`. The complementary program removes heights at or above `H`.
They are calculated separately from the same baseline. Their recovered fractions
need not add to one because some recovery requires removals from both groups.
