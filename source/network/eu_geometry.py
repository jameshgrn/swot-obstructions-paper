"""Optional SWORD geometry preparation for the spatial EU length metric.

Supply SWORD v17c and Natural Earth 1:50-million country polygons explicitly.
The prepared topology and clipped fragment weights are included separately, so
these geographic operations are not needed for the ordinary companion run.
"""
from __future__ import annotations
import duckdb
import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Geod
from shapely import from_wkb
from shapely.geometry import LineString
from shapely.ops import linemerge, substring, unary_union

CONTRIBUTING_REACH_TYPES = (1, 3, 4, 5)
ROUTING_ONLY_REACH_TYPES = (6,)
EU27 = {
    "Austria", "Belgium", "Bulgaria", "Croatia", "Cyprus", "Czechia",
    "Denmark", "Estonia", "Finland", "France", "Germany", "Greece",
    "Hungary", "Ireland", "Italy", "Latvia", "Lithuania", "Luxembourg",
    "Malta", "Netherlands", "Poland", "Portugal", "Romania", "Slovakia",
    "Slovenia", "Spain", "Sweden",
}
GEOD = Geod(ellps="WGS84")

def parse_ids(value) -> list[int]:
    return [int(float(x)) for x in str(value).replace(";", ",").split(",") if x and x != "nan"]

def orient_line(geometry, downstream_xy: tuple[float, float]):
    if geometry.geom_type == "MultiLineString":
        geometry = linemerge(geometry)
    if geometry.geom_type != "LineString":
        return None
    coords = list(geometry.coords)
    if len(coords) < 2:
        return None
    dx, dy = downstream_xy
    first = (coords[0][0] - dx) ** 2 + (coords[0][1] - dy) ** 2
    last = (coords[-1][0] - dx) ** 2 + (coords[-1][1] - dy) ** 2
    return geometry if first <= last else LineString(coords[::-1])

def eu_geometry(boundary_file):
    countries = gpd.read_file(boundary_file)
    selected = countries[countries.ADMIN.isin(EU27)].copy()
    missing = sorted(EU27 - set(selected.ADMIN))
    if missing:
        raise AssertionError(f"EU boundary members absent: {missing}")
    return countries, selected, unary_union(selected.geometry)

def node_membership(composites: pd.DataFrame, application: pd.DataFrame,
                    countries: gpd.GeoDataFrame, eu_union, sword_database):
    node_ids = composites.snapped_node_id.astype(np.int64).tolist()
    con = duckdb.connect(str(sword_database), read_only=True); con.execute("LOAD spatial")
    con.register("wanted_nodes", pd.DataFrame({"node_id": node_ids}))
    nodes = con.execute("""
        SELECT n.node_id, n.reach_id, n.region, n.x, n.y, r.type AS host_reach_type
        FROM nodes n JOIN wanted_nodes w USING (node_id)
        LEFT JOIN reaches r ON r.reach_id=n.reach_id AND r.region=n.region
    """).fetchdf(); con.close()
    if nodes.node_id.nunique() != len(composites):
        raise AssertionError((nodes.node_id.nunique(), len(composites)))
    rows = composites[["composite_id", "snapped_node_id", "reach_id"]].merge(
        nodes, left_on="snapped_node_id", right_on="node_id", suffixes=("_graph", "_node"), validate="one_to_one")
    points = gpd.GeoDataFrame(rows, geometry=gpd.points_from_xy(rows.x, rows.y), crs=4326)
    points["boundary_eu"] = points.geometry.intersects(eu_union)
    joined = gpd.sjoin(points, countries[["ADMIN", "geometry"]], how="left", predicate="within")
    country = joined.groupby("composite_id").ADMIN.first()
    points["boundary_country"] = points.composite_id.map(country)
    points = points.merge(application[["hydraulic_unit_id", "ADMIN"]], left_on="composite_id",
                          right_on="hydraulic_unit_id", validate="one_to_one")
    points["admin_eu"] = points.ADMIN.isin(EU27)
    points["membership_disagrees_with_reported_country"] = points.boundary_eu.ne(points.admin_eu)
    return points.drop(columns="geometry"), points.boundary_eu.to_numpy(bool)

def eu_fragment_lengths(eu_union, segments: pd.DataFrame, baseline: pd.DataFrame, sword_database):
    wkt = eu_union.wkt
    con = duckdb.connect(str(sword_database), read_only=True); con.execute("LOAD spatial")
    reaches = con.execute("""
        SELECT r.reach_id, r.region, r.type, r.reach_length, r.dn_node_id,
               ST_AsWKB(r.geom) AS wkb, n.x AS dn_x, n.y AS dn_y
        FROM reaches r
        LEFT JOIN nodes n ON n.node_id=r.dn_node_id AND n.region=r.region
        WHERE r.type IN (1,3,4,5,6) AND ST_Intersects(r.geom, ST_GeomFromText(?))
    """, [wkt]).fetchdf(); con.close()
    reach_map = {int(row.reach_id): row for row in reaches.itertuples()}
    weights_by_type = {
        reach_type: np.zeros(len(baseline), float)
        for reach_type in (*CONTRIBUTING_REACH_TYPES, *ROUTING_ONLY_REACH_TYPES)
    }
    audit = []
    for reach_id, group in segments.groupby("reach_id", sort=False):
        row = reach_map.get(int(reach_id))
        if row is None:
            continue
        geom = orient_line(from_wkb(bytes(row.wkb)), (float(row.dn_x), float(row.dn_y)))
        maximum = float(group.end_km_from_downstream.max())
        if geom is None or not np.isfinite(maximum) or maximum <= 0:
            audit.append({"reach_id": reach_id, "status": "invalid_geometry_or_extent", "segment_eu_km": np.nan})
            continue
        reach_sum = 0.0
        for seg in group.itertuples():
            lo = max(0.0, min(1.0, float(seg.start_km_from_downstream) / maximum))
            hi = max(0.0, min(1.0, float(seg.end_km_from_downstream) / maximum))
            piece = substring(geom, lo, hi, normalized=True)
            clipped = piece.intersection(eu_union)
            km = abs(GEOD.geometry_length(clipped)) / 1000.0 if not clipped.is_empty else 0.0
            if int(row.type) in CONTRIBUTING_REACH_TYPES:
                weights_by_type[int(row.type)][int(seg.baseline_component)] += km
            reach_sum += km
        full_clip = geom.intersection(eu_union)
        full_km = abs(GEOD.geometry_length(full_clip)) / 1000.0 if not full_clip.is_empty else 0.0
        audit.append({"reach_id": reach_id, "region": row.region, "type": row.type,
                      "reach_length_attribute_km": row.reach_length, "full_geometry_eu_km": full_km,
                      "segment_eu_km": reach_sum,
                      "contributed_eu_km": reach_sum if int(row.type) in CONTRIBUTING_REACH_TYPES else 0.0,
                      "difference_km": reach_sum-full_km, "status": "ok"})
    return weights_by_type, pd.DataFrame(audit), reaches

def build_edges(composites: pd.DataFrame, edges: pd.DataFrame, n_units: int):
    by_element = {int(r.element_id): (int(r.baseline_left), int(r.baseline_right)) for r in edges.itertuples()}
    unit_edges = [[] for _ in range(n_units)]
    for row in composites.itertuples():
        pairs = {by_element[element] for element in parse_ids(row.member_element_ids)}
        unit_edges[int(row.composite_id)] = sorted(pairs)
    if any(not pairs for pairs in unit_edges):
        raise AssertionError("unit without a physical graph edge")
    return unit_edges
