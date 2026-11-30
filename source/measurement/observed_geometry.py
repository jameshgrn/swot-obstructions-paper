"""Outcome-independent polygon matching, upstream projection and corridor labels."""
from __future__ import annotations

from collections import deque
import numpy as np
import pandas as pd
import shapely
from shapely.ops import substring
from pyproj import Transformer

CAP = 20_000.0
MAX_HOPS = 500


def key(r): return (int(r.dl_grod_id),bool(r.leverd_annex))

def point_buffer_intersects(geoms, lon: float, lat: float):
    """Return match flags and metric distances using local AEQD coordinates."""


    transformer = Transformer.from_crs(
        "EPSG:4326", f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m +no_defs", always_xy=True
    )
    point = shapely.Point(lon, lat)
    projected_point = shapely.transform(point, transformer.transform, interleaved=False)
    projected = shapely.transform(geoms, transformer.transform, interleaved=False)
    distances = shapely.distance(projected, projected_point)
    return distances <= 5000.0, distances

def feature_boundaries(matches, features):
    """Locate the nearest source-polygon boundary point to each matched obstruction."""
    out = []
    for i, (path, group) in enumerate(matches.groupby("source_path", sort=False), start=1):
        wanted = set(group.obs_id)
        raw = features.loc[features.source_path.eq(path), ["obs_id", "geometry"]].copy()
        raw = raw[raw.obs_id.isin(wanted)].copy()
        geom_by_obs = dict(zip(raw.obs_id, shapely.from_wkb(raw.geometry.to_numpy())))
        geom = np.asarray([geom_by_obs[x] for x in group.obs_id], dtype=object)
        dam_points = shapely.points(group.dl_grod_lon.to_numpy(float), group.dl_grod_lat.to_numpy(float))


        nearest_lines = shapely.shortest_line(dam_points, shapely.boundary(geom))
        boundary_points = shapely.get_point(nearest_lines, 1)
        part = group[["dl_grod_id", "leverd_annex", "source_path", "obs_id"]].copy()
        part["boundary_lon"] = shapely.get_x(boundary_points)
        part["boundary_lat"] = shapely.get_y(boundary_points)
        part["topology_locator_basis"] = "nearest_polygon_boundary_point_to_dam"
        out.append(part)
        if i % 1000 == 0:
            print(f"boundaries {i}/{matches.source_path.nunique()}", flush=True)
    result = pd.concat(out, ignore_index=True)
    if len(result) != len(matches) or result.boundary_lon.isna().any():
        raise RuntimeError("STOP: boundary topology derivative did not cover every match row")
    return result

def boundary_projection(targets, matches, boundary, vectors):
    """Project polygon boundary points onto the SWORD upstream endpoint vector.

    vectors contains dl_grod_id, leverd_annex, up_x/up_y and dn_x/dn_y,
    obtained from the matched reach's upstream/downstream endpoint nodes.
    """
    matches = matches.copy()
    boundary = boundary.copy()
    required = ["dl_grod_id", "leverd_annex", "source_path", "obs_id", "boundary_lon", "boundary_lat"]
    boundary = boundary[required]


    keys = ["dl_grod_id", "leverd_annex", "source_path", "obs_id"]
    matches["_repeat_ordinal"] = matches.groupby(keys, dropna=False, sort=False).cumcount()
    boundary["_repeat_ordinal"] = boundary.groupby(keys, dropna=False, sort=False).cumcount()
    data = matches.merge(boundary, on=[*keys, "_repeat_ordinal"], how="left", validate="one_to_one")
    if data.boundary_lon.isna().any() or len(data) != len(matches):
        raise RuntimeError("STOP: boundary derivative does not exactly cover preliminary matches")

    directions = targets[["dl_grod_id", "leverd_annex", "dl_grod_lon", "dl_grod_lat"]].merge(vectors, on=["dl_grod_id", "leverd_annex"], validate="one_to_one")
    directions["coslat"] = np.cos(np.radians(directions.dl_grod_lat.astype(float)))
    directions["upvec_x"] = (directions.up_x - directions.dn_x) * directions.coslat
    directions["upvec_y"] = directions.up_y - directions.dn_y
    directions["upvec_norm"] = np.hypot(directions.upvec_x, directions.upvec_y)
    labelled = data.merge(directions[["dl_grod_id", "leverd_annex", "dl_grod_lon", "dl_grod_lat", "coslat", "upvec_x", "upvec_y", "upvec_norm"]], on=["dl_grod_id", "leverd_annex", "dl_grod_lon", "dl_grod_lat"], validate="many_to_one")
    dx = (labelled.boundary_lon - labelled.dl_grod_lon) * labelled.coslat
    dy = labelled.boundary_lat - labelled.dl_grod_lat
    labelled["boundary_upstream_projection_m"] = ((dx * labelled.upvec_x + dy * labelled.upvec_y) / labelled.upvec_norm.replace(0, np.nan)) * 111_320.0
    labelled["boundary_side"] = np.select(
        [labelled.upvec_norm.gt(0) & labelled.boundary_upstream_projection_m.gt(0), labelled.upvec_norm.gt(0) & labelled.boundary_upstream_projection_m.le(0)],
        ["upstream", "downstream"], default="direction_unavailable"
    )
    return labelled

def simplified_feature_geometry(matches, features):
    """Prepare the same 5e-4 degree simplified source polygons used for corridor labels."""
    matches = matches[["dl_grod_id", "leverd_annex", "source_path", "obs_id"]].copy()
    out=[]
    for i, (path, group) in enumerate(matches.groupby("source_path", sort=False), start=1):
        raw=features.loc[features.source_path.eq(path), ["obs_id", "geometry"]].copy()
        geom_by_obs={k:v for k,v in zip(raw.obs_id, shapely.from_wkb(raw.geometry.to_numpy()))}
        geometry=shapely.from_wkb(shapely.to_wkb([geom_by_obs[x] for x in group.obs_id]))
        part=group.copy()
        part["geometry_wkb"]=shapely.to_wkb(shapely.simplify(geometry, 5e-4))
        out.append(part)
    result=pd.concat(out,ignore_index=True)
    if len(result)!=len(matches) or result.geometry_wkb.isna().any(): raise RuntimeError("STOP: simplified geometry coverage failed")
    return result

def corridor_direction(targets, projection, geometries, reaches, topology):
    """Classify polygons against all-branch mapped upstream/downstream corridors.

    reaches supplies reach_id, hydro_dist_out and geom WKB. topology supplies
    reach_id, direction (up/down) and neighbor_reach_id. geometries is the
    simplified_feature_geometry output; projection is boundary_projection output.
    """
    t = targets.copy()
    zero = projection[['dl_grod_id','leverd_annex','boundary_side']]
    zero_vector = {(int(x.dl_grod_id),bool(x.leverd_annex)) for x in zero.loc[zero.boundary_side.eq('direction_unavailable')].drop_duplicates(['dl_grod_id','leverd_annex']).itertuples(index=False)}
    R = reaches.copy()
    E = topology
    R['geom']=shapely.from_wkb(np.asarray([bytes(x) for x in R.pop('geom')])); reach={int(x.reach_id):x for x in R.itertuples(index=False)}
    adj={'up':{},'down':{}}
    for x in E.itertuples(index=False): adj[x.direction].setdefault(int(x.reach_id),[]).append(int(x.neighbor_reach_id))
    def walk(start, direction, degenerate):
     seeds=adj[direction].get(start,[]) if degenerate else [start]
     got=set(); q=deque((rid, 0) for rid in seeds)
     base=reach[start].hydro_dist_out
     while q:
      rid, hops=q.popleft()
      if rid in got or rid not in reach: continue
      if hops > MAX_HOPS: continue
      d=reach[rid].hydro_dist_out
      if pd.notna(base) and pd.notna(d) and abs(d-base)>CAP: continue
      got.add(rid); q.extend((nbr, hops + 1) for nbr in adj[direction].get(rid,[]))
     return got
    corridors={}
    for x in t.itertuples(index=False):
     rid=int(x.snapped_reach_id); deg=bool(x.snap_distance_m>500)


     deg = deg or (int(x.dl_grod_id),bool(x.leverd_annex)) in zero_vector
     up=walk(rid,'up',deg); dn=walk(rid,'down',deg)
     line=reach[rid].geom; dam=shapely.Point(x.dl_grod_lon,x.dl_grod_lat); q=shapely.line_locate_point(line,dam)
     upgeom=shapely.union_all([substring(line,q,line.length),*[reach[z].geom for z in up]])
     dngeom=shapely.union_all([substring(line,0,q),*[reach[z].geom for z in dn]])
     corridors[key(x)]=(upgeom,dngeom)
    geom=geometries.merge(t[['dl_grod_id','leverd_annex','dl_grod_lon','dl_grod_lat']],on=['dl_grod_id','leverd_annex'],validate='many_to_one')
    geom['geometry']=shapely.from_wkb(geom.geometry_wkb.to_numpy())
    out=[]
    for k,g in geom.groupby(['dl_grod_id','leverd_annex'],sort=False):
     k=(int(k[0]),bool(k[1])); up,dn=corridors[k]; geom=g.geometry.to_numpy(); z=g[['dl_grod_id','leverd_annex','source_path','obs_id']].copy()
     for D in (300,500,1000):

      from pyproj import Transformer
      tr=Transformer.from_crs('EPSG:4326',f'+proj=aeqd +lat_0={g.dl_grod_lat.iloc[0]} +lon_0={g.dl_grod_lon.iloc[0]} +datum=WGS84 +units=m',always_xy=True)
      gg=shapely.transform(geom,tr.transform,interleaved=False); uu=shapely.transform(up,tr.transform,interleaved=False); dd=shapely.transform(dn,tr.transform,interleaved=False)
      a=shapely.distance(gg,uu)<=D; b=shapely.distance(gg,dd)<=D
      z[f'corridor_side_{D}m']=np.select([a&~b,b&~a,a&b],['upstream','downstream','spans_both'],default='off_corridor')
     out.append(z)
    labels=pd.concat(out,ignore_index=True)
    return labels

def join_direction_labels(projection, corridor):
    """Join repeated source-feature identities by their original occurrence ordinal."""
    corridor = corridor.copy()
    keys = ["dl_grod_id", "leverd_annex", "source_path", "obs_id"]
    corridor["_repeat_ordinal"] = corridor.groupby(keys, sort=False).cumcount()
    return projection.merge(corridor, on=keys+["_repeat_ordinal"], how="left", validate="one_to_one", suffixes=("", "_corridor"))
