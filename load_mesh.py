import json
from pathlib import Path

import contextily as ctx
import gmsh
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from pyproj import Transformer

MESH_FILE = "coastal_adaptive_mesh.msh"

# ---------------------------------------------------------------------------
# Load mesh
# ---------------------------------------------------------------------------
gmsh.initialize()
gmsh.open(MESH_FILE)

nodes, coords, _ = gmsh.model.mesh.getNodes()
coords = np.array(coords).reshape(-1, 3)
x_raw = coords[:, 0]
y_raw = coords[:, 1]

# Build a tag -> index map so element connectivity can be used as indices
node_id_to_index = {int(nid): i for i, nid in enumerate(nodes)}

# Collect triangular elements (type 2 = 3-node triangle)
triangles = []
for etype, etags, enodes in zip(*gmsh.model.mesh.getElements()):
    if etype == 2:  # 3-node triangle
        connectivity = np.array(enodes, dtype=int).reshape(-1, 3)
        for tri in connectivity:
            idx = [node_id_to_index[n] for n in tri]
            triangles.append(idx)

triangles = np.array(triangles)
gmsh.finalize()

n_nodes = len(nodes)
n_tris  = len(triangles)
print(f"Number of nodes:     {n_nodes}")
print(f"Number of triangles: {n_tris}")

# ---------------------------------------------------------------------------
# Detect coordinate type
# Coastal mesh stores projected XY in metres; geographic meshes store lon/lat.
# Heuristic: if values fit inside [-360, 360] x [-90, 90] treat as lon/lat.
# ---------------------------------------------------------------------------
is_geographic = (
    x_raw.min() >= -360 and x_raw.max() <= 360 and
    y_raw.min() >= -90  and y_raw.max() <= 90
)

if is_geographic:
    lon, lat = x_raw, y_raw
    print("Coordinate type: geographic (lon/lat)")
else:
    # Projected XY in metres — back-project using the stored projection centre.
    EARTH_RADIUS_M = 6_371_000.0
    sidecar = Path(MESH_FILE).with_suffix(".json")
    if sidecar.exists():
        meta = json.loads(sidecar.read_text())
        lat0_deg = meta["projection_lat0"]
        lon0_deg = meta["projection_lon0"]
        print(f"Projection centre loaded from sidecar: lat={lat0_deg:.4f}, lon={lon0_deg:.4f}")
    else:
        raise FileNotFoundError(
            f"Cannot back-project projected XY mesh: sidecar '{sidecar}' not found.\n"
            "Re-generate the mesh with coastal_bathy_adaptive_mesh.py to create it."
        )
    lon = lon0_deg + np.degrees(x_raw / (EARTH_RADIUS_M * np.cos(np.radians(lat0_deg))))
    lat = lat0_deg + np.degrees(y_raw / EARTH_RADIUS_M)
    print("Coordinate type: projected XY (metres) — reprojected for display")

# ---------------------------------------------------------------------------
# Reproject lon/lat -> Web Mercator (EPSG:3857) for contextily basemap
# ---------------------------------------------------------------------------
transformer = Transformer.from_crs("EPSG:4326", "EPSG:3857", always_xy=True)
mx, my = transformer.transform(lon, lat)

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
triang = mtri.Triangulation(mx, my, triangles)

fig, ax = plt.subplots(figsize=(12, 10))
ax.triplot(triang, color="steelblue", linewidth=0.4, alpha=0.7)

# Padding so the basemap tiles have context around the domain
pad = max(mx.max() - mx.min(), my.max() - my.min()) * 0.05
ax.set_xlim(mx.min() - pad, mx.max() + pad)
ax.set_ylim(my.min() - pad, my.max() + pad)

try:
    ctx.add_basemap(ax, source=ctx.providers.OpenStreetMap.Mapnik, zoom="auto")
    basemap_label = "OpenStreetMap"
except Exception as exc:
    print(f"Basemap unavailable ({exc}); showing mesh only.")
    basemap_label = None

ax.set_title(
    f"{MESH_FILE}  —  {n_nodes:,} nodes, {n_tris:,} triangles"
    + (f"  |  basemap: {basemap_label}" if basemap_label else ""),
    fontsize=11,
)
ax.set_xlabel("Easting (m, Web Mercator)")
ax.set_ylabel("Northing (m, Web Mercator)")
plt.tight_layout()
plt.savefig("mesh_map.png", dpi=150)
print("Map saved to mesh_map.png")
plt.show()
