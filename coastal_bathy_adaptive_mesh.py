import argparse
import json
import math
import zipfile
from pathlib import Path

# Attribution: parts of the bathymetry/coastal meshing workflow were adapted from
# https://github.com/emmashie/model-agent/blob/main/agents/llm_grid_agent.py

import gmsh
import numpy as np
import requests
import shapefile
import xarray as xr
from scipy.interpolate import RegularGridInterpolator
from shapely.geometry import GeometryCollection, MultiPolygon, Point, Polygon, box, shape
from shapely.ops import transform, unary_union


GLOBAL_BATHY_URL = "https://topex.ucsd.edu/pub/global_topo_1min/topo_20.1.nc"
NATURAL_EARTH_LAND_URL = "https://naturalearth.s3.amazonaws.com/10m_physical/ne_10m_land.zip"
EARTH_RADIUS_M = 6371000.0


def iter_polygons(geometry):
    if geometry.is_empty:
        return
    if isinstance(geometry, Polygon):
        yield geometry
        return
    if isinstance(geometry, MultiPolygon):
        for polygon in geometry.geoms:
            yield polygon
        return
    if isinstance(geometry, GeometryCollection):
        for item in geometry.geoms:
            yield from iter_polygons(item)


class CoastalAdaptiveMeshBuilder:
    def __init__(self, output_dir: str = "mesh_cache"):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self._projection_center = None

    def build_mesh(
        self,
        lat_range: tuple[float, float],
        lon_range: tuple[float, float],
        output_mesh: str = "coastal_adaptive_mesh.msh",
        bathy_buffer_deg: float = 0.5,
        open_gui: bool = False,
    ) -> Path:
        self._validate_bbox(lat_range, lon_range)
        self._projection_center = (
            0.5 * (lat_range[0] + lat_range[1]),
            0.5 * (lon_range[0] + lon_range[1]),
        )

        bathy_path = self.download_bathymetry(lat_range, lon_range, buffer_deg=bathy_buffer_deg)
        bbox_polygon = box(lon_range[0], lat_range[0], lon_range[1], lat_range[1])
        land_geometry = self.download_coastline(lat_range, lon_range, buffer_deg=bathy_buffer_deg)
        coastline_geometry = self._extract_coastline(land_geometry, bbox_polygon)
        bathy_interpolator = self._load_bathymetry_interpolator(bathy_path)

        gmsh.initialize()
        gmsh.model.add("coastal_bathy_adaptive_mesh")

        domain_surface_tags = self._build_domain_geometry(bbox_polygon, land_geometry)
        metrics = self._build_mesh_metrics(bbox_polygon)
        projected_coastline = transform(self._project_xy, coastline_geometry) if not coastline_geometry.is_empty else coastline_geometry

        def size_callback(dim, tag, x, y, z, lc):
            lon, lat = self._unproject_xy(x, y)
            return self._target_mesh_size(
                lon,
                lat,
                x,
                y,
                bathy_interpolator,
                projected_coastline,
                metrics,
                lc,
            )

        gmsh.model.mesh.setSizeCallback(size_callback)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.Algorithm", 6)

        gmsh.model.addPhysicalGroup(2, domain_surface_tags, 1)
        gmsh.model.setPhysicalName(2, 1, "ocean_domain")

        gmsh.model.mesh.generate(2)
        gmsh.model.mesh.optimize("Netgen")
        gmsh.write(str(output_mesh))

        if open_gui:
            gmsh.fltk.run()

        gmsh.finalize()

        # Save projection centre so load_mesh.py can back-project to lon/lat
        sidecar = Path(output_mesh).with_suffix(".json")
        sidecar.write_text(json.dumps({
            "projection_lat0": self._projection_center[0],
            "projection_lon0": self._projection_center[1],
        }))

        return Path(output_mesh)

    def download_bathymetry(
        self,
        lat_range: tuple[float, float],
        lon_range: tuple[float, float],
        output_file: str = "downloaded_bathy.nc",
        buffer_deg: float = 0.5,
    ) -> Path:
        lat_min = max(-90.0, lat_range[0] - buffer_deg)
        lat_max = min(90.0, lat_range[1] + buffer_deg)
        lon_min = lon_range[0] - buffer_deg
        lon_max = lon_range[1] + buffer_deg
        full_file = self.output_dir / "topo_1min.nc"
        output_path = self.output_dir / output_file

        print("Downloading bathymetry subset...")
        print(
            f"  Latitude: {lat_range[0]:.3f} to {lat_range[1]:.3f} "
            f"(buffered to {lat_min:.3f} to {lat_max:.3f})"
        )
        print(
            f"  Longitude: {lon_range[0]:.3f} to {lon_range[1]:.3f} "
            f"(buffered to {lon_min:.3f} to {lon_max:.3f})"
        )

        if not full_file.exists():
            print("  Downloading global bathymetry cache (first run only)...")
            self._stream_download(GLOBAL_BATHY_URL, full_file)
        else:
            print(f"  Reusing cached bathymetry file: {full_file}")

        with xr.open_dataset(full_file, engine="netcdf4") as dataset:
            lat_name, lon_name, data_name = self._detect_bathy_variables(dataset)
            subset = self._subset_dataset(dataset, lat_name, lon_name, lat_min, lat_max, lon_min, lon_max)
            subset = subset[[data_name]].load()
            subset.to_netcdf(output_path)

        print(f"Bathymetry saved to {output_path}")
        return output_path

    def _stream_download(self, url: str, destination: Path, chunk_size: int = 1024 * 1024):
        with requests.get(url, stream=True, timeout=120) as response:
            response.raise_for_status()
            with destination.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=chunk_size):
                    if chunk:
                        handle.write(chunk)

    def download_coastline(
        self,
        lat_range: tuple[float, float],
        lon_range: tuple[float, float],
        buffer_deg: float = 0.5,
    ):
        zip_path = self.output_dir / "ne_10m_land.zip"
        extract_dir = self.output_dir / "ne_10m_land"
        shp_path = extract_dir / "ne_10m_land.shp"

        if not zip_path.exists():
            print("Downloading coastline polygons...")
            response = requests.get(NATURAL_EARTH_LAND_URL, timeout=120)
            response.raise_for_status()
            zip_path.write_bytes(response.content)

        if not shp_path.exists():
            extract_dir.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(zip_path, "r") as archive:
                archive.extractall(extract_dir)

        reader = shapefile.Reader(str(shp_path))
        bbox_polygon = box(
            lon_range[0] - buffer_deg,
            lat_range[0] - buffer_deg,
            lon_range[1] + buffer_deg,
            lat_range[1] + buffer_deg,
        )

        polygons = []
        for record in reader.shapes():
            geom = shape(record.__geo_interface__)
            if not geom.is_valid:
                geom = geom.buffer(0)
            if geom.is_empty or not geom.intersects(bbox_polygon):
                continue
            clipped = geom.intersection(bbox_polygon)
            if not clipped.is_empty:
                polygons.append(clipped)

        if not polygons:
            print("No coastline polygons intersect the requested box.")
            return GeometryCollection()

        coastline = unary_union(polygons)
        simplify_tol = max(min(lat_range[1] - lat_range[0], lon_range[1] - lon_range[0]) / 300.0, 0.0002)
        return coastline.simplify(simplify_tol, preserve_topology=True)

    def _build_domain_geometry(self, bbox_polygon: Polygon, land_geometry):
        outer_surface = self._add_occ_polygon_surface(bbox_polygon)
        land_surfaces = [
            (2, self._add_occ_polygon_surface(polygon))
            for polygon in iter_polygons(land_geometry)
            if polygon.area > 0
        ]

        if land_surfaces:
            cut_result, _ = gmsh.model.occ.cut([(2, outer_surface)], land_surfaces, removeObject=True, removeTool=True)
            gmsh.model.occ.synchronize()
            return [tag for dim, tag in cut_result if dim == 2]

        gmsh.model.occ.synchronize()
        return [outer_surface]

    def _add_occ_polygon_surface(self, polygon: Polygon) -> int:
        outer_loop = self._add_occ_curve_loop(list(polygon.exterior.coords))
        hole_loops = [self._add_occ_curve_loop(list(ring.coords)) for ring in polygon.interiors]
        return gmsh.model.occ.addPlaneSurface([outer_loop] + hole_loops)

    def _add_occ_curve_loop(self, coordinates) -> int:
        point_tags = []
        for lon, lat in coordinates[:-1]:
            x, y = self._project_xy(lon, lat)
            point_tags.append(gmsh.model.occ.addPoint(x, y, 0.0))

        line_tags = []
        for index, start_tag in enumerate(point_tags):
            end_tag = point_tags[(index + 1) % len(point_tags)]
            line_tags.append(gmsh.model.occ.addLine(start_tag, end_tag))
        return gmsh.model.occ.addCurveLoop(line_tags)

    def _build_mesh_metrics(self, bbox_polygon: Polygon) -> dict[str, float]:
        lon_min, lat_min, lon_max, lat_max = bbox_polygon.bounds
        x0, y0 = self._project_xy(lon_min, lat_min)
        x1, y1 = self._project_xy(lon_max, lat_max)
        width = abs(x1 - x0)
        height = abs(y1 - y0)
        span = max(width, height)

        mesh_size_max = min(max(span / 40.0, 1500.0), 20000.0)
        mesh_size_coast = min(max(mesh_size_max / 6.0, 250.0), 5000.0)
        mesh_size_shallow = min(max(mesh_size_max / 4.0, 400.0), 7000.0)

        return {
            "max_size": mesh_size_max,
            "coast_size": mesh_size_coast,
            "shallow_size": mesh_size_shallow,
            "coast_refine_distance": max(mesh_size_max * 6.0, 5000.0),
            "shallow_depth": 50.0,
            "transition_depth": 250.0,
        }

    def _target_mesh_size(self, lon, lat, x, y, bathy_interpolator, coastline_geometry, metrics, lc):
        target_size = metrics["max_size"]

        elevation = float(bathy_interpolator((lat, lon)))
        if math.isfinite(elevation) and elevation < 0.0:
            depth = -elevation
            if depth <= metrics["shallow_depth"]:
                target_size = min(target_size, metrics["shallow_size"])
            elif depth <= metrics["transition_depth"]:
                factor = (depth - metrics["shallow_depth"]) / (
                    metrics["transition_depth"] - metrics["shallow_depth"]
                )
                shallow_target = metrics["shallow_size"] + factor * (
                    metrics["max_size"] - metrics["shallow_size"]
                )
                target_size = min(target_size, shallow_target)

        if coastline_geometry is not None and not coastline_geometry.is_empty:
            distance = coastline_geometry.distance(Point(x, y))
            if distance <= metrics["coast_refine_distance"]:
                factor = distance / metrics["coast_refine_distance"]
                coast_target = metrics["coast_size"] + factor * (
                    metrics["max_size"] - metrics["coast_size"]
                )
                target_size = min(target_size, coast_target)

        return min(float(lc), target_size)

    def _extract_coastline(self, land_geometry, bbox_polygon: Polygon):
        if land_geometry.is_empty:
            return GeometryCollection()
        boundary_buffer = bbox_polygon.boundary.buffer(1e-6)
        coastline = land_geometry.boundary.difference(boundary_buffer)
        if coastline.is_empty:
            coastline = land_geometry.boundary
        return coastline

    def _load_bathymetry_interpolator(self, bathy_path: Path):
        dataset = xr.open_dataset(bathy_path)
        lat_name, lon_name, data_name = self._detect_bathy_variables(dataset)
        field = dataset[data_name]
        if field.dims != (lat_name, lon_name):
            field = field.transpose(lat_name, lon_name)

        lat_values = np.asarray(dataset[lat_name].values, dtype=float)
        lon_values = np.asarray(dataset[lon_name].values, dtype=float)
        field_values = np.asarray(field.values, dtype=float)
        dataset.close()

        lon_values = np.where(lon_values > 180.0, lon_values - 360.0, lon_values)
        lon_order = np.argsort(lon_values)
        lat_order = np.argsort(lat_values)

        lon_sorted = lon_values[lon_order]
        lat_sorted = lat_values[lat_order]
        field_sorted = field_values[np.ix_(lat_order, lon_order)]

        fill_value = float(np.nanmin(field_sorted)) if np.isfinite(field_sorted).any() else -1000.0
        return RegularGridInterpolator(
            (lat_sorted, lon_sorted),
            field_sorted,
            bounds_error=False,
            fill_value=fill_value,
        )

    def _subset_dataset(self, dataset, lat_name, lon_name, lat_min, lat_max, lon_min, lon_max):
        working = dataset
        lon_values = working[lon_name]
        if float(lon_values.max()) > 180.0:
            adjusted = xr.where(lon_values > 180.0, lon_values - 360.0, lon_values)
            working = working.assign_coords({lon_name: adjusted}).sortby(lon_name)

        if float(working[lat_name][0]) > float(working[lat_name][-1]):
            lat_slice = slice(lat_max, lat_min)
        else:
            lat_slice = slice(lat_min, lat_max)

        if float(working[lon_name][0]) > float(working[lon_name][-1]):
            lon_slice = slice(lon_max, lon_min)
        else:
            lon_slice = slice(lon_min, lon_max)

        return working.sel({lat_name: lat_slice, lon_name: lon_slice})

    def _detect_bathy_variables(self, dataset):
        lat_name = next((name for name in dataset.coords if name.lower() in {"lat", "latitude", "y"}), None)
        lon_name = next((name for name in dataset.coords if name.lower() in {"lon", "longitude", "x"}), None)
        if lat_name is None or lon_name is None:
            raise ValueError("Could not identify latitude/longitude coordinates in bathymetry dataset.")

        preferred_names = ["z", "elevation", "bed_elevation", "topo", "topography"]
        data_name = next((name for name in preferred_names if name in dataset.data_vars), None)
        if data_name is None:
            for name, data_var in dataset.data_vars.items():
                if lat_name in data_var.dims and lon_name in data_var.dims:
                    data_name = name
                    break
        if data_name is None:
            raise ValueError("Could not identify a 2D bathymetry variable in the dataset.")
        return lat_name, lon_name, data_name

    def _project_xy(self, lon, lat, z=None):
        lat0, lon0 = self._projection_center
        x = EARTH_RADIUS_M * math.radians(lon - lon0) * math.cos(math.radians(lat0))
        y = EARTH_RADIUS_M * math.radians(lat - lat0)
        return (x, y) if z is None else (x, y, z)

    def _unproject_xy(self, x, y):
        lat0, lon0 = self._projection_center
        lat = lat0 + math.degrees(y / EARTH_RADIUS_M)
        lon = lon0 + math.degrees(x / (EARTH_RADIUS_M * math.cos(math.radians(lat0))))
        return lon, lat

    def _validate_bbox(self, lat_range, lon_range):
        if len(lat_range) != 2 or len(lon_range) != 2:
            raise ValueError("lat_range and lon_range must each contain exactly two values.")
        if lat_range[0] >= lat_range[1]:
            raise ValueError("Latitude range must be ordered as (min, max).")
        if lon_range[0] >= lon_range[1]:
            raise ValueError("Longitude range must be ordered as (min, max).")
        if lat_range[0] < -90.0 or lat_range[1] > 90.0:
            raise ValueError("Latitude values must remain within [-90, 90].")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate a coastal adaptive mesh refined near coastlines and shallow bathymetry."
    )
    parser.add_argument("--lat-min", type=float, help="Southern latitude bound.")
    parser.add_argument("--lat-max", type=float, help="Northern latitude bound.")
    parser.add_argument("--lon-min", type=float, help="Western longitude bound.")
    parser.add_argument("--lon-max", type=float, help="Eastern longitude bound.")
    parser.add_argument(
        "--output-mesh",
        default="coastal_adaptive_mesh.msh",
        help="Output Gmsh mesh filename.",
    )
    parser.add_argument(
        "--cache-dir",
        default="mesh_cache",
        help="Directory used to cache bathymetry and coastline downloads.",
    )
    parser.add_argument(
        "--show-gui",
        action="store_true",
        help="Open the Gmsh GUI after generating the mesh.",
    )
    return parser.parse_args()


def prompt_float(prompt_text: str) -> float:
    while True:
        value = input(prompt_text).strip()
        try:
            return float(value)
        except ValueError:
            print("Invalid number. Please enter a numeric value.")


def resolve_bbox_args(args):
    lat_min = args.lat_min if args.lat_min is not None else prompt_float("Enter lat-min: ")
    lat_max = args.lat_max if args.lat_max is not None else prompt_float("Enter lat-max: ")
    lon_min = args.lon_min if args.lon_min is not None else prompt_float("Enter lon-min: ")
    lon_max = args.lon_max if args.lon_max is not None else prompt_float("Enter lon-max: ")
    return lat_min, lat_max, lon_min, lon_max


def main():
    args = parse_args()
    lat_min, lat_max, lon_min, lon_max = resolve_bbox_args(args)
    builder = CoastalAdaptiveMeshBuilder(output_dir=args.cache_dir)
    mesh_path = builder.build_mesh(
        lat_range=(lat_min, lat_max),
        lon_range=(lon_min, lon_max),
        output_mesh=args.output_mesh,
        open_gui=args.show_gui,
    )
    print(f"Adaptive coastal mesh written to {mesh_path}")


if __name__ == "__main__":
    main()
