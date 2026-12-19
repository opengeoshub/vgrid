"""
A5 Grid Generator Module

Generates A5 (Adaptive 5) DGGS grids for specified resolutions and bounding boxes with automatic cell generation and validation.

Key Functions:
- a5_gen(): Main grid generation function with bounding box support
- a5_gen_ids(): Same coverage as a5_gen, returns cell IDs only (hex strings)
- a5gen(): User-facing function with multiple output formats
- a5gen_cli(): Command-line interface for grid generation
"""

import argparse
import json

import geopandas as gpd
from tqdm import tqdm
import a5
from a5.core.cell_info import get_num_cells
from vgrid.utils.constants import MAX_CELLS, OUTPUT_FORMATS, STRUCTURED_FORMATS
from vgrid.utils.geometry import dggs_cell_row
from vgrid.utils.io import (
    FULL_WORLD_BBOX,
    validate_a5_resolution,
    validate_bbox,
    convert_to_output_format,
    add_verbose_argument,
)
from vgrid.conversion.dggs2geo.a52geo import a52geo_u64
from vgrid.conversion.dggscompact.a5compact import a5_compact


def _a5_compact_cell_ids(cell_ids, verbose=True):
    """Compact A5 cell IDs via ``a5_compact``."""
    if not cell_ids:
        return []
    as_hex = isinstance(cell_ids[0], str)
    hexes = (
        list(cell_ids) if as_hex else [a5.u64_to_hex(cell_id) for cell_id in cell_ids]
    )
    compacted = a5_compact(hexes, verbose=verbose)
    if as_hex:
        return compacted
    return [a5.hex_to_u64(cell_id) for cell_id in compacted]


def _a5_bbox_ring(min_lon, min_lat, max_lon, max_lat):
    return [
        (min_lon, min_lat),
        (max_lon, min_lat),
        (max_lon, max_lat),
        (min_lon, max_lat),
    ]


def _a5_cell_hexes(resolution, bbox, compact=False, verbose=True):
    """Cell IDs covering ``bbox`` at ``resolution``.

    A partial bbox uses ``a5.polygon_to_cells`` with overlapping containment.
    That call returns a compacted cover, which ``a5.uncompact`` expands when
    ``compact`` is false. A full-world extent uses ``a5.cell_to_children``
    because a single lon/lat ring does not cover the sphere.
    """
    full_world = bbox is None or list(bbox) == list(FULL_WORLD_BBOX)
    if full_world:
        cell_ids = list(a5.cell_to_children(a5.WORLD_CELL, resolution))
        native_compact = False
    else:
        min_lon, min_lat, max_lon, max_lat = validate_bbox(bbox)
        covered = a5.polygon_to_cells(
            _a5_bbox_ring(min_lon, min_lat, max_lon, max_lat),
            resolution,
            {"containment": "overlapping"},
        )
        if compact:
            cell_ids = covered
            native_compact = True
        else:
            cell_ids = a5.uncompact(covered)
            native_compact = False

    hexes = []
    for cell_id in cell_ids:
        if a5.is_compaction_marker(cell_id):
            continue
        if a5.get_resolution(cell_id) < 0:
            continue
        hexes.append(a5.u64_to_hex(cell_id))
    if compact and not native_compact:
        hexes = _a5_compact_cell_ids(hexes, verbose=verbose)
    return hexes


def a5_gen(
    resolution,
    bbox,
    options=None,
    split_antimeridian=False,
    compact=False,
    cell_metrics=False,
    verbose=True,
):
    """
    Generate an A5 DGGS grid for a given resolution and bounding box.

    Args:
        resolution (int): A5 resolution [0..30]
        bbox (list): Bounding box [min_lon, min_lat, max_lon, max_lat]
        options (dict, optional): Options for a52geo.
        split_antimeridian (bool, optional): When True, apply antimeridian fixing to the resulting polygons.
        compact (bool, optional): Enable A5 compact mode to reduce cell count.
    Returns:
        GeoDataFrame: A5 grid cells within the bounding box
    """
    resolution = validate_a5_resolution(resolution)
    cell_hexes = _a5_cell_hexes(
        resolution, bbox, compact=compact, verbose=verbose
    )

    a5_rows = []
    for cell_hex in tqdm(
        cell_hexes, desc="Generating A5 cells", unit=" cells", disable=not verbose
    ):
        cell_id = a5.hex_to_u64(cell_hex)
        cell_polygon = a52geo_u64(
            cell_id, options=options, split_antimeridian=split_antimeridian
        )
        if cell_polygon is None or cell_polygon.is_empty:
            continue
        cell_resolution = a5.get_resolution(cell_id)
        if cell_resolution < 0:
            continue
        num_edges = 5
        if cell_resolution == 1:
            num_edges = 3
        row = dggs_cell_row(
            "a5",
            cell_hex,
            cell_resolution,
            cell_polygon,
            num_edges,
            cell_metrics=cell_metrics,
        )
        a5_rows.append(row)

    return gpd.GeoDataFrame(a5_rows, geometry="geometry", crs="EPSG:4326")


def a5_gen_ids(
    resolution,
    bbox=None,
    options=None,
    split_antimeridian=False,
    compact=False,
    verbose=True,
):
    """
    Return A5 cell IDs (hex strings) for the same cells as `a5_gen`.

    Args:
        resolution (int): A5 resolution [0..30]
        bbox (list, optional): [min_lon, min_lat, max_lon, max_lat]. Defaults to world.
        options (dict, optional): Unused. Geometry options apply in ``a5_gen``.
        split_antimeridian (bool, optional): Unused. Applied when building polygons.
        compact (bool, optional): Enable A5 compact mode to reduce cell count.

    Returns:
        list[str]: A5 cell IDs in hex form. Does not enforce MAX_CELLS.
    """
    resolution = validate_a5_resolution(resolution)
    return _a5_cell_hexes(resolution, bbox, compact=compact, verbose=verbose)


def a5gen(
    resolution,
    bbox=None,
    output_format="gpd",
    options=None,
    split_antimeridian=False,
    compact=False,
    cell_metrics=False,
    verbose=True,
):
    """
    Generate A5 grid for pure Python usage.

    Args:
        resolution (int): A5 resolution [0..30]
        bbox (list, optional): Bounding box [min_lon, min_lat, max_lon, max_lat]. Defaults to None (whole world).
        output_format (str, optional): Output format (gpd, gdf, geojson_dict/json_dict, geojson/json, csv, shp/shapefile, gpkg/geopackage, parquet/geoparquet, or None)
        options (dict, optional): Options for a52geo.
        split_antimeridian (bool, optional): When True, apply antimeridian fixing to the resulting polygons.
        compact (bool, optional): Enable A5 compact mode to reduce cell count.
    Returns:
        Depends on output_format. If None, returns a GeoDataFrame (gpd)
    """
    if bbox is None:
        bbox = [-180, -90, 180, 90]
        num_cells = get_num_cells(resolution)
        if num_cells > MAX_CELLS:
            raise ValueError(
                f"Resolution {resolution} will generate {num_cells} cells which exceeds the limit of {MAX_CELLS}"
            )

    a5_gdf = a5_gen(
        resolution,
        bbox,
        options=options,
        split_antimeridian=split_antimeridian,
        compact=compact,
        cell_metrics=cell_metrics,
        verbose=verbose,
    )

    output_name = f"a5_grid_{resolution}"
    return convert_to_output_format(a5_gdf, output_format, output_name)


def a5gen_cli():
    """CLI interface for generating A5 DGGS."""
    parser = argparse.ArgumentParser(description="Generate A5 DGGS.")
    parser.add_argument(
        "-r", "--resolution", type=int, required=True, help="Resolution [0..29]"
    )

    parser.add_argument(
        "-b",
        "--bbox",
        type=float,
        nargs=4,
        help="Bounding box in the output_format: min_lon min_lat max_lon max_lat (default is the whole world)",
    )
    parser.add_argument(
        "-f",
        "--output_format",
        type=str,
        choices=OUTPUT_FORMATS,
        default="gpd",
    )
    parser.add_argument(
        "-split",
        "--split_antimeridian",
        action="store_true",
        default=False,
        help="Apply antimeridian fixing to the resulting polygons",
    )
    parser.add_argument(
        "-c",
        "--compact",
        action="store_true",
        help="Enable A5 compact mode to reduce cell count",
    )
    parser.add_argument(
        "-options",
        "--options",
        type=str,
        default=None,
        help="JSON string of options to pass to a52geo. "
        "Example: '{\"segments\": 1000}'",
    )
    add_verbose_argument(parser)
    parser.add_argument(
        "-cell_metrics",
        "--cell_metrics",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Include geodesic or graticule cell metrics. Default is off.",
    )

    args = parser.parse_args()

    options = None
    if args.options:
        try:
            options = json.loads(args.options)
        except json.JSONDecodeError as e:
            print(f"Error: Invalid JSON in options: {str(e)}")
            return

    try:
        result = a5gen(
            resolution=args.resolution,
            bbox=args.bbox,
            output_format=args.output_format,
            options=options,
            split_antimeridian=args.split_antimeridian,
            compact=args.compact,
            cell_metrics=args.cell_metrics,
            verbose=args.verbose,
        )
        if args.output_format in STRUCTURED_FORMATS:
            print(result)
    except ValueError as e:
        print(f"Error: {str(e)}")
        return


if __name__ == "__main__":
    a5gen_cli()
