import os
import sys
import re
import glob
import math
import gc
import pandas as pd
import geopandas as gpd
from shapely.geometry import Polygon
from shapely.ops import unary_union
from tifffile import imread
import matplotlib.pyplot as plt

# Line-buffer stdout for the SLURM log
sys.stdout.reconfigure(line_buffering=True)

os.chdir("/gpfs/projects/b1169/boles/als_cns_visium")

# 03a_make_spot_gdfs.py's output (one GDF of ST spots per sample)
spot_gdf_dir = "/gpfs/projects/b1169/boles/als_cns_visium/data/03a_make_spot_gdfs/"

# Halo annotations of anatomical regions, one subfolder per annotated region
annotations_dir = "/gpfs/projects/b1169/boles/als_cns_visium/data/halo_annotations/anatomy/"

data_dir = "/gpfs/projects/b1169/boles/als_cns_visium/data/03b_make_halo_gdfs/"
results_dir = "/gpfs/projects/b1169/boles/als_cns_visium/results/03b_make_halo_gdfs/"
os.makedirs(data_dir, exist_ok=True)
os.makedirs(results_dir, exist_ok=True)

# Define path to images
img_dir = "/gpfs/projects/b1042/Gate_Lab/boles/als_motor_circuit_visium/images_for_alignment/"

# Samples excluded from the cohort in 01_obj_creation.R
exclude = ["137-1", "137-2", "AN16-1", "AN68-1", "AN68-2", "AN69-7", "AN69-8"]

# A spot is called "in" a region if more than this fraction of its area is covered
OVERLAP_THRESHOLD = 0.5

# Downsample factor for image crops in the combined per-category figures
DOWNSAMPLE = 5

PLOT_DPI = 150

def convert_to_polygon(geom):

  # Skip if not at least 3 points
  unique_coords = list(dict.fromkeys(geom.coords))
  if len(unique_coords) < 3:
    return None

  # Convert to Polygon
  poly = Polygon(geom)

  # Fix invalid polygons
  if not poly.is_valid:
    poly = poly.buffer(0)
  if not poly.is_valid:
    print("Polygon still not valid")
    return None
  else:
    return poly

categories = sorted(
  d for d in os.listdir(annotations_dir)
  if os.path.isdir(os.path.join(annotations_dir, d))
)

print(f"Found {len(categories)} annotation categories: {', '.join(categories)}")

# Cache each sample's spot GDF so it's only read once across categories
spot_gdf_cache = {}

def load_spot_gdf(sample):
  if sample not in spot_gdf_cache:
    path = f"{spot_gdf_dir}{sample}/gdf_spots/gdf.parquet"
    if not os.path.exists(path):
      print(f"No spot GDF found for {sample} at {path} -- has 03a_make_spot_gdfs.py been run for it?")
      spot_gdf_cache[sample] = None
    else:
      spot_gdf_cache[sample] = gpd.read_parquet(path)
  return spot_gdf_cache[sample]

# One combined results table per sample, one boolean column per annotated category
sample_results = {}

for category in categories:

  category_dir = f"{annotations_dir}{category}/"
  geojson_files = sorted(glob.glob(f"{category_dir}*.geojson"))

  print(f"== {category} ({len(geojson_files)} samples) ==")

  # Collected here, then plotted together into one combined figure per category
  plot_entries = []

  for j, geojson_file in enumerate(geojson_files):

    # Recover sample id by splitting on the scan-number suffix
    filename = os.path.basename(geojson_file)
    sample = re.split(r"_Scan[0-9]+", filename)[0]

    if sample in exclude:
      print(f"  [{j + 1}/{len(geojson_files)}] Skipping {sample} -- excluded from cohort")
      continue

    print(f"  [{j + 1}/{len(geojson_files)}] {sample}")

    spot_gdf = load_spot_gdf(sample)
    if spot_gdf is None:
      continue

    # Load ROIs
    rois = gpd.read_file(geojson_file)

    # Check initial data type
    if not (rois.geometry.type == 'LineString').all():
      print(f"  [{j + 1}/{len(geojson_files)}] {sample}: not all annotations are LineString before transformation, skipping")
      continue

    # Remove CRS
    rois = rois.set_crs(None, allow_override=True)

    # Drop Halo's bookkeeping columns, keeping only geometry
    rois = rois[["geometry"]]

    # Convert ROIs to Polygons
    rois["geometry"] = rois.geometry.apply(convert_to_polygon)

    # Remove empty/invalid geometries
    rois = rois[rois.geometry.notnull() & ~rois.geometry.is_empty]

    if len(rois) == 0:
      print(f"  [{j + 1}/{len(geojson_files)}] {sample}: no valid polygons after conversion, skipping")
      continue

    # Save ROI GDF as GeoParquet
    sample_dir = f"{data_dir}{sample}/"
    os.makedirs(f"{sample_dir}gdf_halo", exist_ok=True)
    rois.to_parquet(f"{sample_dir}gdf_halo/{category}.parquet")

    # Identify ST spots with >OVERLAP_THRESHOLD of their area covered by this region
    roi_union = unary_union(rois.geometry)
    spot_area = spot_gdf.geometry.area
    overlap_area = spot_gdf.geometry.intersection(roi_union).area
    in_roi = (overlap_area / spot_area) > OVERLAP_THRESHOLD

    if sample not in sample_results:
      sample_results[sample] = pd.DataFrame(index=spot_gdf["barcode"].values)
      sample_results[sample].index.name = "barcode"
    sample_results[sample][f"in_{category}"] = in_roi.values

    plot_entries.append((sample, spot_gdf, rois, in_roi))

  # Combined diagnostic figure for this category: one panel per annotated sample
  if len(plot_entries) == 0:
    print(f"  No samples produced valid ROIs for {category}, skipping its plot")
    continue

  print(f"  Saving combined plot for {category} ({len(plot_entries)} panels)")

  ncols = math.ceil(math.sqrt(len(plot_entries)))
  nrows = math.ceil(len(plot_entries) / ncols)
  fig, axes = plt.subplots(nrows, ncols, figsize=(3 * ncols, 3 * nrows), squeeze=False)
  axes = axes.flatten()

  for ax, (sample, spot_gdf, rois, in_roi) in zip(axes, plot_entries):

    img = imread(f"{img_dir}{sample}.tiff")

    minx, miny, maxx, maxy = spot_gdf.geometry.total_bounds
    minx = max(0, int(minx) - 100)
    maxx = min(img.shape[1], int(maxx) + 100)
    miny = max(0, int(miny) - 100)
    maxy = min(img.shape[0], int(maxy) + 100)

    img_window = img[miny:maxy, minx:maxx]

    ax.imshow(img_window[::DOWNSAMPLE, ::DOWNSAMPLE], extent=[minx-0.5, maxx-0.5, maxy-0.5, miny-0.5])

    # Plot ROIs
    rois.plot(ax=ax, facecolor="#FFDBBB", alpha=0.4)

    # Plot ST spots in this category's region
    spot_gdf[in_roi].plot(ax=ax, facecolor="#003151", alpha=0.4)

    ax.set_xlim(minx, maxx)
    ax.set_ylim(miny, maxy)
    ax.axis("off")
    ax.set_title(sample, fontsize=8)

    del img, img_window
    gc.collect()

  for ax in axes[len(plot_entries):]:
    ax.axis("off")

  fig.suptitle(category)
  fig.savefig(f"{results_dir}{category}.png", format="png", dpi=PLOT_DPI, bbox_inches="tight")
  plt.close(fig)
  del fig
  gc.collect()

print(f"Saving combined results tables for {len(sample_results)} samples")

# Save one combined results table per sample
for sample, df in sample_results.items():
  sample_dir = f"{data_dir}{sample}/"
  os.makedirs(f"{sample_dir}results", exist_ok=True)
  df.to_csv(f"{sample_dir}results/in_roi.csv")

print("Done")
