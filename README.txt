This repository contains code to conduct the first two steps of the PollenPixel workflow (pollen to land cover and land cover to source area).

The pipeline can be executed by just downloading the repository and running the script main.R. Input data and packages will be downloaded and installed automatically. 

Set NODES in main.R to control workers throughout preprocessing, regression
fitting, and pixel flow. Task-based pools use fewer workers when there are fewer
tasks. When sourcing an individual stage, set NODES first in the same R session.
Legacy nrCores/n_workers function arguments are retained for compatibility;
NODES controls the worker count. Regression fitting creates and closes its own
pool and resets foreach to sequential execution when finished.

Results will be stored in a newly created directory "landcoverchange".

Modern global land-cover areas
------------------------------
Run python scripts/modern_landcover_areas.py (requires NumPy and Rasterio).
This summarizes the original global 2020 C3S land-cover raster, grouping its
classes using CLASS_GROUPS in the script. It writes
postprocessing/modern_landcover_areas_grouped.csv with class_code (reconstruction code),
original_cci_codes, class_name, pixel_count, area_km2, and percent_of_valid_area.
Codes 0 and 9999 stay unchanged if present as valid values. Water and snow/ice
are included; NoData/masked pixels are excluded.
Percentages refer to all valid map area, including water. Documented classes
with no pixels are reported with zero area.

Pixel areas account for latitude on the WGS84 ellipsoid, using the actual pixel
boundaries rather than assuming every pixel is 300 m by 300 m. The global map
is read in strips to limit memory use. Areas and pixel counts are summed by
reconstruction code without reprojecting or resampling the raster.
Optional --raster and --output arguments override the input and CSV paths.
Use --original-classes to report the original CCI classes and metadata names.
The input must be a single-band uint8, north-up EPSG:4326 raster.
Run python -m unittest discover -s tests -p test_modern_landcover_areas.py
to check area conservation, latitude weighting, class labels, and NoData handling.

Time-specific ice cover
----------------------
Data preparation downloads the GLAC ice simulation (approximately 774 MiB) to
input/data/global_maps/ice_cover. Existing input installations also receive this
download. The shared configuration and ice helpers are in scripts/ice_cover.R.

The ICEM layer for an age in years is ICEM_((26100 - age) / 100). The modern
initialization uses age 0 (ICEM_261); its existing output label remains -1000.
Both ICEM_1..ICEM_261 names and GDAL's ICEM_T122KP11 coordinate names are
supported. Coordinate names must describe the complete ordered -26..0 axis;
the reconstruction still uses the ordinal age mapping above. A valid existing
.part download is checked and reused on restart instead of downloaded again.
Each requested layer must exist exactly. The pipeline rotates the source's
0-360 degree longitude grid, classifies values greater than zero as ice, and
aligns categorical masks to each site's grid using terra and nearest neighbors.
Missing ice data anywhere in the exported grid cause an error.

At each destination age, transport counts and pixel switches use only pixels
that are ice-free at that age. Vegetation targets describe proportions within
that available modeled land. Integer target counts conserve the eligible pixel
total; rounding residuals are assigned by largest remainder, with class-ID ties.

Modern ice is permanent: both class 220 in the modern land-cover map and ice
in the simulation's modern mask remain ice at every reconstruction age. These
pixels never receive vegetation states or enter transport. Each age combines
this permanent footprint with its prescribed glacial mask. Additional ice can
retreat, restoring the underlying vegetation or static class. Exported ice is
class 220; ice is never a vegetation target. Ice is the final overlay across
the complete grid, overriding water, static land, and missing background cells.
Water, bare areas, no-data cells, and lichens/mosses retain their underlying
values and reappear unchanged when ice retreats. They never enter vegetation
allocation, even when exposed by retreating ice.

Lichens and mosses (140) are excluded by policy when class definitions are
loaded; the workbook itself is not edited. These pixels stay 140 when ice-free
and display 220 when covered. Class 140 is excluded from calibration, prediction,
RDA centroids, and transport. Modern ice cells receive no vegetation seeds.

Run main.R to rebuild and execute the complete workflow. On the first run after
this change, incompatible class-dependent preprocessing caches are invalidated.
The pixel-flow script rejects outdated preprocessing rather than reusing it.
Compatible subsequent runs reuse preprocessing, aligned masks, and flow outputs.
The static-140 revision requires recalibration and new flow outputs. Run main.R;
there is no need to delete landcoverchange. Compatible existing binary ice masks
can be reused because their geometry and ice status have not changed.

Per-site outputs include:
  summaryResults/class_140_status.csv: explicit policy exclusion, original
    pixel counts, and confirmation that no 140 pixels were converted.
  summaryResults/ice_cover_log.csv: ice coverage, source-point/source-area
    overlap, newly covered/exposed pixels, unique exposed pixels, and switches.
    newly_exposed_pixels and unique_exposed_pixels refer to modeled vegetation
    cells. Fields prefixed grid_ count the whole exported grid, including water,
    lichens/mosses, bare areas, and missing background. Water and lichen overlap
    counts show where the prescribed ice overlay covers those static classes.
  summaryResults/vegetation_proportions.csv: requested and realized ice-free
    vegetation shares and pixel counts at each age.
  psaChange/psaPixelFlow_new.rda: internal vegetation states, pixel IDs, mask
    paths, age lookup, source checksum, and configuration provenance.
  psaChange/LcovOut_new.rda and LcovOut_new.tif: maps displaying ice as 220.
  iceMasks/: aligned prescribed simulation masks (0 = ice-free, 1 = ice).
    The reconstruction adds permanent modern ice in memory. The saved
    psaPixelFlow object includes this permanent_ice vector; coverage and exposure
    diagnostics describe the combined masks used for output and transport.
The project-level preprocessing_status.csv records each selected site's
preprocessing status, stage, and error message. The standard run reads all sites
in ala_sites.txt and records sites with missing metadata as skipped. Other
preprocessing failures stop the workflow before pixel flow starts. A retry with
the same preprocessing fingerprint can reuse saved intermediate results. Pixel
flow requires a completion manifest. The project-level ice_flow_status.csv
records completed, cached, or failed pixel-flow sites.

Pixel flow caps historical target ages at the oldest ice layer, 26,000 years
for the supplied simulation. When a site has only a 500-year historical
prediction, that target is used. Full land-cover predictions stay in the
preprocessing files. To retry failed rows from ice_flow_status.csv, set NODES
and RETRY_FAILED_FLOW <- TRUE in R before sourcing
scripts/02_PixelFlow_parallel_noOptim_LS.R. The report retains other sites.

To reuse existing preprocessing despite a missing or different fingerprint,
set IGNORE_PREPROCESSING_FINGERPRINT <- TRUE before sourcing the pixel-flow
script directly. This does not bypass preprocessing when running main.R.
Required files, vegetation class consistency, static-class exclusions, and
valid targets are still checked. This option does not establish that the old
calibration used the current policy; it explicitly accepts unverified provenance.
The saved preprocessing fingerprint is never replaced. The ice_cover_log.csv
and saved psaPixelFlow object record preprocessing_fingerprint_verified.

For example, to retry only previously failed reconstruction sites:
  NODES <- 5
  RETRY_FAILED_FLOW <- TRUE
  IGNORE_PREPROCESSING_FINGERPRINT <- TRUE
  source("scripts/02_PixelFlow_parallel_noOptim_LS.R")

Prediction omits non-finite pollen rows at ages up to 500 years, outside the
pixel-flow target ages. PSA 16238 is capped at 26,000 years for pixel flow. Its
full-age predictions are preserved separately in summaryResults. When an RDA
density grid has zero mass for a class, the grid is extended to include the
calibration scores and evaluated again with the same bandwidths.
Ice reaching a pollen source is logged; it does not currently adjust its targets.
Source-point cell indices, source-polygon boundary fractions, and area weights
are prepared once per site. Each age reuses them with the ice-status vector
already loaded for allocation, avoiding repeated projection, cell-area
calculations, and exact polygon extraction. Source-area overlap remains weighted
by the same cell areas and boundary fractions.

The current ElasticNet workflow does not require Keras or TensorFlow at startup.
The optional legacy KLD metric checks for Keras only if that metric is requested.

Validation
----------
From the repository root, run Rscript tests/ice_cover.R. Tests cover masked
transport, frozen states, integer allocation, centroid seeds, static classes,
and raster rotation. When the downloaded simulation exists, they also check real
ICEM layers and alignment. If the existing PSA 206 preprocessing files are
available, a tiny temporary crop exercises site allocation, export, and caching;
production site results are not overwritten. This fixture reuses existing
training samples to refit a test RDA without 140, using synthetic target shares.
It does not replace full production recalibration under the revised policy.

On Windows, configure_spatial_runtime() selects terra's bundled projection data
for the current R process and its workers. This prevents inherited PostgreSQL/
PostGIS PROJ_LIB or GDAL_DATA settings from causing projection failures. It does
not change persistent Windows settings or the PostgreSQL installation. Other
platforms retain their existing spatial runtime configuration.

The implementation decisions and review history are in
notes/ICE_COVER_IMPLEMENTATION_PLAN.md.
