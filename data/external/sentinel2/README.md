# Sentinel-2 L2A windows around the 81 sampling sites (2017-2026)

Descriptive acquisition and first-look products. Code: `reproducibility/v09/sentinel2/`. Raw chips (24 GB, 81 Zarr cubes) stay on IBEX at `/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2/cubes/`.

## Source and processing
- Element84 Earth Search STAC v1, collection `sentinel-2-l2a`, 2017-01-01 to 2026-11-12 (latest scene 2026-11-12).
- `sentinel-2-c1-l2a` (Collection 1) was checked first and rejected: no scenes in 2017, 14 in 2022 over the western sites (222 in `sentinel-2-l2a`). Earth Search `sentinel-2-l2a` mixes processing baselines 00.01 to 05.13 and holds reprocessed duplicates of many tile-dates.
- Window: 2 km x 2 km (200 x 200 px, 10 m) centred on the site, on a 10 m aligned grid of the site's own UTM zone (EPSG 32638/32639/32640). Tiles in neighbouring zones are reprojected onto that single grid.
- Bands B02, B03, B04, B08 (10 m) and B8A, B11, B12 (20 m, bilinear to 10 m); SCL 20 m, nearest. int16 = reflectance x 10000, nodata 0; SCL uint8.
- Duplicates: per (MGRS tile, date) the highest processing baseline is kept. Per UTC date, tiles are mosaicked in baseline-descending order; later tiles only fill pixels not yet covered. All-nodata dates are dropped (3 in total).
- BOA offset: Earth Search lists offset -0.1 on all baseline >= 04.00 items but `earthsearch:boa_offset_applied` tells whether the COG was already shifted. Rule used: subtract 1000 DN only for baseline 04.xx items with the flag False (1,017 scene-dates, 25 Jan 2022 to Oct 2022); items with the flag True, and the few baseline >= 05 items flagged False, are used as delivered. Evidence in `qc_harmonisation_audit.tsv` and the code docstring (same-date pairs of versions compared directly). A first run that subtracted the offset for every baseline >= 04 item double-subtracted the already-harmonised scenes and produced a +0.09 step in B04/B08 in Jan-Feb 2022; it was discarded and everything re-fetched.

## Files
- `sentinel2_scene_summary.tsv.gz`: one row per site x date (70,434 rows). Scene ids, baselines, valid/cloud/shadow fractions, all SCL class shares (`f_scl0..11`), median and p90 of NDVI and MSAVI2, NDVI > 0.10/0.15/0.20 fractions, medians within 100 m and 500 m, B04/B08/B11/B12 medians, and `*_alt` columns for the sensitivity mask. `site` is the label in site_altitudes.tsv, `site_idx` the row number.
- `qc_*.tsv`, `qc_report.json`: scenes per site-year, per-site medians, SCL frequencies, continuity check, harmonisation audit, diagnostics numbers.
- `diag_rain_events.tsv` (313 events, 66 sites with weather), `diag_rain_events_top25_by_depth.tsv`, `diag_ndvi_timeseries.png`.

## Definitions
- Valid pixel: SCL in {4,5,6,7,11} with non-zero B04 and B08. Sensitivity mask (`_alt`): pixels flagged SCL 3/8/9/10 are reinstated when B02, B04 and B11 all lie within max(3 x 1.4826 x MAD, 0.02) of the pixel's own median over its valid observations.
- Clear scene (diagnostic): valid fraction >= 0.5. Rain event: daily precipitation >= 5 mm (`Rain_mm` of `daily_weather_canonical.tsv`, to 2026-02-01); runs of rain days separated by <= 1 dry day are merged (date = first day, depth = sum); events after 2025-11-02 are excluded so the 90-day window has weather.
- Weather exists for 66 of the 81 labels; the 15 sub-site labels (e.g. `47+grass`, `35 + hot spring filter1`) have none and are excluded from the diagnostic.

## Caveats
- SCL flags bright sand as cloud in part of the scenes: 8,385 scenes have cloud fraction > 10%, and in 3,366 of those the sensitivity mask restores > 50% of the window. The mask is spectral-consistency based and is not validated against ground truth.
- Reprocessed (05.xx) scenes are about 3-8% brighter in B04 than the original processing of the same acquisition; the series is not radiometrically seamless across baselines.
- Sites near 48 E and 54 E lie on UTM zone boundaries; they use one grid but mix tiles from two zones, and have ~2x scenes per year (overlapping orbits; 687 to 1,425 scene-dates per site).
- Descriptive only; no causal claims.
