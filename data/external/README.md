# Independent external observations

These files are primary-source supplementary data for cross-environment tests.
The publisher metadata and retrieval URLs are in `pmc-supplement-manifest.json`;
each file is bound to a SHA-256 and publisher MD5. The three studies are CC BY.
The associated article XML records the methods and attribution. Sources were
retrieved on 29 October 2026 through the public PMC cloud interface.

| Study | Data used | Interpretation |
|---|---|---|
| Buzzard et al. 2022, [doi:10.7717/peerj.12966](https://doi.org/10.7717/peerj.12966) | Supplements 7–8 and analysis scripts 10–11 | 48 Sonoran incubation bottles and 64 field collars; use corrected `Hydrogen.Uptake`, reverse sign for positive uptake |
| Tribbia et al. 2026, [doi:10.1128/aem.00265-26](https://doi.org/10.1128/aem.00265-26) | Tables S1, S7 and S8 | Ten Namib sites, 50 wet rates and ten quantified dry rates from two sites; no zero imputation at other dry sites |
| Jordaan et al. 2020, [doi:10.1128/mSystems.01131-20](https://doi.org/10.1128/mSystems.01131-20) | Table S4 | Descriptive three-family hydrogenase comparison in Australian, Namib, Gobi and Mojave soils; study-specific assays and normalizers |

Reji et al.'s forest, meadow and sand bottle series remains in
`../sources/reji-bottles.txt`, with its commit-pinned URL and checksum in the
source manifest. That study informed the activation threshold and is labelled
a development source, including when testing transfer between its soils.

The retrospective protocol is `reviews/v05/external-evaluation-protocol.md`.
Run `uv run python reproducibility/v05/reproduce.py` from the repository root.
It needs no network after dependency/reasoner installation. The optional
`fetch_pmc_cloud.py` acquisition script uses the publisher's declared cloud
metadata and verifies original checksums; it is not run during reproduction.

Measurement boundaries matter: historical Namib field water potentials are not
bottle measurements; gravimetric water content requires density for conversion
to volumetric water content; gene-copy measures and biomass-normalized bottle
rates are not interchangeable with areal ecosystem flux.

## Inputs of the external test of the capacity-to-rate link

`trace_gas_external/` holds what `reproducibility/v09/external_test/` reads: the tidy
tables of measured uptake of Ortiz et al. 2021, Ray et al. 2022 and Hutchinson et al.
2026 (`*_tidy.tsv`), the ENA run metadata of their sequencing projects
(`ena_run_metadata/`), the crosswalk from published sample names to runs
(`sample_run_crosswalk.tsv`), one supplementary workbook of the Ortiz et al. preprint
(`ortiz2021/biorxiv_preprint/media-9.xlsx`) and the rate tables of the public analysis
repository of Hutchinson et al. (github.com/micro-ry/Antarctic-soils-thermal-sensitivity,
commit faade18, with its licence). The other publisher supplements of the three studies
are not bundled.

## Cluster-hosted reanalysis and climate archives

Large multi-depth weather and global climate archives remain on the cluster and are listed in `cluster_inputs_manifest.json` with source URLs, versions and SHA-256 digests: explicit hourly ERA5-Land four-depth soil temperatures (0--7, 7--28, 28--100 and 100--255 cm; doi:10.5194/essd-13-4349-2021) and paired explicit ERA5 daily precipitation and reference evapotranspiration (doi:10.1002/qj.3803) retrieved via Open-Meteo for the 66 sites (152 paired site-years covering all 66 sites in 2022--2023 and 20 sites in 2024), together with 30 complete monthly CMIP6 Zarr archives (five prespecified GCMs, member `r1i1p1f1`, `tas` and `pr` for `historical`, `ssp245` and `ssp585`; 4.78 GB total; doi:10.5194/gmd-9-1937-2016, doi:10.5194/gmd-9-3461-2016). Derived per-site anomalies and scenario result tables are bundled under `reviews/v10/`.
