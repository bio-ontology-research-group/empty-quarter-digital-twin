# Weather source records

The model uses the bundled, checksum-verified weather library in
`../weather_library/`. Its provenance records the Open-Meteo archive variables,
66 sites, local timezone, retrieval timestamps (11 November 2026), source-response
hashes, completeness checks and library checksum. `make numbers verify` uses
this frozen library and does not request live weather.

The original compressed API responses and the requested archive model selection
are not bundled. The provenance establishes the provider and variables, but does
not establish a specific ERA5 model selection. Rebuilding the library from API
responses is a separate upstream step; a fresh API request is not an exact replay.
