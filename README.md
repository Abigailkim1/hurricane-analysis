# hurricane-analysis
Our final project for GEOG 592 (GIS Programming) automating GIS processes for analyzing hurricane data. 

## R-CLIPER Rainfall Model

R-CLIPER (Rainfall Climatology and Persistence) estimates rainfall intensity using the hurricane's maximum sustained wind speed and the distance from its center. It calculates rainfall rates across a geographic grid for each recorded storm position, then multiplies the rates by the time between observations and adds them to estimate accumulated rainfall in millimeters.

- **Limitation:** Assumes a symmetric rainfall pattern and does not explicitly account for terrain or other atmospheric influences. The current code uses original IBTrACS observation intervals rather than interpolated positions.

## Holland-Style Wind Model

The simplified Holland-style model estimates how wind speed varies with distance from the hurricane's center using storm intensity and the radius of maximum winds. It calculates a wind field at each recorded storm position and keeps the highest modeled wind speed at each grid cell, producing a map of maximum estimated wind speed in knots.

- **Limitation:** Uses a simplified, symmetric wind profile rather than a full pressure-based surface-wind model; missing radius-of-maximum-winds values may require assumptions.

## Running the Scripts

Install the required Python packages: `numpy`, `pandas`, `geopandas`, and `matplotlib`. In each script, change `storm_name` and `storm_year` to select a hurricane. Set `output_directory` to an existing folder where the PNG maps should be saved. An internet connection is needed to read the NOAA IBTrACS CSV and Census county boundaries.

## Data Sources

- [NOAA IBTrACS](https://www.ncei.noaa.gov/products/international-best-track-archive)
- [U.S. Census Bureau Cartographic Boundary Files](https://www.census.gov/geographies/mapping-files/time-series/geo/cartographic-boundary.html)