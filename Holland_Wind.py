# Simplified Holland-style hurricane wind estimate using IBTrACS tracks
print("Importing Modules")
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt

output_directory = "C:/Users/Tony/Documents/Fall2026/Geog592/hurricane-analysis/Holland_Examples"
storm_name = "OPHELIA" #CHANGE STORM HERE
storm_year = 2023 #CHANGE YEAR HERE
output_file = f"{output_directory}/{storm_name.lower()}_{storm_year}_holland_wind.png"


def holland_wind(distance, wind, rmw):
    #Simplified + symmetric Holland-style wind profile
    B = 1.5  #Fixed shape parameter: controls how quickly winds decline from the eyewall
    distance = np.maximum(distance, 0.1)  #Avoid division by zero at the storm center
    x = (rmw / distance)**B #Distance relative to the radius of maximum winds
    profile = np.sqrt(x * np.exp(1 - x)) #Equals 1 at rmw and decreases away from it
    return wind * profile #Wind speed in knots, with maximum equal to IBTrACS USA_WIND


def storm_distance(lat1, lon1, lat2, lon2):
    # Great-circle distance between grid cells and the storm center (haversine formula)
    lat1, lon1 = np.radians(lat1), np.radians(lon1)  # Convert degrees to radians
    lat2, lon2 = np.radians(lat2), np.radians(lon2)
    a = np.sin((lat2 - lat1) / 2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2)**2
    return 6371 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))  # Earth radius in km


print("Downloading IBTrACS storm data from NOAA...")
url = "https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv"
track = pd.read_csv(url, skiprows=[1], low_memory=False)  # Skip the row containing units
track["SEASON"] = pd.to_numeric(track["SEASON"], errors="coerce")  # Invalid years become NaN
storm = track[(track["NAME"].str.strip().str.upper() == storm_name.upper()) & (track["SEASON"] == storm_year)].copy()

storm["ISO_TIME"] = pd.to_datetime(storm["ISO_TIME"].str.strip(), errors="coerce")
storm["USA_WIND"] = pd.to_numeric(storm["USA_WIND"], errors="coerce")  # Wind speeds in knots
storm["USA_RMW"] = pd.to_numeric(storm["USA_RMW"], errors="coerce")  # Radius of maximum winds in nautical miles
storm["LAT"] = pd.to_numeric(storm["LAT"], errors="coerce")
storm["LON"] = pd.to_numeric(storm["LON"], errors="coerce")

storm = storm.dropna(subset=["ISO_TIME", "USA_WIND", "LAT", "LON"])
storm = storm[storm["USA_WIND"] > 0]
storm = storm.sort_values("ISO_TIME").drop_duplicates("ISO_TIME").reset_index(drop=True)

if len(storm) < 2:
    raise ValueError(f"Not enough track points for {storm_name} ({storm_year}). Check the storm name and year.")

# Some observations have no reported radius of maximum winds; use an assumed 30 km in those cases
missing_rmw = (storm["USA_RMW"].isna() | (storm["USA_RMW"] <= 0)).sum()
storm["rmw_km"] = storm["USA_RMW"] * 1.852  # Convert nautical miles to kilometers
storm["rmw_km"] = storm["rmw_km"].where(storm["rmw_km"] > 0).fillna(30)

storm = gpd.GeoDataFrame(storm, geometry=gpd.points_from_xy(storm["LON"], storm["LAT"]), crs="EPSG:4326")
print("Storm observations:", len(storm))
print("Observations using assumed 30 km radius:", missing_rmw)

# Create grid around track with 4-degree margin and 0.1-degree spacing
lon = np.arange(storm.geometry.x.min() - 4, storm.geometry.x.max() + 4, 0.1)
lat = np.arange(storm.geometry.y.min() - 4, storm.geometry.y.max() + 4, 0.1)
lon_grid, lat_grid = np.meshgrid(lon, lat)
max_wind = np.zeros(lon_grid.shape)  # Highest wind speed at each grid cell

print("Estimating maximum wind speeds...")
for i in range(len(storm)):
    current = storm.iloc[i]
    distance = storm_distance(lat_grid, lon_grid, current.geometry.y, current.geometry.x)
    wind_speed = holland_wind(distance, current["USA_WIND"], current["rmw_km"])
    max_wind = np.maximum(max_wind, wind_speed)  # Keep maximum, rather than adding winds over time

print("Maximum modeled wind:", round(max_wind.max(), 2), "knots")

print("Downloading county boundaries...")
url = "https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_county_500k.zip"
counties = gpd.read_file(url).to_crs("EPSG:4326")
counties = counties.cx[lon.min():lon.max(), lat.min():lat.max()]

print("Creating wind map...")
fig, ax = plt.subplots(figsize=(10, 8))
plot = ax.contourf(lon_grid, lat_grid, max_wind, levels=20, cmap="YlOrRd", zorder=1)
fig.colorbar(plot, ax=ax, label="Maximum modeled wind speed (knots)")
counties.plot(ax=ax, facecolor="none", edgecolor="gray", linewidth=0.4, zorder=2)
ax.plot(storm.geometry.x, storm.geometry.y, color="red", linewidth=1.5, zorder=3)
ax.set_xlim(lon.min(), lon.max())
ax.set_ylim(lat.min(), lat.max())
ax.set_title(f"Hurricane {storm_name.title()} ({storm_year}): Modeled Wind Speed")
ax.set_xlabel("Longitude")
ax.set_ylabel("Latitude")
fig.savefig(output_file, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved wind map to:", output_file)

# Notes: Simplified symmetric Holland-style profile with fixed B=1.5, not a full Holland (1980)
# gradient-wind or 10 m surface-wind implementation. Missing radii use an assumed 30 km.
# It does not account for storm motion, terrain, asymmetry, or changes between track observations.
