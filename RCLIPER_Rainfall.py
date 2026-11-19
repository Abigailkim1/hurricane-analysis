#R-CLIPER rainfall estimate using IBTrACS hurricane tracks
print("Importing Modules")
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt

output_directory = "C:/Users/Tony/Documents/Fall2026/Geog592/hurricane-analysis/RCLIPER_Examples" #CHANGE TO YOURS
storm_name = "HELENE"  # CHANGE STORM HERE
storm_year = 2024  # CHANGE YEAR HERE
output_file = f"{output_directory}/{storm_name.lower()}_{storm_year}_rcliper_rainfall.png"


def r_cliper(distance, wind):
    # distance in km; maximum sustained wind in knots
    u = 1 + (wind - 35) / 33  # Adjust rainfall parameters based on wind speed
    T0 = -1.1 + 3.96 * u  # Estimated rainfall rate at the storm center
    Tm = -1.6 + 4.8 * u  # Maximum estimated rainfall rate
    rm = 64 - 13 * u  # Distance (km) from the center where rainfall peaks
    re = 150 - 16 * u  # Controls how quickly rainfall decreases beyond rm

    rain = np.where(distance <= rm,
                    T0 + (Tm - T0) * distance / rm,
                    Tm * np.exp(-(distance - rm) / re))
    return np.maximum(rain * 25.4 / 24, 0)  # Convert inches/day to mm/hour; exclude negative rates


def storm_distance(lat1, lon1, lat2, lon2):
    #Great-circle distance between grid cells and the storm center (haversine formula)
    lat1, lon1 = np.radians(lat1), np.radians(lon1) #Convert degrees to radians
    lat2, lon2 = np.radians(lat2), np.radians(lon2)
    a = np.sin((lat2 - lat1) / 2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2)**2
    return 6371 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1))) #Earth radius in km; clip rounding errors


print("Downloading IBTrACS storm data from NOAA...")
url = "https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv"
track = pd.read_csv(url, skiprows=[1], low_memory=False) #Skip the second row containing units

track["SEASON"] = pd.to_numeric(track["SEASON"], errors="coerce") #Invalid years become NaN
storm = track[(track["NAME"].str.strip().str.upper() == storm_name.upper()) & (track["SEASON"] == storm_year)].copy()

storm["ISO_TIME"] = pd.to_datetime(storm["ISO_TIME"].str.strip(), errors="coerce") #Invalid timestamps become NaT
storm["USA_WIND"] = pd.to_numeric(storm["USA_WIND"], errors="coerce") #Invalid wind values become NaN
storm["LAT"] = pd.to_numeric(storm["LAT"], errors="coerce") #Convert latitude to numbers
storm["LON"] = pd.to_numeric(storm["LON"], errors="coerce") #Convert longitude to numbers

storm = storm.dropna(subset=["ISO_TIME", "USA_WIND", "LAT", "LON"])
storm = storm[storm["USA_WIND"] > 0]
storm = storm.sort_values("ISO_TIME").drop_duplicates("ISO_TIME").reset_index(drop=True) #One record per time, in order

if len(storm) < 2:
    raise ValueError(f"Not enough track points for {storm_name} ({storm_year}). Check the storm name and year.")

#Convert latitude/longitude columns into point geometries
storm = gpd.GeoDataFrame(storm, geometry=gpd.points_from_xy(storm["LON"], storm["LAT"]), crs="EPSG:4326")

print("Storm observations:", len(storm))

#Create grid around track with 4-degree margin and 0.1-degree spacing
lon = np.arange(storm.geometry.x.min() - 4, storm.geometry.x.max() + 4, 0.1)
lat = np.arange(storm.geometry.y.min() - 4, storm.geometry.y.max() + 4, 0.1)
lon_grid, lat_grid = np.meshgrid(lon, lat) #Make 2D coordinate grids
total_rain = np.zeros(lon_grid.shape) #Start with zero accumulated rainfall

print("Estimating accumulated rainfall...")
for i in range(len(storm) - 1):
    current = storm.iloc[i] #Current storm observation
    next_point = storm.iloc[i + 1] #Next storm observation
    hours = (next_point["ISO_TIME"] - current["ISO_TIME"]).total_seconds() / 3600 #Time between observations in hours

    distance = storm_distance(lat_grid, lon_grid, current.geometry.y, current.geometry.x) #Grid distances in km
    rain_rate = r_cliper(distance, current["USA_WIND"]) #Rainfall intensity in mm/hour
    total_rain = total_rain + rain_rate * hours #Add rainfall from this interval

print("Maximum modeled rainfall:", round(total_rain.max(), 2), "mm")

#Download US county boundaries from Census
print("Downloading county boundaries...")
url = "https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_county_500k.zip"
counties = gpd.read_file(url).to_crs("EPSG:4326")

#Keep counties within the map area
counties = counties.cx[lon.min():lon.max(), lat.min():lat.max()]

print("Creating rainfall map...")
fig, ax = plt.subplots(figsize=(10, 8))

plot = ax.contourf(lon_grid, lat_grid, total_rain, levels=20, cmap="Blues", zorder=1) #Map total rainfall
fig.colorbar(plot, ax=ax, label="Accumulated rainfall (mm)")

counties.plot(ax=ax, facecolor="none", edgecolor="gray", linewidth=0.4, zorder=2) #County outlines over rainfall
ax.plot(storm.geometry.x, storm.geometry.y, color="red", linewidth=1.5, zorder=3) #Overlay hurricane track

ax.set_xlim(lon.min(), lon.max())
ax.set_ylim(lat.min(), lat.max())
ax.set_title(f"Hurricane {storm_name.title()} ({storm_year}): R-CLIPER Rainfall")
ax.set_xlabel("Longitude")
ax.set_ylabel("Latitude")

fig.savefig(output_file, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved rainfall map to:", output_file)


# Notes: This uses original IBTrACS observation intervals rather than interpolated positions.
# R-CLIPER estimates rainfall from storm intensity and distance, rather than observed rainfall.
#AI was used for some aspects of the functions while transitioning from R to Python - the grid around track, the math in storm_distance function.