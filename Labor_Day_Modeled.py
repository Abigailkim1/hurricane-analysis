# R-CLIPER rainfall and simplified Holland-style wind using NOAA IBTrACS tracks
# Model a original hurricane and a hypothetical version with stronger winds
print("Importing Modules")
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt

output_directory = "C:/Users/Tony/Documents/Fall2026/Geog592/hurricane-analysis"

storm_name = "LABOR DAY HURRICANE"
storm_year = 1935
wind_increase = 15  # CHANGE HERE to test a hypothetical percent increase in wind speed

#Labor Day (1935) is UNNAMED in IBTrACS, so we identify that storm by its unique ID.
if storm_name.upper() == "LABOR DAY HURRICANE" and storm_year == 1935:
    storm_id = "1935241N23291"
else:
    storm_id = ""

file_name = storm_name.lower().replace(" ", "_")  # Make a filename without spaces


def r_cliper(distance, wind):
    # Distance in km and maximum sustained wind in knots
    u = 1 + (wind - 35) / 33  # Adjust rainfall parameters based on wind intensity
    T0 = -1.1 + 3.96 * u  # Estimated rainfall rate at the storm center
    Tm = -1.6 + 4.8 * u  # Estimated peak rainfall rate
    rm = max(5, 64 - 13 * u)  # Radius of peak rainfall (km)
    re = max(20, 150 - 16 * u)  # Distance controlling rainfall decrease (km)
    rain = np.where(distance <= rm,
                    T0 + (Tm - T0) * distance / rm,
                    Tm * np.exp(-(distance - rm) / re))
    return np.maximum(rain * 25.4 / 24, 0)  # Convert inches/day to mm/hour; exclude negative values


def storm_distance(lat1, lon1, lat2, lon2):
    # Great-circle distance between each grid cell and the storm center (km)
    lat1, lon1 = np.radians(lat1), np.radians(lon1)  # Convert degrees to radians
    lat2, lon2 = np.radians(lat2), np.radians(lon2)
    a = np.sin((lat2 - lat1) / 2)**2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2)**2  # Haversine formula
    return 6371 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))  # Earth's radius is about 6371 km


def holland_wind(distance, max_wind, rmw):
    # Simplified Holland-style wind profile (not the full pressure-based Holland model)
    r = np.maximum(distance, 1)  # Avoid dividing by zero at the storm center
    b = 1.5  # Assumed shape of wind profile
    q = (rmw / r)**b  # Compare distance to the radius of maximum winds
    return max_wind * np.sqrt(q * np.exp(1 - q))  # Estimate wind speed in knots


print("Downloading IBTrACS storm data from NOAA...")
url = "https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv"
track = pd.read_csv(url, skiprows=[1], low_memory=False)  # Skip second row, which contains units

if storm_id:
    storm = track[track["SID"].astype(str).str.strip() == storm_id].copy()  # Select unnamed Labor Day Hurricane
else:
    track["SEASON"] = pd.to_numeric(track["SEASON"], errors="coerce")  # Invalid years become NaN
    storm = track[(track["NAME"].str.strip().str.upper() == storm_name.upper()) &
                  (track["SEASON"] == storm_year)].copy()  # Select the named hurricane and year

for column in ["USA_WIND", "USA_RMW", "LAT", "LON"]:
    storm[column] = pd.to_numeric(storm[column], errors="coerce")  # Invalid numbers become NaN
storm["ISO_TIME"] = pd.to_datetime(storm["ISO_TIME"].str.strip(), errors="coerce")  # Invalid times become NaT
storm = storm.dropna(subset=["ISO_TIME", "LAT", "LON", "USA_WIND"])  # Need time, position, and wind
storm = storm[storm["USA_WIND"] > 0]
storm = storm.sort_values("ISO_TIME").drop_duplicates("ISO_TIME").reset_index(drop=True)  # Put positions in time order

if len(storm) < 2:
    raise ValueError(f"Not enough observations for {storm_name} ({storm_year}). Check the storm name and year.")

# IBTrACS USA_RMW is in nautical miles. Use 30 km when the value is missing.
missing_rmw = storm["USA_RMW"].isna() | (storm["USA_RMW"] <= 0)
storm["RMW_KM"] = storm["USA_RMW"].where(~missing_rmw, 30 / 1.852) * 1.852
print("Storm observations:", len(storm))
print("Observations using assumed 30 km wind radius:", missing_rmw.sum())

storm = gpd.GeoDataFrame(storm, geometry=gpd.points_from_xy(storm["LON"], storm["LAT"]), crs="EPSG:4326")  # Map points

# Same grid for the original and hypothetical scenarios
lon = np.arange(storm.geometry.x.min() - 4, storm.geometry.x.max() + 4, 0.1)
lat = np.arange(storm.geometry.y.min() - 4, storm.geometry.y.max() + 4, 0.1)
lon_grid, lat_grid = np.meshgrid(lon, lat)  # Two-dimensional longitude and latitude grids

for scenario in ["original", "hypothetical"]:
    if scenario == "original":
        wind_multiplier = 1.0  # Keep the recorded maximum wind speeds
        scenario_label = "Original"
    else:
        wind_multiplier = 1 + wind_increase / 100  # Increase wind speeds by the selected percent
        scenario_label = f"Hypothetical (+{wind_increase}% winds)"

    print("Modeling:", scenario_label)
    total_rain = np.zeros(lon_grid.shape)  # Rainfall starts at zero and accumulates
    max_wind = np.zeros(lon_grid.shape)  # Save the highest wind at each grid cell

    for i in range(len(storm)):
        current = storm.iloc[i]  # Current hurricane position
        wind = current["USA_WIND"] * wind_multiplier  # Original or increased wind speed
        distance = storm_distance(lat_grid, lon_grid, current.geometry.y, current.geometry.x)  # Distance in km

        wind_field = holland_wind(distance, wind, current["RMW_KM"])  # Wind at each grid cell
        max_wind = np.maximum(max_wind, wind_field)  # Keep the highest value, do not add winds over time

        if i < len(storm) - 1:
            next_point = storm.iloc[i + 1]
            hours = (next_point["ISO_TIME"] - current["ISO_TIME"]).total_seconds() / 3600  # Interval in hours
            if hours > 0:
                total_rain = total_rain + r_cliper(distance, wind) * hours  # Add rainfall for the interval

    # Save a separate rainfall map and wind map for each scenario
    for model, values, color, units in [
        ("rcliper_rainfall", total_rain, "Blues", "Accumulated rainfall (mm)"),
        ("holland_wind", max_wind, "YlOrRd", "Maximum modeled wind (knots)")
    ]:
        fig, ax = plt.subplots(figsize=(10, 8))
        plot = ax.contourf(lon_grid, lat_grid, values, levels=20, cmap=color)  # Map model estimates
        fig.colorbar(plot, ax=ax, label=units)
        ax.plot(storm.geometry.x, storm.geometry.y, color="red", linewidth=1.5)  # Plot hurricane center track
        ax.set_xlim(lon.min(), lon.max())
        ax.set_ylim(lat.min(), lat.max())
        ax.set_title(f"{storm_name.title()} ({storm_year}): {model.replace('_', ' ').title()}\n{scenario_label}")
        ax.set_xlabel("Longitude")
        ax.set_ylabel("Latitude")
        output_file = f"{output_directory}/{file_name}_{storm_year}_{scenario}_{model}.png"  # Automatic filename
        fig.savefig(output_file, dpi=300, bbox_inches="tight")
        plt.close(fig)  # Close each map after saving
        print("Saved:", output_file)

print("Done! :)")

# Sources: NOAA IBTrACS v04r01.
# Both models are simplified, symmetric estimates. The stronger-wind scenario is hypothetical.
# AI use: Helped translate parts of the rainfall model from R to Python, write the grid/distance calculations