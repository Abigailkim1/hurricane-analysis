#!/usr/bin/env python
# coding: utf-8

# ### Hurricane Projection Using RCLIPER, Holland, IBTRACS, & Storm Surge
# 
# This is the finalized workflow for the hurricane projection tool. 
# This workflow combines IBTRACs hurricane tract data, along with RCLIPER rainfall 
# and Holland windspeed projection models to predict the impacts of any given hurricane 
# tract at any given hurricane intensity (category), as measured in terms of rainfall, windspeed, and storm surge. 
# 
# In theory, this function would work given any futuristic hurricane tract, 
# but as we are not capable of producing new tracts, 
# therefore this workflow merely adapts projected data (rain, wind, and storm surge) 
# onto existing hurricane tracts (sourced from IBTRACS). 

# This code requires the user installation of the following packages: 
# numpy 
# pandas 
# geopandas 
# matplotlib 
# rasterio 
# shapely


# Hurricane Impact Mapping
#
# Inputs: IBTrACS historical track + hypothetical intensity

# Outputs:
#   1. SLOSH storm surge inundation potential
#   2. R-CLIPER projected rainfall
#   3. Holland-style projected wind speed

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
import rasterio
import os

from pathlib import Path
from rasterio.windows import from_bounds, Window
from rasterio.transform import Affine
from rasterio.transform import array_bounds
from shapely.geometry import LineString


# Main function that is used to generate three hypothetical hurricane maps (rainfall, windspeed, & storm surge).
#
# Parameters:
# storm_name = the name name of an atlantic hurricane in IBTrACS.
# storm_year = the year that the selected storm occurred
# landfall_category = the hypothetical category (1-5) of the hurricane when it makes landfall, a measure of intensity for rain & wind projections
# output_directory = the folder where the user wants the map to be saved
# raster_directory = the folder containing all of the downloaded slosh rasters
# grid_spacing = the grid spacing in degrees for the wind and rainfall
# map_margin = degrees added around the track for the wind and rain map visualization
# hours_before_landfall = controls the amount of track mapped before the hurricane achieves landfall. Can be manipulated by user if desired to view more (>12) or less (<12) track in the ocean. 
# hours_after_landfall = controls the amount of track mapped after the hurricane achieves landfall. Can be manipulated by user if want to see more or less inland storm. 
# intensity_duration = controls how long the hurricane maintained similar strength (within the same category)
# max_raster_dimension = maximum width or height of cropped SLOSH raster.
def hurricane_hazard_maps(
    storm_name,
    storm_year,
    landfall_category,
    output_directory,
    raster_directory,
    grid_spacing=0.1,
    map_margin=2.5,
    hours_before_landfall=12,
    hours_after_landfall=100,
    intensity_duration=48,
    max_raster_dimension=3000
):


    # checking to make sure user inputs are correctly formatted
    storm_name = storm_name.strip().upper()

    if landfall_category not in [1, 2, 3, 4, 5]:
        raise ValueError("Landfall category must be 1, 2, 3, 4, or 5.")

    if grid_spacing <= 0:
        raise ValueError("Grid spacing must be greater than zero.")

    if intensity_duration <= 0:
        raise ValueError("Intensity duration must be greater than zero.")

    output_directory = Path(output_directory)
    raster_directory = Path(raster_directory)

    output_directory.mkdir(parents=True,exist_ok=True)

    print("HURRICANE SCENARIO HAZARD MAPPING")

    print("Storm:", storm_name)
    print("Year:", storm_year)
    print("Hypothetical category:", landfall_category)


    # Downloading IBTRACS track data 
    print("\nDownloading IBTrACS data...")

    ibtracs_url = ("https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv")

    track_data = pd.read_csv(ibtracs_url, skiprows=[1], low_memory=False)

    track_data["SEASON"] = pd.to_numeric(track_data["SEASON"], errors="coerce")

    track_data["NAME"] = (track_data["NAME"].astype(str).str.strip().str.upper())

    storm = track_data[
        (track_data["NAME"] == storm_name) &
        (track_data["SEASON"] == storm_year)
    ].copy()

    if storm.empty:
        raise ValueError(f"No IBTrACS records found for {storm_name} in ({storm_year}). Please double check the storm name and year :)" )


    # Cleaning track coordinates & time to ensure smooth mapping (rainfall and wind data not needed as historical data not used for projection)
    print("Cleaning track data...")

    storm["ISO_TIME"] = pd.to_datetime(storm["ISO_TIME"], errors="coerce")

    storm["LAT"] = pd.to_numeric(storm["LAT"], errors="coerce")

    storm["LON"] = pd.to_numeric(storm["LON"], errors="coerce")

    storm = storm.dropna(
        subset=[
            "ISO_TIME",
            "LAT",
            "LON"
        ]
    )

    storm = storm[
        storm["LAT"].between(-90, 90) &
        storm["LON"].between(-180, 180)
    ].copy()

    storm = storm.sort_values(
        "ISO_TIME"
    ).drop_duplicates(
        "ISO_TIME"
    ).reset_index(drop=True)

    if len(storm) < 2:
        raise ValueError("Not enough valid track observations to map storm.")


    # Cleaning the track geometry (AI help was needed here, and again at mapping as issues with the track line overlay were experienced)
    storm_gdf = gpd.GeoDataFrame(
        storm,
        geometry=gpd.points_from_xy(
            storm["LON"],
            storm["LAT"]
        ),
        crs="EPSG:4326"
    )

    track_line = LineString(
        list(
            zip(
                storm["LON"],
                storm["LAT"]
            )
        )
    )

    track_line_gdf = gpd.GeoDataFrame(
        geometry=[track_line],
        crs="EPSG:4326"
    )

    print("Track observations:", len(storm_gdf))


    # Downloading County Boundaries for mapping background
    print("\nDownloading county boundaries...")

    county_url = ("https://www2.census.gov/geo/tiger/GENZ2024/shp/cb_2024_us_county_500k.zip")

    counties = gpd.read_file(county_url).to_crs("EPSG:4326")


    # Finding the landfall data, needed AI help with this specific chunk of code
    print("Finding approximate landfall...")

    # Using a widespread, meter based CRS for landfall geometry.
    track_projected = storm_gdf.to_crs("EPSG:5070")

    counties_projected = counties.to_crs("EPSG:5070")

    land_geometry = (counties_projected.geometry.union_all())

    landfall_index = None

    # Find first track observation intersecting US land.
    for i, point in enumerate(track_projected.geometry):

        if point.intersects(land_geometry):
            landfall_index = i
            break

    # If no track point intersects land, use the closest observation to the US county land geometry.
    if landfall_index is None:

        distances = (track_projected.geometry.distance(land_geometry))

        landfall_index = int(distances.idxmin())

        print(
            "WARNING: Hurricane has no track point showing contact with U.S. land. "
            "Using the closest track point as approximate landfall."
        )

    landfall_time = storm.loc[landfall_index, "ISO_TIME"]

    landfall_lat = storm.loc[landfall_index, "LAT"]

    landfall_lon = storm.loc[landfall_index, "LON"]

    print("Approximate landfall time:", landfall_time)
    print("Approximate landfall location:", round(landfall_lat, 2), round(landfall_lon, 2))


    # Creating the hypothetical data based on intensity (category) input
    print("\nCreating hypothetical intensity profile...")

    # Representative category winds in knots.
    category_winds = {
        1: 73,
        2: 89,
        3: 104,
        4: 124,
        5: 145
    }

    peak_wind = category_winds[landfall_category]

    # Again, needed AI help here with landfall and intensity data.
    # Time relative to approximate landfall.
    hours_from_landfall = (
        storm["ISO_TIME"] - landfall_time
    ).dt.total_seconds() / 3600

    baseline_wind = 35

    # Linear strengthening and weakening: baseline wind at +/- intensity_duration, peak wind at landfall.
    intensity_fraction = np.clip(
        1 - (
            np.abs(hours_from_landfall)
            / intensity_duration
        ),
        0,
        1
    )

    storm["projected_wind"] = (
        baseline_wind
        + (
            peak_wind - baseline_wind
        ) * intensity_fraction
    )

    # Ensure the landfall point reaches the user-selected category wind.
    storm.loc[landfall_index, "projected_wind"] = peak_wind

    # Assumed radius of maximum winds.
    storm["projected_rmw_km"] = 30.0

    print("Projected landfall wind:", peak_wind, "knots")

    print("Maximum hypothetical wind:", round(storm["projected_wind"].max(), 2), "knots")



    # Setting the extent of the map 
    print("\nSelecting track section around landfall...")

    # Selecting track observations within the selected time window around approximate landfall.
    map_start_time = (landfall_time - pd.Timedelta(hours=hours_before_landfall))

    map_end_time = (landfall_time + pd.Timedelta(hours=hours_after_landfall))

    map_storm = storm[
        (storm["ISO_TIME"] >= map_start_time) &
        (storm["ISO_TIME"] <= map_end_time)
    ].copy()

    # Make sure the landfall point is included in the extent.
    if landfall_index not in map_storm.index:
        map_storm = pd.concat(
            [
                map_storm,
                storm.loc[[landfall_index]]
            ]
        )

    map_storm = (
        map_storm
        .sort_values("ISO_TIME")
        .drop_duplicates("ISO_TIME")
        .reset_index(drop=True)
    )

    # If there are too few points within the time window, include nearby observations around landfall.
    if len(map_storm) < 2:

        start_index = max(0, landfall_index - 2)

        end_index = min(len(storm), landfall_index + 8)

        map_storm = storm.iloc[
            start_index:end_index
        ].copy()

    print("Track observations displayed:", len(map_storm))

    # Create a shortened track line for display.
    map_track_line = LineString(
        list(
            zip(
                map_storm["LON"],
                map_storm["LAT"]
            )
        )
    )

    map_track_line_gdf = gpd.GeoDataFrame(
        geometry=[map_track_line],
        crs="EPSG:4326"
    )

    # Calculate map extent using the selected track.
    min_lon = map_storm["LON"].min() - map_margin
    max_lon = map_storm["LON"].max() + map_margin

    min_lat = map_storm["LAT"].min() - map_margin
    max_lat = map_storm["LAT"].max() + map_margin

    lon = np.arange(min_lon, max_lon, grid_spacing)

    lat = np.arange(min_lat, max_lat, grid_spacing)

    lon_grid, lat_grid = np.meshgrid(lon, lat)

    # Crop county boundaries to the land-impact map extent.
    counties_map = counties.cx[
        min_lon:max_lon,
        min_lat:max_lat
    ]

    print("Land-impact map extent:")
    print("Longitude:", min_lon, "to", max_lon)
    print("Latitude:", min_lat, "to", max_lat)


    # Using the great circle distance function to get the storm distance
    # Needed AI guidance here on how to get the overall size of the storm
    def storm_distance(
        lat1,
        lon1,
        lat2,
        lon2
    ):

        lat1 = np.radians(lat1)
        lon1 = np.radians(lon1)

        lat2 = np.radians(lat2)
        lon2 = np.radians(lon2)

        a = (
            np.sin((lat2 - lat1) / 2) ** 2
            +
            np.cos(lat1)
            * np.cos(lat2)
            * np.sin((lon2 - lon1) / 2) ** 2
        )

        return (
            6371
            * 2
            * np.arcsin(
                np.sqrt(
                    np.clip(a, 0, 1)
                )
            )
        )

    # Use the Holland Wind Model 
    def holland_wind(
        distance,
        wind,
        rmw
    ):

        # Fixed Holland-style shape parameter.
        B = 1.5

        distance = np.maximum(
            distance,
            0.1
        )

        x = (
            rmw / distance
        ) ** B

        profile = np.sqrt(
            x * np.exp(1 - x)
        )

        return wind * profile

    # Use the RCLIPER Model
    def r_cliper(distance, wind
    ):

        # Distance: km
        # Wind: knots
        # Output: mm/hour

        u = 1 + (wind - 35) / 33

        T0 = -1.1 + 3.96 * u
        Tm = -1.6 + 4.8 * u

        rm = 64 - 13 * u
        re = 150 - 16 * u

        rm = max(rm, 1)
        re = max(re, 1)

        rain = np.where(
            distance <= rm,
            T0 + (Tm - T0) * distance / rm,
            Tm * np.exp(
                -(distance - rm) / re
            )
        )

        return np.maximum(
            rain * 25.4 / 24,
            0
        )

    # Calculate the projected wind using the Holland Wind Function
    print("\nCalculating projected wind field...")

    max_wind = np.zeros(
        lon_grid.shape,
        dtype=float
    )

    for i in range(len(storm)):

        current = storm.iloc[i]

        wind = current["projected_wind"]
        rmw = current["projected_rmw_km"]

        distance = storm_distance(
            lat_grid,
            lon_grid,
            current["LAT"],
            current["LON"]
        )

        modeled_wind = holland_wind(distance, wind, rmw)

        max_wind = np.maximum(max_wind, modeled_wind)

    print(
        "Maximum modeled wind:",
        round(max_wind.max(), 2),
        "knots"
    )

    #Calculate the projected rainfall using the RCLIPER model projection
    print("\nCalculating projected rainfall...")

    total_rain = np.zeros(
        lon_grid.shape,
        dtype=float
    )

    for i in range(len(storm) - 1):

        current = storm.iloc[i]
        next_point = storm.iloc[i + 1]

        hours = (
            next_point["ISO_TIME"]
            - current["ISO_TIME"]
        ).total_seconds() / 3600

        if hours <= 0:
            continue

        wind = current["projected_wind"]

        distance = storm_distance(
            lat_grid,
            lon_grid,
            current["LAT"],
            current["LON"]
        )

        rain_rate = r_cliper(distance, wind)

        total_rain += (rain_rate * hours)

    print(
        "Maximum modeled rainfall:",
        round(total_rain.max(), 2),
        "mm"
    )

    # Map the projected windspeed data
    print("\nCreating wind map...")

    wind_file = (
        output_directory
        / f"{storm_name.lower()}_{storm_year}_wind.png"
    )

    fig, ax = plt.subplots(
        figsize=(12, 9)
    )

    wind_plot = ax.contourf(
        lon_grid,
        lat_grid,
        max_wind,
        levels=20,
        cmap="YlOrRd",
        zorder=1
    )

    fig.colorbar(
        wind_plot,
        ax=ax,
        label="Maximum modeled wind speed (knots)"
    )

    counties_map.plot(
        ax=ax,
        facecolor="none",
        edgecolor="gray",
        linewidth=0.4,
        zorder=2
    )

    map_track_line_gdf.plot(
        ax=ax,
        color="red",
        linewidth=2,
        zorder=3,
        label="IBTrACS track"
    )

    ax.set_xlim(min_lon, max_lon)
    ax.set_ylim(min_lat, max_lat)

    ax.set_title(
        f"Hypothetical Hurricane {storm_name.title()} "
        f"({storm_year}) - Category {landfall_category}\n"
        f"Holland-Style Projected Wind Speed"
    )

    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.legend()

    fig.savefig(
        wind_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    # Map the projected rainfall data
    print("Creating rainfall map...")

    rain_file = (
        output_directory
        / f"{storm_name.lower()}_{storm_year}_rainfall.png"
    )

    fig, ax = plt.subplots(
        figsize=(12, 9)
    )

    rain_plot = ax.contourf(
        lon_grid,
        lat_grid,
        total_rain,
        levels=20,
        cmap="Blues",
        zorder=1
    )

    fig.colorbar(
        rain_plot,
        ax=ax,
        label="Accumulated modeled rainfall (mm)"
    )

    counties_map.plot(
        ax=ax,
        facecolor="none",
        edgecolor="gray",
        linewidth=0.4,
        zorder=2
    )

    map_track_line_gdf.plot(
        ax=ax,
        color="red",
        linewidth=2,
        zorder=3,
        label="IBTrACS track"
    )

    ax.set_xlim(min_lon, max_lon)
    ax.set_ylim(min_lat, max_lat)

    ax.set_title(
        f"Hypothetical Hurricane {storm_name.title()} "
        f"({storm_year}) - Category {landfall_category}\n"
        f"R-CLIPER Projected Rainfall"
    )

    ax.set_xlabel("Longitude")
    ax.set_ylabel("Latitude")
    ax.legend()

    fig.savefig(
        rain_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    # Select the proper storm surge raster based on input storm intensity
    print("\nSelecting SLOSH raster...")

    raster_paths = {
        1: ("us_Category1_MOM_Inundation_HIGH.tif"),
        2: ("us_Category2_MOM_Inundation_HIGH.tif"),
        3: ("us_Category3_MOM_Inundation_HIGH.tif"),
        4: ("us_Category4_MOM_Inundation_HIGH.tif"),
        5: ("us_Category5_MOM_Inundation_HIGH.tif")
    }

    raster_path = (
        raster_directory
        / raster_paths[landfall_category]
    )

    if not raster_path.exists():
        raise FileNotFoundError(
            f"SLOSH raster not found:\n{raster_path}"
        )

    print("Selected raster:")
    print(raster_path)

    # Crop the raster to the track overlay
    print("Loading and cropping SLOSH raster...")

    surge_file = (
        output_directory
        / f"{storm_name.lower()}_{storm_year}_surge.png"
    )

    with rasterio.open(raster_path) as src:

        track_surge = map_track_line_gdf.to_crs(
        src.crs
        )

        minx, miny, maxx, maxy = (
            track_surge.total_bounds
        )

        # Buffer the storm track.
        if src.crs.is_geographic:
            buffer = 2.0
        else:
            unit_factor = (
                src.crs.axis_info[0]
                .unit_conversion_factor
            )

            buffer = 200000 / unit_factor

        minx -= buffer
        miny -= buffer
        maxx += buffer
        maxy += buffer

        window = from_bounds(
            minx,
            miny,
            maxx,
            maxy,
            transform=src.transform
        )

        full_window = Window(
            0,
            0,
            src.width,
            src.height
        )

        window = window.intersection(
            full_window
        )

        if window.width <= 0 or window.height <= 0:
            raise ValueError("The storm track does not overlap the selected SLOSH raster.")

        # Reduce resolution to prevent memory errors.
        scale = min(
            1,
            max_raster_dimension
            / max(
                window.width,
                window.height
            )
        )

        out_width = max(1, int(window.width * scale))

        out_height = max(1, int(window.height * scale))

        raster_data = src.read(
            1,
            window=window,
            out_shape=(
                out_height,
                out_width
            ),
            masked=True
        )

        # Original transform for the cropped raster window
        raster_transform = src.window_transform(window)

        # Adjust pixel size to account for downsampling
        scale_x = window.width / out_width
        scale_y = window.height / out_height

        raster_transform = (
            raster_transform
            * Affine.scale(scale_x, scale_y)
        )

        raster_crs = src.crs


    # Create the storm surge map with the hurricane track overlay
    print("Creating storm surge map...")

    # SLOSH values 1-21 represent inundation classes.
    # Value 99 represents leveed areas and is masked so it does not distort the inundation color scale.
    raster_plot = np.ma.masked_where(
        (raster_data <= 0) |
        (raster_data == 99),
        raster_data
    )

    height, width = raster_plot.shape

    bounds = array_bounds(
        height,
        width,
        raster_transform
    )

    fig, ax = plt.subplots(
        figsize=(12, 9)
    )

    image = ax.imshow(
        raster_plot,
        extent=(
            bounds[0],
            bounds[2],
            bounds[1],
            bounds[3]
        ),
        origin="upper",
        cmap="Blues",
        vmin=1,
        vmax=21,
        interpolation="nearest",
        zorder=1
    )

    image.cmap.set_bad(alpha=0)

    cbar = fig.colorbar(
    image,
    ax=ax,
    ticks=np.arange(1, 22),
    spacing="uniform"
)

    labels = [f"{i-1}-{i} ft" for i in range(1, 21)]
    labels.append(">20 ft")

    cbar.ax.set_yticklabels(labels)
    cbar.set_label("Potential Storm Surge Inundation Depth (ft)")

    track_surge.plot(
        ax=ax,
        color="red",
        linewidth=2,
        zorder=3,
        label="IBTrACS track"
    )

    ax.set_title(
        f"Hypothetical Hurricane {storm_name.title()} "
        f"({storm_year}) - Category {landfall_category}\n"
        f"SLOSH Worst-Case Inundation Potential"
    )

    ax.set_xlabel(f"Map X coordinate ({raster_crs})")

    ax.set_ylabel(f"Map Y coordinate ({raster_crs})")

    ax.legend()

    fig.savefig(
        surge_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)


    # Return the output maps!
    print("ALL THREE MAPS COMPLETED!!!")

    print("Storm surge:", surge_file)
    print("Rainfall:", rain_file)
    print("Wind speed:", wind_file)

    return {
        "storm_surge": surge_file,
        "rainfall": rain_file,
        "wind_speed": wind_file
    }



# Allows users to enter hurricane information in the terminal.
import argparse


def main():

    parser = argparse.ArgumentParser(
        description=("Generate hypothetical hurricane hazard maps for rainfall, windspeed, and storm surge.")
    )

    # Required user inputs
    parser.add_argument("storm_name", type=str, help="Name of the Atlantic hurricane (ex. Sandy)"
    )

    parser.add_argument("storm_year", type=int, help="Year the hurricane occurred (ex. 2012)"
    )

    parser.add_argument("landfall_category", type=int, choices=[1, 2, 3, 4, 5], help="Hypothetical hurricane category at landfall (1-5)"
    )

    parser.add_argument("output_directory", type=str, help="Directory where user would like the three maps to be saved")

    # Optional SLOSH raster directory
    parser.add_argument(
        "--raster-directory",
        type=str,
        default=None,
        help="Directory containing the downloaded SLOSH raster files"
    )

    # Optional modeling parameters
    parser.add_argument(
        "--grid-spacing",
        type=float,
        default=0.1,
        help="Grid spacing in degrees (default: 0.1)"
    )

    parser.add_argument(
        "--map-margin",
        type=float,
        default=2.5,
        help="Map margin in degrees (default: 2.5)"
    )

    parser.add_argument(
        "--hours-before-landfall",
        type=float,
        default=12,
        help="Hours of track displayed before landfall (default: 12)"
    )

    parser.add_argument(
        "--hours-after-landfall",
        type=float,
        default=100,
        help="Hours of track displayed after landfall (default: 100)"
    )

    parser.add_argument(
        "--intensity-duration",
        type=float,
        default=48,
        help="Duration of hypothetical storm intensity in hours (default: 48)"
    )

    parser.add_argument(
        "--max-raster-dimension",
        type=int,
        default=3000,
        help="Maximum cropped raster dimension (default: 3000)"
    )

    args = parser.parse_args()

    # Convert output directory to a Path
    output_directory = Path(args.output_directory)

    # If the user does not specify a raster directory, use the default folder structure within the output directory.
    if args.raster_directory is None:

        raster_directory = (
            output_directory
            / "storm_surge_rasters"
            / "US_SLOSH_MOM_Inundation_v4"
            / "US_SLOSH_MOM_Inundation_v4_20260617"
        )

    else:

        raster_directory = Path(args.raster_directory)

    # Run the hurricane hazard mapping workflow
    maps = hurricane_hazard_maps(
        storm_name=args.storm_name,
        storm_year=args.storm_year,
        landfall_category=args.landfall_category,
        output_directory=output_directory,
        raster_directory=raster_directory,
        grid_spacing=args.grid_spacing,
        map_margin=args.map_margin,
        hours_before_landfall=args.hours_before_landfall,
        hours_after_landfall=args.hours_after_landfall,
        intensity_duration=args.intensity_duration,
        max_raster_dimension=args.max_raster_dimension
    )


# Run the program only when this file is executed directly.
if __name__ == "__main__":
    main()


