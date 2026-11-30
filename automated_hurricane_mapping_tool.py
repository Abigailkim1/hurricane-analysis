#!/usr/bin/env python
# coding: utf-8

# This file contains the automated workflow for acquiring rainfall and windspeed data for any desired hurricane
# using Tropycal and NOAA's IBTRACS. The user inputs storm name, year, and the desired output location
# and the function will automatically produces maps of the storm's track, along with windspeed and rainfall measurements. 

# To be able to run this file, make sure the following packages are installed:
# tropycal pandas numpy matplotlib cartopy scipy xarray


# Automated Hurricane Mapping Workflow
# Rainfall: Tropycal
# Windspeed: NOAA IBTrACS

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

from tropycal import tracks, rain

# 1. Load Datasets in (automatically)

print("Loading hurricane datasets...")

# Tropycal hurricane track dataset
basin = tracks.TrackDataset(
    basin="all",
    source="ibtracs"
)

# Tropycal rainfall dataset
rain_obj = rain.RainDataset()

# NOAA IBTrACS global dataset
ibtracs_url = ("https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv")

print("Downloading NOAA IBTrACS data...")

ibtracs = pd.read_csv(
    ibtracs_url,
    skiprows=[1],
    low_memory=False
)

# Clean IBTrACS data
ibtracs["SEASON"] = pd.to_numeric(
    ibtracs["SEASON"],
    errors="coerce"
)

ibtracs["NAME"] = (
    ibtracs["NAME"]
    .astype(str)
    .str.strip()
    .str.upper()
)

ibtracs["ISO_TIME"] = pd.to_datetime(
    ibtracs["ISO_TIME"],
    errors="coerce"
)

print("Datasets loaded successfully!")


# 2. Create Automated Mapping Function

def map_hurricane(storm_name, storm_year, output_directory):

    storm_name = str(storm_name).strip().upper()

    if not storm_name:
        raise ValueError("Please enter a hurricane name.")

    try:
        storm_year = int(storm_year)
    except (ValueError, TypeError):
        raise ValueError("Please enter a valid storm year.")

    if not output_directory:
        raise ValueError("Please specify an output directory.")

    # Create output directory automatically
    os.makedirs(output_directory, exist_ok=True)

    print(f"Processing {storm_name} ({storm_year})")

    # Check if storm exists in IBTrACS
    storm_track = ibtracs.loc[
        (ibtracs["NAME"] == storm_name) &
        (ibtracs["SEASON"] == storm_year)
    ].copy()

    if storm_track.empty:
        print(f"\nNo storm named {storm_name.title()} was found in {storm_year}.")
        print("Please check the spelling of the storm name and the corresponding year.")
        return None

    filename = f"{storm_name.lower()}_{storm_year}"

    rain_file = os.path.join(
        output_directory,
        f"{filename}_rainfall.png"
    )

    wind_file = os.path.join(
        output_directory,
        f"{filename}_windspeed.png"
    )

    # Retrieve storm data from Tropycal
    print("\nRetrieving storm from Tropycal...")

    try:
        storm = basin.get_storm(
            (storm_name.lower(), storm_year)
        )

        if storm is None:
            raise ValueError("Storm was not found.")

        print("Storm successfully retrieved!")

    except Exception as e:
        raise ValueError(
            f"Could not retrieve {storm_name} "
            f"({storm_year}) from Tropycal.\n"
            f"Details: {e}"
        )

    # 3. Create Rainfall Map (from Tropycal)

    print("\nCreating rainfall map...")

    storm_rain = None
    rain_file_result = None

    try:

        # Retrieve rainfall observations
        storm_rain = rain_obj.get_storm_rainfall(storm)

        print(
            f"Retrieved {len(storm_rain)} "
            "rainfall observations."
        )

        # Interpolate rainfall observations
        grid = rain_obj.interpolate_to_grid(
            storm,
            grid_res=0.1,
            return_xarray=True
        )

        # Determine map projection
        central_lon = float(np.mean(storm.lon))

        proj = ccrs.Mercator(
            central_longitude=central_lon
        )

        # Rainfall contour levels in inches
        levels = [
            1, 2, 4, 8, 12, 16,
            20, 30, 40, 50, 60
        ]

        # Plot rainfall
        ax = rain_obj.plot_rain_grid(
            storm,
            grid,
            levels=levels,
            domain="dynamic",
            cartopy_proj=proj
        )

        # Save rainfall map
        ax.figure.savefig(
            rain_file,
            dpi=300,
            bbox_inches="tight"
        )

        plt.close(ax.figure)

        rain_file_result = rain_file

        print(f"Rainfall map saved:\n{rain_file}")

    except Exception as e:

        print(
            "\nRainfall map could not be generated."
        )

        print(
            "This storm may not have available "
            "Tropycal/WPC rainfall data."
        )

        print(f"Rainfall error: {e}")

        rain_file_result = None


    # 4. Get IBTRACS Windspeed Data
    print("\nPreparing IBTrACS windspeed data...")

    # Convert columns to numeric
    for col in [
        "LAT",
        "LON",
        "USA_WIND",
        "WMO_WIND"
    ]:

        storm_track[col] = pd.to_numeric(
            storm_track[col],
            errors="coerce"
        )

    # Use USA windspeed when available.
    # Otherwise, use WMO windspeed.
    storm_track["WIND_KT"] = (
        storm_track["USA_WIND"]
        .where(storm_track["USA_WIND"] > 0)
        .fillna(
            storm_track["WMO_WIND"].where(
                storm_track["WMO_WIND"] > 0
            )
        )
    )

    # Remove invalid observations
    storm_track = storm_track.dropna(
        subset=["LAT", "LON", "WIND_KT"]
    )

    # Sort chronologically
    storm_track = storm_track.sort_values(
        "ISO_TIME"
    )

    if storm_track.empty:
        raise ValueError(
            "No valid windspeed observations "
            "were found for this storm."
        )

    print(
        f"Retrieved {len(storm_track)} "
        "valid windspeed observations."
    )

    # 5. Create Windspeed Map (from IBTRACS)
    print("\nCreating windspeed map...")

    # Extract coordinates and windspeed
    lons = storm_track["LON"].to_numpy()
    lats = storm_track["LAT"].to_numpy()
    winds = storm_track["WIND_KT"].to_numpy()

    # Convert knots to miles per hour
    winds_mph = winds * 1.15078

    # Determine map projection
    center_lon = float(np.mean(lons))

    proj = ccrs.PlateCarree(
        central_longitude=center_lon
    )

    # Create figure
    fig = plt.figure(figsize=(12, 8))

    ax = plt.axes(projection=proj)

    # Add geographic features
    ax.add_feature(
        cfeature.LAND,
        facecolor="lightgray"
    )

    ax.add_feature(
        cfeature.OCEAN,
        facecolor="lightblue"
    )

    ax.add_feature(
        cfeature.COASTLINE,
        linewidth=0.8
    )

    ax.add_feature(
        cfeature.BORDERS,
        linewidth=0.5
    )

    ax.add_feature(
        cfeature.STATES,
        linewidth=0.4
    )

    # Plot hurricane track
    ax.plot(
        lons,
        lats,
        color="black",
        linewidth=1.5,
        transform=ccrs.PlateCarree(),
        zorder=2
    )

    # Plot observations colored by windspeed
    points = ax.scatter(
        lons,
        lats,
        c=winds_mph,
        cmap="turbo",
        s=35,
        edgecolor="black",
        linewidth=0.4,
        transform=ccrs.PlateCarree(),
        zorder=3
    )

    # Add windspeed colorbar
    cbar = plt.colorbar(
        points,
        ax=ax,
        orientation="vertical",
        pad=0.03,
        shrink=0.75
    )

    cbar.set_label(
        "Maximum Sustained Windspeed (mph)",
        fontsize=11
    )

    # Automatically determine map extent
    lon_margin = max(
        5,
        (lons.max() - lons.min()) * 0.15
    )

    lat_margin = max(
        5,
        (lats.max() - lats.min()) * 0.15
    )

    ax.set_extent(
        [
            lons.min() - lon_margin,
            lons.max() + lon_margin,
            max(-90, lats.min() - lat_margin),
            min(90, lats.max() + lat_margin)
        ],
        crs=ccrs.PlateCarree()
    )

    # Add title
    plt.title(
        f"Hurricane {storm_name.title()} ({storm_year})\n"
        "Maximum Sustained Windspeed Along Storm Track",
        fontsize=14,
        fontweight="bold"
    )

    # Save windspeed map
    fig.savefig(
        wind_file,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    print(f"Windspeed map saved:\n{wind_file}")

    # 6. Data Summary

    print("HURRICANE MAPPING COMPLETE!")

    print(f"Storm: {storm_name.title()} ({storm_year})")

    print(
        f"Maximum recorded windspeed: "
        f"{winds.max():.1f} knots "
        f"({winds.max() * 1.15078:.1f} mph)"
    )

    print(f"Rainfall map: {rain_file_result}")
    print(f"Windspeed map: {wind_file}")

    # Return results for further analysis
    return {
        "storm": storm_name,
        "year": storm_year,
        "rainfall_map": rain_file_result,
        "windspeed_map": wind_file,
        "track_data": storm_track,
        "rainfall_data": storm_rain
    }



# Allows users to enter hurricane information in the terminal.
import argparse

def main():

    # Create command-line argument parser
    parser = argparse.ArgumentParser(
        description=("Generate rainfall and windspeed maps for a specified hurricane.")
    )

    # Hurricane name
    parser.add_argument("storm_name", type = str, help = "Name of the hurricane (ex. Sandy)")

    # Hurricane year
    parser.add_argument("storm_year",type = int, help = "Year the hurricane occurred (ex. 2012)")

    # Output directory
    parser.add_argument("output_directory", type=str, help="Directory where user wants maps to be saved")

    # Read user inputs from the terminal
    args = parser.parse_args()

    # Run the hurricane mapping workflow
    results = map_hurricane(
        storm_name=args.storm_name,
        storm_year=args.storm_year,
        output_directory=args.output_directory
    )


# 4. Run the program
# This ensures the workflow runs only when the file
# is executed directly, not when it is imported.

if __name__ == "__main__":
    main()


