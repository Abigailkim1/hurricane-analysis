print("Importing packages")
import censusgeocode as cg
import geopandas as gpd
import requests
import matplotlib.pyplot as plt
import contextily as cx
import pandas as pd
import argparse

# Code to accept arguments. 
parser = argparse.ArgumentParser(
    description = "A program that finds and displays the FEMA Flood Hazard Zone for an address."
)
parser.add_argument("address", help="The address the user wishes to input. Enter in quotes.")
parser.add_argument("city", help="The city the address is in.")
parser.add_argument("state", help="The two letter abbreviation for the state the address is in.")
parser.add_argument("zip", help="The zip code of the address.")
parser.add_argument("--filename", default="fhz_map", help="filename of the png (default 'fhz_map').")

args = parser.parse_args()
address = args.address
city = args.city
state = args.state
zip = args.zip
filename = args.filename

# Using the censusgeocode package to query data from the Census geocoder. 
# Source: https://pypi.org/project/censusgeocode/
# Takes an address and returns point coordinates
print("Querying address coordinates")
result = cg.address(address, city=city, state=state, zip=zip, returntype='locations')
coords = result[0]['coordinates']
x = coords['x']
y = coords['y']
string = f"{x}, {y}"

# Setting up the framework to query data from the NFHL API. 
# Source: Professor Javier's code. 
print("Querying NFHL data")
url = (
    "https://hazards.fema.gov/arcgis/rest/services/"
    "public/NFHL/MapServer/28/query"
)
session = requests.Session()

def query_fema(params):
    """Request JSON and report server errors before using GeoPandas."""
    response = session.get(url, params=params, timeout=120)
    response.raise_for_status()

    try:
        data = response.json()
    except ValueError:
        raise RuntimeError(
            "FEMA returned something other than JSON:\n"
            + response.text[:500]
        ) from None

    # ArcGIS can return an error inside an HTTP 200 response.
    if "error" in data:
        raise RuntimeError(f"FEMA query failed: {data['error']}")

    return data

# Querying the geometry that overlaps with the point data extracted from the address. 
# Some of this code is redundant becuase we are only querying one zone.
# But I was worried about things breaking if I changed it. 
id_data = query_fema({
    "geometryType": "esriGeometryPoint", # using the bounding box method, this we might want to change if we decide to do request the data based on another shape, but we would have to test it. 
    "geometry": string,
    "inSR": 4326,  ## don't forget the CRS
    "spatialRel": "esriSpatialRelIntersects", ## doing an intersect
    "returnIdsOnly": "true", ## only get me the ids
    "f": "json", ## using json instead of geojson since we are only looking for the id's
})

if "objectIds" not in id_data:
    raise RuntimeError(f"Unexpected ID response: {id_data}")

object_ids = id_data["objectIds"] or []
print(f"Found {len(object_ids)} polygons")

# Downloading the polygons using a loop, we can think of a more efficient way at another time
features = []
counter = 1

for object_id in object_ids:
    data = query_fema({  
        "objectIds": str(object_id),
        "outFields": "OBJECTID, FLD_ZONE, ZONE_SUBTY, SFHA_TF, SHAPE.STArea()",
        "returnGeometry": "true",
        "outSR": 4326,
        "f": "geojson",
    })

    features.extend(data["features"]) ## extend not append
    print(f"Downloaded feature {counter}: {object_id}")
    counter += 1

geom = gpd.GeoDataFrame.from_features(features, crs="EPSG:4326")
print('Finished the loop and made the gpd :)')

# Very roundabout way to convert the address point to the right CRS.
d = {'col1': ['address point'], 'wkt': [f'POINT ({x} {y})']}
df = pd.DataFrame(d)
gs = gpd.GeoSeries.from_wkt(df['wkt'])
gdf = gpd.GeoDataFrame(df, geometry=gs, crs='EPSG:4326')
point = gdf.to_crs(epsg=3857)

# Making a map. 
print("Making map")
geom_web = geom.to_crs(epsg=3857) ## force webmercator 3857 into the crs just to make it easier for the tiles
flood_zone = str(geom['FLD_ZONE'].iloc[0])
subtype = str(geom['ZONE_SUBTY'].iloc[0])

# Code to change the color of the map depending on what flood hazard zone it is.
zone_colors = {'A': 'red',
         'AE': 'red',
         'AH': 'red',
         'AO': 'red',
         'V': 'green',
         'VE': 'green'}

subtype_colors = {'0.2 PCT ANNUAL CHANCE FLOOD HAZARD': '#ff6b0f',
                  'FLOODWAY': 'black'}

color = ""
if flood_zone in zone_colors: 
    color = zone_colors[flood_zone]
elif subtype in subtype_colors:
    color = subtype_colors[subtype]
else: 
    color = "gray"

zone_string = ""
if subtype == 'None': 
    zone_string = f"ZONE {flood_zone}"
else: 
    zone_string = f"ZONE {flood_zone}, {subtype}"

fig, ax = plt.subplots(figsize=(7,7))
geom_web.plot(ax=ax, facecolor=color, alpha=0.5, label=zone_string, edgecolor="black")
point.plot(ax=ax, color="black", markersize=125, marker='*', label=address)

ax.set_title(f"Flood hazard zone for selected address")
ax.legend(loc="best")
cx.add_basemap(ax=ax, crs=geom_web.crs, source=cx.providers.Esri.WorldGrayCanvas)

# Saving the figure as a png
fig.savefig(
    f"{filename}.png",
    dpi=300,
    bbox_inches="tight"
)

print(f"Saved to working directory as {filename}.png")