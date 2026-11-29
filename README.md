# hurricane-analysis
Our final project for GEOG 592 (GIS Programming) automating GIS processes for analyzing hurricane data. 

## Files 
### Folder: exploration 
Contain my intial Jupyter notebook to different ways of querying NFHL data from the ArcGIS API. Includes geojson files of output from the web interface from the API. 

### Folder: rasterio 
Testing out the rasterio module to see if I can ovelay the RCliper data with the flood hazard zones.

### address_finder.ipynb 
A Jupyter notebook to find the flood hazard zone for a specific address.

### fhz_map.ipynb 
Creating a detailed map for the flood hazard zones for a selected county. 

### querying_problems.ipynb 
A Jupyter notebook to demonstrate the problems I had with querying to Professor Javier

### storm_polygon_flooding.ipynb
My attempts to query flood hazard data that intersects with the rainfall extent for the storm 

### test_javier.ipynb 
Professor Javier's solution for my problems with querying data. 

### windspeed.ipynb 
Exploring an API to access IBTrACS data, which we did not end up using. 

## Sources 
FEMA's National Flood Hazard Layer: 
https://hazards.fema.gov/arcgis/rest/services/public/NFHL/MapServer

Python wrapper for the US Census Geocoder:
https://pypi.org/project/censusgeocode/ 