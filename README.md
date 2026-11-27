### hurricane-analysis
Our final project for GEOG 592 (GIS Programming) automating GIS processes for analyzing hurricane data. 


# rainfall_tropycal
This file contains my experimentation with the python package tropycal and figuring out how to use it to map historical rainfall data. 
Source: https://tropycal.github.io/tropycal/examples/tc_rainfall.html


# storm_surge
These files contain my work with the National Hurricane Center's storm surge database, mapping the storm surge expected for each category of hurricane along the south and eastern coast of the United States. The folders contain created png and tif files.
Source: https://www.nhc.noaa.gov/nationalsurge/#data


# ibtracs_storm_surge
This file was my attempt at loading in ibtrac data (from the National Hurricane Center and NOAA) to combine a theoretical hurricane path with the corresponding storm surge raster. This created a way for any storm to manually sort into intensity category (based on windspeed) and combine with potential storm surge. 
Source: https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv


# historical_rainfall_windspeed
This was my attempt at creating one function that the user could input any historical hurricane's name and date and recieve outputs of both the corresponding rainfall and windspeed maps. 
Source: https://tropycal.github.io/tropycal/examples/tc_rainfall.html
Source: https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv


# automated_rain_wind
This file is the official historical mapping tool for hurricane rainfall and windspeed data. Given the users input of storm name, year, and the desired output directory, it will create maps for the hurricane track, along with rainfall and windspeed. It sources the rainfall data from tropycal and wind/tracks from NOAA's IBTRACS. 
Source: https://tropycal.github.io/tropycal/examples/tc_rainfall.html
Source: https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv


# automated_hurricane_mapping_tool
This is the final automated tool from automated_rain_wind but in a python script file formatting instead of the Jupyter Notebook. 