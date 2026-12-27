# config.R: the only file to edit on another computer. Folders that hold the raw data. Relative paths start at this folder.
RAW <- list(
  jpl         = "../data/jpl_instruments",          # JPL instrument files from NASA JPL
  purpleair   = "../data/PurpleAir",                                                     # READ ONLY: outdoor_with_gee_hourly_UTC.parquet, pms_version/, monthly text files
  sensorlist  = "../data/sensorlist_2021-07-19.csv",                               # PurpleAir sensor list of 19 July 2021, sensor type only
  ascent_L2   = "../data/ascent_L2",                                 # ASCENT Level 2 zips
  epa_aqs     = "../data/epa_aqs",                                   # EPA AQS hourly zips
  fig5_images = "../data/ouimette_2024_figures",                                      # images of Figures 5, 7, S53 and S54 of Ouimette et al. (2024); the publisher's, not to be shared
  table_mountain = "../data/zenodo_5764982") # Zenodo record 5764982 (Ouimette et al., 2022); fetched by table_mountain/00_get_data.R
