# Data sources, licences and citations

| Data | Citation | Licence |
|:--|:--|:--|
| ASCENT Level 2 | NSF NCAR GDEX, datasets d389501 to d389504, https://gdex.ucar.edu/datasets/d389504/ and the pages of the other three. ASCENT asks users to cite the DOI of each dataset | CC BY 4.0 |
| EPA AirData | US Environmental Protection Agency, https://aqs.epa.gov/aqsweb/airdata/download_files.html | US government data |
| Table Mountain | Ouimette et al. (2022), Zenodo, https://doi.org/10.5281/zenodo.5764982 | CC BY 4.0 |
| Urban size distributions | Wu, T. and Boor, B. E. (2021): Urban aerosol size distributions: a global perspective, Atmos. Chem. Phys., 21, 8883-8914, https://doi.org/10.5194/acp-21-8883-2021 | CC BY 4.0 |
| SPARTAN, Pasadena (filters collected at JPL) | SPARTAN network, https://www.spartan-network.org/data, version 3.1.4. Not redistributed here | CC BY 4.0 |
| QUANT (PurpleAir and reference data, London and Manchester) | Diez et al. (2024): QUANT, a three-year, multi-city air quality dataset of commercial air sensors and reference data for performance evaluation, Zenodo, https://doi.org/10.5281/zenodo.10775692 | CC BY 4.0 |
| UK-AIR, London Honor Oak Park | © Crown 2026 copyright Defra via uk-air.defra.gov.uk, licenced under the Open Government Licence (OGL) | [OGL](http://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/) |
| Manchester Air Quality Supersite | CEDA records below. NERC and OSCA are acknowledged as the data provider | [OGL v3](http://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/) |
| PurpleAir hourly data | https://www.purpleair.com. Not redistributed here | PurpleAir terms of service |
| JPL instrument files | NASA JPL. Not public | |

## Manchester records at the NERC EDS Centre for Environmental Data Analysis (CEDA)

The Manchester tables in this repository are derived from these data and are not the provider's product. All records: accessed December 2026.

- Watson, N. (2023): Particulate Distribution Data from Palas FIDAS 200 Instrument at Manchester Air Quality Site 2019 onwards. https://catalogue.ceda.ac.uk/uuid/83f0d8ce1af040c09636c41366238217
- Watson, N.; Allan, J.D.; Flynn, M. (2023): Number concentration and size distribution of ambient aerosol particles in air measurements from a Cloud Particle Condenser instrument (SMPS) at the Manchester Air Quality Site, 2019 onwards. https://catalogue.ceda.ac.uk/uuid/6f6366eb78c44875b2c92d3b8fe403c1
- Watson, N.; Allan, J.D.; Flynn, M. (2023): Number Concentration of Ambient Aerosol Particles in Air Data from Cloud Particle Condenser Instrument at Manchester Air Quality Site, 2019 onwards. https://catalogue.ceda.ac.uk/uuid/e0f62422d38d419ca9384e017d351acc
- Watson, N.; Allan, J.D.; Flynn, M. (2023): Mass Concentration of the Non-Refractory Component of Ambient Aerosol Particles in Air Data from Aerosol Chemical Species Monitor (ACSM) at Manchester Air Quality Site, 2019-present. https://catalogue.ceda.ac.uk/uuid/8d8613a3d67a4e76adfe94c94ede6a4f
- Watson, N.; Allan, J.D.; Flynn, M. (2023): Black Carbon and Ultraviolet Particulate Matter Levels detected from a Magee Scientific Aethalometer Model AE33 Instrument at Manchester Air Quality Site, 2019 onwards. https://catalogue.ceda.ac.uk/uuid/03fd47b671b9482293ba122d3b7044da
- Watson, N.; Allan, J.D.; Flynn, M. (2023): Elemental Composition Data of Ambient PM2.5 and PM10 Aerosol Particles in Air from a Cooper XACT 625i Instrument at the Manchester Air Quality Site, 2019 onwards. https://catalogue.ceda.ac.uk/uuid/21723af1f2a640c6990ce9cb3b70aaef

## Map outlines

The outline of the United Kingdom is from Natural Earth, 1:50 million (public domain, https://www.naturalearthdata.com), taken from the R package rnaturalearthdata.

The US state outlines (`us_state_outlines.csv`, in `aim1_composition/` and `figures_us_uk/`) are from us-atlas, version 3, file `states-10m.json` (https://github.com/topojson/us-atlas), rounded to three decimals and without Alaska, Hawaii, the territories, the District of Columbia and some small islands. us-atlas is made from the 2017 cartographic boundary files of the US Census Bureau (US government data). Its licence is ISC:

> Copyright 2013-2019 Michael Bostock
>
> Permission to use, copy, modify, and/or distribute this software for any purpose with or without fee is hereby granted, provided that the above copyright notice and this permission notice appear in all copies.
>
> THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF OR IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE.

The outlines on the website (`shiny-app/data/outlines.csv`) are from Natural Earth: 1:50 million for the United Kingdom and 1:110 million for the United States.

## Humidity where particles are detected

The temperature differences of 4.8 and 3.2 °C are from Ouimette (2026), Sensors 26, 7353.
