# Manchester: data sources, licences and citations

Checked on 26 December 2026 from the CEDA catalogue pages, the attributes inside the downloaded NetCDF files, and the Zenodo record. This is a reading of the published terms, not legal advice.

## CEDA (OSCA, Manchester Air Quality Supersite)

Every catalogue page read gives the same terms:

- Access: "Access to these data is available to any registered CEDA user."
- Licence: Open Government Licence version 3, http://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/
- Citation: "When using these data you must cite them correctly using the citation given on the CEDA Data Catalogue record."
- No DOI is shown on any of the records; the catalogue address is the identifier.

Every NetCDF file in all six folders carries the same two attributes:

- licence: "Data usage licence - UK Government Open Licence agreement: http://www.nationalarchives.gov.uk/doc/open-government-licence"
- acknowledgement: "Acknowledgement of NERC +OSCA as the data provider is required whenever and wherever this data is used"

| Data | Folder in the archive | Catalogue record | Citation on the record |
|---|---|---|---|
| FIDAS size distribution | `OSCA_Manc_FIDAS_Distribution` | https://catalogue.ceda.ac.uk/uuid/83f0d8ce1af040c09636c41366238217 | Watson, N. (2023): Particulate Distribution Data from Palas FIDAS 200 Instrument at Manchester Air Quality Site 2019 onwards. NERC EDS Centre for Environmental Data Analysis, *date of citation*. |
| SMPS size distribution | `OSCA_MAQS_SMPS-CPC_aerosol` | https://catalogue.ceda.ac.uk/uuid/6f6366eb78c44875b2c92d3b8fe403c1 | Watson, N.; Allan, J.D.; Flynn, M. (2023): Number concentration and size distribution of ambient aerosol particles in air measurements from a Cloud Particle Condenser instrument (SMPS) at the Manchester Air Quality Site, 2019 onwards. NERC EDS Centre for Environmental Data Analysis, *date of citation*. |
| Standalone particle counter | `OSCA_MAQS_CPC_aerosol_conc` | https://catalogue.ceda.ac.uk/uuid/e0f62422d38d419ca9384e017d351acc | Watson, N.; Allan, J.D.; Flynn, M. (2023): Number Concentration of Ambient Aerosol Particles in Air Data from Cloud Particle Condenser Instrument at Manchester Air Quality Site, 2019 onwards. NERC EDS Centre for Environmental Data Analysis, *date of citation*. |
| AE33 black carbon | `OSCA_MAQS_AE33_BC_UVPM` | https://catalogue.ceda.ac.uk/uuid/03fd47b671b9482293ba122d3b7044da | Watson, N.; Allan, J.D.; Flynn, M. (2023): Black Carbon and Ultraviolet Particulate Matter Levels detected from a Magee Scientific Aethalometer Model AE33 Instrument at Manchester Air Quality Site, 2019 onwards. NERC EDS Centre for Environmental Data Analysis, *date of citation*. |
| XACT elements | `OSCA_MAQS_XACT_elemental_comp` | https://catalogue.ceda.ac.uk/uuid/21723af1f2a640c6990ce9cb3b70aaef | Watson, N.; Allan, J.D.; Flynn, M. (2023): Elemental Composition Data of Ambient PM2.5 and PM10 Aerosol Particles in Air from a Cooper XACT 625i Instrument at the Manchester Air Quality Site, 2019 onwards. NERC EDS Centre for Environmental Data Analysis, *date of citation*. |
| ACSM composition | `OSCA_MAQS_ACSM_non-refractory` | https://catalogue.ceda.ac.uk/uuid/8d8613a3d67a4e76adfe94c94ede6a4f | Watson, N.; Allan, J.D.; Flynn, M. (2023): Mass Concentration of the Non-Refractory Component of Ambient Aerosol Particles in Air Data from Aerosol Chemical Species Monitor (ACSM) at Manchester Air Quality Site, 2019-present. NERC EDS Centre for Environmental Data Analysis, *date of citation*. (Title, authors, year and licence confirmed on the record.) |

Each citation was checked against its record on 26 December 2026 in three parts: authors and year (from the record's citation), title (as the catalogue lists the record), and publisher (NERC EDS Centre for Environmental Data Analysis). The FIDAS record names Watson, N. alone; the other four name Watson, N.; Allan, J.D.; Flynn, M. The records' own titles say "Cloud Particle Condenser" for the condensation particle counter; the titles are given as written. Each citation ends with the date of access and the record's address.

**Redistribution of derived tables.** The catalogue pages say nothing specific about derived products. The Open Government Licence v3 allows a user to "copy, publish, distribute and transmit the Information", to adapt it, and to "exploit the Information commercially and non-commercially", provided the source is acknowledged with the provider's attribution statement and, where possible, a link to the licence. On that reading the hourly and daily tables in this folder may be published, with (a) the acknowledgement of NERC and OSCA quoted above, (b) the citations in the table, (c) a link to the licence, and (d) a note that the tables are derived and are not the provider's own product. The licence text could not be opened directly from here (the National Archives page refused the request); the quoted phrases are from the SPDX copy, https://spdx.org/licenses/OGL-UK-3.0.html. The raw NetCDF files (2.9 GB) need not be redistributed: the scripts read them from a local copy of the archive.

## Zenodo (QUANT: PurpleAir, reference PM2.5, weather)

Diez, S., Lacy, S., Edwards, P., Read, K., Urquiza, J., et al. (2024). QUANT: A Three-Year, Multi-City Air Quality Dataset of Commercial Air Sensors and Reference Data for Performance Evaluation. Zenodo. https://doi.org/10.5281/zenodo.10775692. Licence: Creative Commons Attribution 4.0 (CC BY 4.0), open access. The full author list should be copied from the record. Derived tables may be redistributed with attribution.
