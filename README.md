# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats

Rakibul Ahasan, Palash Chandra Das, and Shawan Chowdhury

This repository holds the code and derived data for the paper above. The paper maps the urban land of Bangladesh at 30, 100, and 300 m with GLC_FCS30D, a GHSL-derived map, and ESA CCI. It measures how map resolution changes the urban exposure of 57 protected areas, 20 Key Biodiversity Areas, and the modeled habitat of 1,097 species from the national conservation prioritization. GISD30 and the GHSL built-up surface add two more maps, and a stratified sample of 1,000 interpreted points validates the three 2020 maps.

The source products are not redistributed here. They are available from their providers (see Sources).

**Keywords:** urban expansion, spatial resolution, land cover products, protected areas, Key Biodiversity Areas, species habitat, Bangladesh

## Analyses

| Folder | Contents |
|---|---|
| pipeline | From the source products to the 300 m common grid and the protected area, KBA, and IUCN range measurements. 00a_download_inputs.py downloads geoBoundaries and GHS-BUILT-S and lists the other inputs with their sources (--check reports which are present). 00b_prepare_vectors.py, 00c_mosaic_glc.py, and 00d_esa_subsets.py prepare the inputs. 00_synthetic_tests.py checks the cell areas, the aggregation, and the zonal extraction on synthetic grids. The scripts 01 to 09 build the common classes and urban fractions, class areas and transitions, the aggregation and product components, the cores and buffers, the IUCN range measurements, the Getis-Ord Gi* hotspots, the Sundarbans zones, a check across the 90°E tile boundary of GLC_FCS30D, and the comparison with GHS-BUILT-S and GAUD. |
| multires | Aggregation ladders of GLC_FCS30D (90 to 990 m) and of the GHSL-derived map (100 to 1,000 m), the built-up thresholds of the GHSL-derived map, the zone and species measurements along the ladders, all measurements under the GHSL-derived map, the sensitivity tests, and the Sundarbans buffers. |
| sdm | Urban land in the habitat models of the national prioritization: the 1 km grid, the urban share of each species' modeled habitat, the threat-status tests and models, the urban expansion hotspots, and their overlap with threatened richness and irreplaceable land. |
| analysis | Tests within taxonomic groups, least squares and family random-intercept models, the analysis-domain accounting, the comparison of habitat models with IUCN ranges, the site ranking, the models with the built-up mask removed, and Data S1 to S3. |
| robustness | Grid placement, ESA CCI versions, GHSL built-up thresholds, GISD30, the GHSL built-up surface, species dependence tests, toroidal null models of the hotspot overlap, hotspot rules and periods, habitat models with the built-up mask removed, record-count subsets, model fit, and the refit of 107 species with spatially blocked tuning (refit, in R). a06_summaries.py writes the summary tables behind Tables S4, S5, S9, S11, S14, S17, and S19. |
| validation | draw_validation_sample.py draws the stratified sample of 1,000 points. accuracy_assessment.py estimates the urban share and the overall, user's, and producer's accuracy of each map with bootstrap intervals (Table S15). |
| tables | build_si_tables.py, tables_mask_removed.py, and table_record_subsets.py write Tables S1 to S3, S6 to S8, S10, S12, S13, S16, and S18 to outputs/tables. |
| figures | The script behind each figure (see Figures). figstyle.py and figcommon.py hold the shared style and helpers. |

run_all.py runs the stages in order. From the repository folder,

    python run_all.py pipeline
    python run_all.py multires
    python run_all.py sdm
    python run_all.py analysis
    python run_all.py robustness
    python run_all.py validation
    python run_all.py tables
    python run_all.py figures

or `python run_all.py all` for every stage, and `python run_all.py --check` lists the source products that are present. One script of a stage runs with `python run_all.py <stage> <script>`, for example `python run_all.py figures fig3`. The pipeline, multires, sdm, and robustness stages read the source products. The tables and figures stages run from the derived data in data and the protected area and KBA polygons (see Data). The paths are set in config.py, and the environment variables below point the scripts to other copies.

| Variable | Default | Contents |
|---|---|---|
| BGD_DATA_ROOT | data/raw | Source products (see Sources), with GISD30 tiles in data/raw/GISD30 |
| BGD_ESA_DIR | BGD_DATA_ROOT/ESACCI | ESA CCI and C3S subsets |
| BGD_ESA_GLOBAL | none | Folders with the global ESA CCI and C3S files, for 00d_esa_subsets.py |
| BGD_GHSL_DIR, BGD_GAUD_DIR | BGD_DATA_ROOT/GHSL, BGD_DATA_ROOT/GAUD | GHS-BUILT-S and GAUD |
| BGD_SDM_RASTERS | BGD_DATA_ROOT/BinaryRasters_Built-upAreasRemoved | Habitat models, irreplaceability surface, and priority areas of the national prioritization |
| BGD_SDM_UNMASKED | BGD_DATA_ROOT/BinaryRasters | Habitat models without the built-up mask |
| BGD_RECORDS | BGD_DATA_ROOT/combinedRecords_thinned_up.csv | Thinned occurrence records of the prioritization |
| BGD_PA_SHP | inputs/BGD_PA_Jan2026_57.shp | Protected area polygons used for the figure insets |
| BGD_SDM_WORK | data/sdm_work | 1 km grids written by the sdm stage |
| BGD_OUT_FIG, BGD_OUT_TABLES | outputs/figures, outputs/tables | Figures and tables |

## Figures

Each script in figures writes its figure as PNG and PDF to outputs/figures/main or outputs/figures/supplementary. Run a script from the repository folder, for example

    python figures/fig3_species_status.py

Figures 5 and 6 and Figure S6 also read the 1 km grids in data/sdm_work, which the sdm stage writes from the habitat models.

| Figure | Content | Script (in figures/) |
|---|---|---|
| Figure 1 | Urban land under three products before and after aggregation | fig1_resolution.py |
| Figure 2 | Urban land within and around protected areas and Key Biodiversity Areas | fig2_data.py, fig2_distance_profile.py, fig2_pa_kba.py |
| Figure 3 | Urban land in the modeled habitat of 1,097 species by national threat status | fig3_species_status.py |
| Figure 4 | Urban land in modeled habitat by taxonomic group, habitat area, and national Red List category | fig4_species_groups.py |
| Figure 5 | Urban expansion hotspots against threatened species richness and irreplaceability | fig5_hotspots.py |
| Figure 6 | Overlap of urban expansion hotspots with irreplaceable land across products, null models, hotspot rules, and periods | fig6_hotspot_robustness.py |
| Figure 7 | Main results under five urban maps | fig7_five_maps.py |
| Figure S1 | Urban land of three products against independent built-up references | figS1_validation.py |
| Figure S2 | Robustness of the aggregation, version, and species results | figS2_robustness.py |
| Figure S3 | GHSL built-up surface and the binary maps derived from it | figS3_ghsl_threshold_maps.py |
| Figure S4 | Choice of the GHSL built-up threshold and sensitivity of the main results | figS4_ghsl_threshold.py |
| Figure S5 | Urban land in the cores and 0 to 5 km buffers of protected areas and Key Biodiversity Areas | figS5_site_ranking.py |
| Figure S6 | Urban land around the Sundarbans and in the habitat of species centered on it | figS6_sundarbans.py |
| Figure S7 | Nationally threatened species above urban share thresholds | figS7_threshold_counts.py |
| Figure S8 | Urban share of modeled habitat for each nationally threatened species | figS8_threatened_species.py |
| Figure S9 | Figure 4 with the built-up mask of the habitat models removed | fig4_species_groups.py unmasked |
| Figure S10 | The 12 most exposed species under IUCN range polygons and under the habitat models | figS10_most_exposed.py |

## Data

| Folder in data | Contents |
|---|---|
| pipeline | Boundaries, the 300 m rasters of the common grid, class areas, transitions, decomposition, zonal and validation tables, and the IUCN range and Sundarbans tables. |
| multires | GHSL-derived rasters at 100 and 300 m, the ladder tables, the tables under the GHSL-derived map, and the sensitivity tables. |
| sdm | Urban share of each species' modeled habitat, the threat-status tests, models, and threshold counts, and the hotspot overlap and validation tables. |
| analysis | Tables written by the analysis scripts. |
| robustness | Tables written by the robustness scripts, the null-model draws, the GHSL threshold maps, and the refit results. |
| validation | The sample design, the 1,000 points with their interpreted built-up share, and the accuracy tables. |
| tables | Tables behind Figures 1 and 2 and Tables S1 to S3. |
| supplemental | Data S1 to S3 as Excel workbooks. |
| figure_inputs | Panels a and b of Figure S6. |

The protected area, KBA, and IUCN range polygons, the habitat models, and the occurrence records are not redistributed. After downloading the World Database on Protected Areas and the World Database of Key Biodiversity Areas (see Sources), `python run_all.py pipeline 00b` writes data/pipeline/BGD_PA_Jan2026.geojson and data/pipeline/BGD_KBA_2021.geojson, which the figure scripts read.

## Environment

The scripts were run with Python 3.10, numpy 2.2, pandas 2.3, scipy 1.15, statsmodels 0.15, rasterio 1.4 (GDAL 3.10), geopandas 1.1, shapely 2.1, pyproj 3.7, pyogrio 0.13, matplotlib 3.10, openpyxl 3.1, netCDF4 1.7, and pillow 12.3. environment.yml creates a conda environment (`conda env create -f environment.yml`), and requirements.txt lists the packages for pip. The refit in robustness/refit uses R, and install_packages.R installs its packages.

## Sources

Land cover from GLC_FCS30D (Zhang et al. 2024, Earth System Science Data 16, 1353-1381, https://doi.org/10.5281/zenodo.8239305) and from the Copernicus Climate Change Service, land cover classification gridded maps from 1992 to present derived from satellite observations, versions 2.0.7 and 2.1.1 (https://doi.org/10.24381/cds.006f2c9a). Built-up surface from GHS-BUILT-S R2023A, European Commission, Joint Research Centre (Pesaresi and Politis 2023, https://doi.org/10.2905/9F06F36F-4B11-47EC-ABB0-4F8B7B1D72EA). Impervious surface from GISD30 (Zhang et al. 2022, Earth System Science Data 14, 1831-1856), available from Zenodo. Urban extent from GAUD (Liu et al. 2020, Nature Sustainability 3, 564-570, https://doi.org/10.6084/m9.figshare.11513178). Built-up land from ESA WorldCover 10 m 2020 v100 (Zanaga et al. 2021, https://doi.org/10.5281/zenodo.5571936). Validation imagery from Esri World Imagery Wayback (https://livingatlas.arcgis.com/wayback). Protected areas from the World Database on Protected Areas, January 2026 (UNEP-WCMC and IUCN, https://www.protectedplanet.net). Key Biodiversity Areas from the World Database of Key Biodiversity Areas, March 2021 (KBA Partnership, https://www.keybiodiversityareas.org). Species ranges from the IUCN Red List of Threatened Species, spatial data version 2025-1 (https://www.iucnredlist.org). Habitat models, irreplaceability surface, priority areas, and occurrence records from the national conservation prioritization of Bangladesh (Chowdhury et al. 2023, One Earth 6, 1315-1325), provided by its authors, with the code at https://github.com/ShawanChowdhury/bd_cons_plan. Administrative boundaries from geoBoundaries (https://www.geoboundaries.org). The data in data keep the licenses of their sources.

## License

CC BY-NC-ND 4.0. See LICENSE.
