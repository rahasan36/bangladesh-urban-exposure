# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

import os, sys, subprocess, time

PKG = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

STAGES = [
    ("pipeline", ["00b_prepare_vectors.py", "00_synthetic_tests.py", "01_harmonize.py", "02_areas_transitions.py", "03_decomposition.py",
                  "04_pa_kba_buffers.py", "05a_species_prep.py", "05b_species_zonal.py", "05c_species_models.py", "06_hotspots.py",
                  "07_species_special.py", "08_tile_test.py", "09_validation.py"]),
    ("multires", ["01_ladder_glc.py", "02_ladder_glc_strips.py", "03_ladder_ghsl.py", "04_ghsl_thresholds.py", "05_zones_species.py",
                  "05z_zones_ladder.py", "06_ghsl_full.py", "07_sensitivities.py", "08_sundarbans_buffers.py"]),
    ("sdm", ["00_build_sdm_grid.py", "01_species_urban_share.py", "02_species_tests_models.py", "03_hotspot_masks.py",
             "04_hotspot_overlaps.py", "05_validation_hotspots.py"]),
    ("analysis", ["hotspot_domain.py", "group_gain_tests.py", "family_mixed_model.py", "share2020_models.py", "matched_rankings.py",
                  "site_reconcile.py", "species_models_unmasked.py", "data_s1.py"]),
    ("robustness", ["a00_build_sdm_grid.py", "a01_grid_alignment.py", "a02_ghsl_thresholds.py", "a03_esa_versions.py", "a04_species_dependence.py",
                    "a04b_species_dependence_unmasked.py", "a05_hotspot_null.py", "a07_hotspot_masks.py", "a09_gisd30_grid.py", "a10_gisd30_measures.py",
                    "a12_ghsl_threshold_choice.py", "a13_ghsl_quantity_threshold.py", "a14_ghsl_built.py", "a15_sundarbans.py", "a16_mask_restored.py",
                    "a17_hotspot_null_draws.py", "a18_ghsl_threshold_maps.py", "a19_unmasked_habitat.py", "a20_iucn_ghsl.py", "a21_model_fit.py",
                    "a22_refit_compare.py", "a23_refit_sample_check.py", "a06_summaries.py"]),
    ("validation", ["accuracy_assessment.py"]),
    ("figures", ["fig2_data.py", "fig2_distance_profile.py"]),
    ("tables", ["build_si_tables.py", "tables_mask_removed.py", "table_record_subsets.py"]),
    ("figures", ["fig1_resolution.py", "fig2_pa_kba.py", "fig3_species_status.py", "fig4_species_groups.py", "fig4_species_groups.py unmasked",
                 "fig5_hotspots.py", "fig6_hotspot_robustness.py", "fig7_five_maps.py", "figS1_validation.py", "figS2_robustness.py",
                 "figS3_ghsl_threshold_maps.py", "figS4_ghsl_threshold.py", "figS5_site_ranking.py", "figS6_sundarbans.py", "figS7_threshold_counts.py",
                 "figS8_threatened_species.py", "figS10_most_exposed.py"]),
]

def run(script, cwd, args=()):
    for _ in range(1000):
        t0 = time.time()
        p = subprocess.run([PY, script, *args], cwd=cwd, text=True, capture_output=True)
        tail = (p.stdout + p.stderr).strip().splitlines()
        print(f"  {script}: exit {p.returncode}, {time.time() - t0:.0f}s")
        if p.returncode != 0:
            print("\n".join(tail[-30:])); raise SystemExit(f"{script} failed")
        if "CONTINUE" not in p.stdout: return
    raise SystemExit(f"{script} did not finish")

if __name__ == "__main__":
    a = sys.argv[1:] or ["all"]
    if a[0] == "--check":
        run("00a_download_inputs.py", os.path.join(PKG, "pipeline"), ["--check"]); sys.exit()
    only = a[1] if len(a) > 1 else None
    for folder, scripts in STAGES:
        if a[0] not in ("all", folder): continue
        for s in scripts:
            if only and not s.startswith(only): continue
            print(f"[{folder}] {s}"); run(s.split()[0], os.path.join(PKG, folder), s.split()[1:])
    print("done")
