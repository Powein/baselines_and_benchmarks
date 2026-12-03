# jeske_covered_sphere · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | wet · jeske23 | wet · sphipc_cuda | weak · jeske23 | weak · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.6 | 0.6 | 0.6 | 0.6 |
| `target_time_s` | 0.6 | 0.6 | 0.6 | 0.6 |
| `active_liquid_mass_drift_rel` | N/A | N/A | N/A | N/A |
| `max_speed_m_s` | 0.961925 | 1.50141 | 1.50987 | 1.61408 |
| `geometry_audit_passed` | N/A | True | N/A | True |
| `audit_method` | linear collision-tet endpoints | native independent accepted-segment replay | linear collision-tet endpoints | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | N/A | 0 | N/A | 0 |
| `solid_solid_ccd_hits` | N/A | 0 | N/A | 0 |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A |
| `final_upper_wet_fraction` | 0 | 0.534657 | 0.00469154 | 0.476826 |
| `final_equator_wet_fraction` | 0.0199094 | 0.23212 | 0.00235168 | 0.0968953 |
| `final_lower_wet_fraction` | 0.0039357 | 0.236332 | 0 | 0.104939 |
| `final_separation_angle_deg` | N/A | 180 | N/A | 80 |
| `final_attached_mass_kg` | 0.00412604 | 0.00195471 | 0.000997504 | 0.00115872 |
| `final_sphere_load_y_N` | N/A | -0.0276255 | N/A | -0.0158121 |
| `final_central_tail_band_fraction` | 1 | 1 | 0 | 0.25 |
| `final_min_shell_azimuth_fraction` | 1 | 0.5625 | 0 | 0.3125 |
| `final_lower_shell_azimuth_fraction` | 1 | 0.5625 | 0 | 0.375 |
| `max_separation_angle_deg` | N/A | 180 | N/A | 180 |
| `wall_time_s` | 4.141 | 907.406 | 3.406 | 762.391 |
| `ms_per_outer_frame` | 13.8033 | 3024.69 | 11.3533 | 2541.3 |
| `peak_vram_mib` | N/A | 123.108 | N/A | 92.7614 |
| `peak_ram_mib` | 49.7734 | 200.941 | 49.0898 | 198.18 |
| `accepted_segments` | N/A | 301 | N/A | 305 |
| `outer_frames` | 300 | 300 | 300 | 300 |
| `bisection_rejections` | N/A | 1 | N/A | 5 |
| `max_true_linear_residual` | N/A | 9.99964e-05 | N/A | 9.99995e-05 |
| `spawn_clearance_failures` | N/A | 0 | N/A | 0 |
| `spawned_particles` | N/A | 2590 | N/A | 2590 |
| `despawned_particles` | N/A | 1594 | N/A | 1762 |
| `max_active_particles` | N/A | 1068 | N/A | 873 |
| `upper_aabb_exits` | N/A | 0 | N/A | 0 |
| `initial_kg` | N/A | 0 | N/A | 0 |
| `spawned_kg` | N/A | 0.0130482 | N/A | 0.0130482 |
| `despawned_kg` | N/A | 0.00803041 | N/A | 0.00887678 |
| `final_kg` | N/A | 0.00501775 | N/A | 0.00417138 |
| `mass_balance_error_kg` | N/A | 3.69496e-16 | N/A | 3.07913e-16 |
| `mass_budget_passed` | N/A | True | N/A | True |
