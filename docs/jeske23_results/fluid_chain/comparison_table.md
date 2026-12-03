# jeske_fluid_chain · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | reference · jeske23 | reference · sphipc_cuda | reference · akinci13 |
|---|---|---|---|
| `status` | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 |
| `final_time_s` | 0.135 | 0.135 | 0.135 |
| `target_time_s` | 0.135 | 0.135 | 0.135 |
| `active_liquid_mass_drift_rel` | N/A | N/A | N/A |
| `max_speed_m_s` | 2.3995 | 1.61066 | 2.03519 |
| `geometry_audit_passed` | N/A | True | N/A |
| `audit_method` | linear collision-tet endpoints | native independent accepted-segment replay | linear collision-tet endpoints |
| `fluid_solid_ccd_hits` | N/A | 0 | N/A |
| `solid_solid_ccd_hits` | N/A | 0 | N/A |
| `tet_inversion_failures` | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A |
| `final_sheet_width_m` | 0.019339 | 0.0227792 | 0.0256357 |
| `final_min_sheet_thickness_m` | 0.00085 | 0.00085 | 0.00085 |
| `final_sheet_rms_thickness_m` | 0.00131133 | 0.00098128 | 0.00179421 |
| `final_sheet_outline_angular_fraction` | 1 | 1 | 1 |
| `final_largest_component_fraction` | 1 | 1 | 0.266499 |
| `final_merged_downstream_fraction` | 1 | 1 | 0.266499 |
| `final_first_z_leaf` | 1 | 1 | 1 |
| `final_orthogonal_x_leaf` | 0 | 0 | 0 |
| `final_orthogonal_depth_m` | N/A | N/A | N/A |
| `max_sheet_width_m` | 0.0193719 | 0.0248808 | 0.0288563 |
| `wall_time_s` | 6.844 | 620.593 | 3.953 |
| `ms_per_outer_frame` | 34.22 | 3102.96 | 19.765 |
| `peak_vram_mib` | N/A | 1316.29 | N/A |
| `peak_ram_mib` | 59.3594 | 271.66 | 61.293 |
| `accepted_segments` | N/A | 200 | N/A |
| `outer_frames` | 200 | 200 | 200 |
| `bisection_rejections` | N/A | 0 | N/A |
| `max_true_linear_residual` | N/A | 0.0001 | N/A |
| `spawn_clearance_failures` | N/A | 0 | N/A |
| `spawned_particles` | N/A | 12859 | N/A |
| `despawned_particles` | N/A | 3181 | N/A |
| `max_active_particles` | N/A | 10315 | N/A |
| `upper_aabb_exits` | N/A | 0 | N/A |
| `initial_kg` | N/A | 0 | N/A |
| `spawned_kg` | N/A | 0.00789703 | N/A |
| `despawned_kg` | N/A | 0.00195353 | N/A |
| `final_kg` | N/A | 0.0059435 | N/A |
| `mass_balance_error_kg` | N/A | 1.18655e-15 | N/A |
| `mass_budget_passed` | N/A | True | N/A |
