# g2_colliding_jets · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | standard_water · sphipc_cuda | high_gamma · sphipc_cuda | no_surface_tension · sphipc_cuda | viscous · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.02688 | 0.02688 | 0.02688 | 0.02688 |
| `target_time_s` | 0.02688 | 0.02688 | 0.02688 | 0.02688 |
| `active_liquid_mass_drift_rel` | N/A | N/A | N/A | N/A |
| `max_speed_m_s` | 2.11101 | 1.93048 | 2.08233 | 1.80867 |
| `geometry_audit_passed` | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A |
| `spawn_clearance_failures` | 0 | 0 | 0 | 0 |
| `spawned_particles` | 9576 | 9523 | 9576 | 9576 |
| `despawned_particles` | 0 | 0 | 855 | 0 |
| `max_active_particles` | 9576 | 9523 | 8721 | 9576 |
| `upper_aabb_exits` | 0 | 0 | 0 | 0 |
| `initial_kg` | 0 | 0 | 0 | 0 |
| `spawned_kg` | 0.000446778 | 0.000444305 | 0.000446778 | 0.000446778 |
| `despawned_kg` | 0 | 0 | 3.98909e-05 | 0 |
| `final_kg` | 0.000446778 | 0.000444305 | 0.000406887 | 0.000446778 |
| `mass_balance_error_kg` | 3.52366e-18 | 3.52366e-18 | 3.25261e-18 | 3.52366e-18 |
| `mass_budget_passed` | True | True | True | True |
| `final_sheet_width_m` | 0.0091055 | 0.00729256 | 0.0189782 | 0.00693871 |
| `final_min_sheet_thickness_m` | 0.00036 | 0.00036 | 0.00036 | 0.00036 |
| `final_sheet_rms_thickness_m` | 0.000586728 | 0.000856905 | 0.000528926 | 0.000738146 |
| `final_sheet_outline_angular_fraction` | 1 | 1 | 1 | 1 |
| `final_largest_component_fraction` | 1 | 1 | 0.853783 | 1 |
| `final_merged_downstream_fraction` | 1 | 1 | 0.853783 | 1 |
| `final_particles_behind_nozzle_cap` | 0 | 0 | 0 | 0 |
| `max_sheet_width_m` | 0.0091057 | 0.00729256 | 0.0189782 | 0.00693871 |
| `max_particles_behind_nozzle_cap` | 0 | 0 | 0 | 0 |
| `wall_time_s` | 233.485 | 304.172 | 57.078 | 132.953 |
| `ms_per_outer_frame` | 2779.58 | 3621.1 | 679.5 | 1582.77 |
| `peak_vram_mib` | 1289 | 1375.38 | 282.388 | 1404.06 |
| `peak_ram_mib` | 233.168 | 240.406 | 185.59 | 236.891 |
| `accepted_segments` | 84 | 86 | 84 | 84 |
| `outer_frames` | 84 | 84 | 84 | 84 |
| `bisection_rejections` | 0 | 2 | 0 | 0 |
| `max_true_linear_residual` | 9.99988e-05 | 9.99985e-05 | 9.99999e-05 | 9.99911e-05 |
