# g4_sponge_squeeze · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | with_surface_tension · sphipc_cuda | no_surface_tension · sphipc_cuda |
|---|---|---|
| `status` | completed | completed |
| `completed_ratio` | 1 | 1 |
| `final_time_s` | 0.216 | 0.216 |
| `target_time_s` | 0.216 | 0.216 |
| `active_liquid_mass_drift_rel` | 0 | 0 |
| `max_speed_m_s` | 2.03151 | 2.37169 |
| `geometry_audit_passed` | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 |
| `solid_solid_ccd_hits` | 0 | 0 |
| `tet_inversion_failures` | 0 | 0 |
| `min_endpoint_det_F` | 0.326862 | 0.354982 |
| `min_segment_det_F` | 0.326862 | 0.354831 |
| `linear_collision_tet_failures` | 0 | 0 |
| `min_linear_collision_segment_det_F` | 0.326862 | 0.354831 |
| `initial_kg` | 0.000693116 | 0.000693116 |
| `final_kg` | 0.000693116 | 0.000693116 |
| `mass_balance_error_kg` | 3.36103e-18 | 3.36103e-18 |
| `mass_budget_passed` | True | True |
| `final_duck_com_lift_m` | 0.00280742 | 0.00359042 |
| `final_duck_bottom_gap_m` | 0.00215011 | 0.00345918 |
| `final_duck_tilt_deg` | 173.053 | 29.3454 |
| `final_duck_fluid_force_y_N` | 0.000156478 | 0.000126264 |
| `final_duck_com_vy_m_s` | -0.00535449 | -0.00688527 |
| `final_pore_water_kg` | 0.000294461 | 0 |
| `final_below_rack_water_kg` | 0.000317867 | 0.000693116 |
| `final_well_water_kg` | 0.000219147 | 0.000218014 |
| `final_sponge_compression` | 0.0190998 | -1.07356 |
| `final_sponge_height_m` | 0.00746148 | 0.0157731 |
| `final_sponge_below_rail_top_m` | 0.000559471 | 0.0140876 |
| `final_rain_pore_drained_kg` | 0.000138548 | 6.2101e-05 |
| `final_rain_pore_in_well_kg` | 6.43661e-05 | 1.03816e-05 |
| `final_platen_face_error_m` | 6.91823e-09 | 6.91823e-09 |
| `peak_duck_com_lift_m` | 0.00352079 | 0.00431733 |
| `peak_duck_bottom_gap_m` | 0.00261351 | 0.00434747 |
| `peak_sponge_compression` | 0.65365 | 0.555593 |
| `peak_pore_water_kg` | 0.000401864 | 0.000227452 |
| `peak_platen_face_error_m` | 3.5544e-06 | 3.55697e-06 |
| `peak_rain_pore_drained_kg` | 0.000138548 | 6.2101e-05 |
| `wall_time_s` | 13786.4 | 4240.31 |
| `ms_per_outer_frame` | 8531.17 | 2623.95 |
| `peak_vram_mib` | 3202.43 | 846.702 |
| `peak_ram_mib` | 734.59 | 697.121 |
| `accepted_segments` | 1618 | 1616 |
| `outer_frames` | 1616 | 1616 |
| `bisection_rejections` | 2 | 0 |
| `max_true_linear_residual` | 0.0499911 | 0.0498556 |
