# g3_wet_soft_balls_collision · standard

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | thin_liquid · sphipc_cuda | thick_liquid · sphipc_cuda | dry · sphipc_cuda | no_wetting · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.018 | 0.018 | 0.018 | 0.018 |
| `target_time_s` | 0.018 | 0.018 | 0.018 | 0.018 |
| `active_liquid_mass_drift_rel` | 0 | 0 | N/A | 0 |
| `max_speed_m_s` | 2.4641 | 1.05993 | 1.09301 | 1.92433 |
| `geometry_audit_passed` | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | N/A | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | 0 | 0 | 0 | 0 |
| `min_endpoint_det_F` | 0.652641 | 0.716089 | 0.611365 | 0.649499 |
| `min_segment_det_F` | 0.652641 | 0.716089 | 0.611365 | 0.649499 |
| `linear_collision_tet_failures` | 0 | 0 | 0 | 0 |
| `min_linear_collision_segment_det_F` | 0.652641 | 0.716089 | 0.611365 | 0.649499 |
| `initial_kg` | 0.000230901 | 0.000230901 | N/A | 0.000230901 |
| `final_kg` | 0.000230901 | 0.000230901 | N/A | 0.000230901 |
| `mass_balance_error_kg` | 3.3285e-17 | 3.3285e-17 | N/A | 3.3285e-17 |
| `mass_budget_passed` | True | True | N/A | True |
| `final_axial_compression` | 0 | 0 | 0.0122901 | 0 |
| `final_center_distance_m` | 0.00969708 | 0.00664918 | 0.0154253 | 0.0100862 |
| `final_axial_skin_gap_m` | 0.00356036 | 0.000554639 | 0.00950069 | 0.00393488 |
| `final_relative_velocity_m_s` | 0.422409 | -0.0811847 | 1.0446 | 0.495421 |
| `final_bridge_mass_kg` | 5.69562e-05 | 1.93868e-05 | 0 | 5.81907e-05 |
| `final_film_bridge` | 1 | 1 | 0 | 1 |
| `final_observed_break_time_s` | N/A | N/A | N/A | N/A |
| `final_free_restitution` | N/A | N/A | 0.696398 | N/A |
| `peak_axial_compression` | 0.325633 | 0.375172 | 0.354712 | 0.320224 |
| `min_center_distance_m` | 0.00333069 | 0.00408142 | 0.0031507 | 0.00332073 |
| `longest_observed_bridge_s` | 0.0173 | 0.0172 | N/A | 0.0174 |
| `wall_time_s` | 3387.81 | 388.281 | 161.75 | 2802.95 |
| `ms_per_outer_frame` | 37642.4 | 4314.23 | 1797.22 | 31143.9 |
| `peak_vram_mib` | 4355.82 | 4136.62 | 4.11047 | 3967.19 |
| `peak_ram_mib` | 538.23 | 551.129 | 177.465 | 539.34 |
| `accepted_segments` | 113 | 90 | 93 | 106 |
| `outer_frames` | 90 | 90 | 90 | 90 |
| `bisection_rejections` | 23 | 0 | 3 | 16 |
| `max_true_linear_residual` | 0.0499923 | 0.0433198 | 9.99777e-05 | 0.0497905 |
