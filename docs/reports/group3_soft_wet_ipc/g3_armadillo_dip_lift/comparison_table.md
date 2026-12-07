# g3_armadillo_dip_lift · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | hydrophilic_water · sphipc_cuda | hydrophobic · sphipc_cuda | hydrophilic_viscous · sphipc_cuda | dry_motion · sphipc_cuda | rigid_lift · sphipc_cuda |
|---|---|---|---|---|---|
| `status` | completed | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 |
| `target_time_s` | 0.2 | 0.2 | 0.2 | 0.2 | 0.2 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | N/A | 0 |
| `max_speed_m_s` | 1.03769 | 2.29672 | 1.15375 | 1.03439 | 0.829752 |
| `geometry_audit_passed` | True | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | N/A | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | 0 | 0 | 0 | 0 | 0 |
| `min_endpoint_det_F` | 0.398226 | 0.47438 | 0.381395 | 0.377326 | 1 |
| `min_segment_det_F` | 0.398226 | 0.47438 | 0.381395 | 0.377326 | 1 |
| `linear_collision_tet_failures` | 0 | 0 | 0 | 0 | 0 |
| `min_linear_collision_segment_det_F` | 0.398226 | 0.47438 | 0.381395 | 0.377326 | 1 |
| `initial_kg` | 0.00190566 | 0.00190566 | 0.00190566 | N/A | 0.00190566 |
| `final_kg` | 0.00190566 | 0.00190566 | 0.00190566 | N/A | 0.00190566 |
| `mass_balance_error_kg` | 1.95156e-17 | 1.95156e-17 | 1.95156e-17 | N/A | 1.95156e-17 |
| `mass_budget_passed` | True | True | True | N/A | True |
| `final_elevated_connected_mass_kg` | 0.00014848 | 2.048e-06 | 0.000171008 | 0 | 8.6528e-05 |
| `final_entrained_mass_kg` | 0.00014848 | 2.048e-06 | 0.000171008 | 0 | 8.6528e-05 |
| `final_residual_mass_kg` | 0.00014848 | 2.048e-06 | 0.000171008 | 0 | 8.6528e-05 |
| `final_isolated_drop_mass_kg` | 0.00014848 | 2.048e-06 | 0.000171008 | 0 | 8.6528e-05 |
| `final_isolated_drop_count` | 3 | 4 | 2 | 0 | 2 |
| `final_largest_drop_mass_kg` | 0.000146944 | 5.12e-07 | 0.000170496 | 0 | 7.7312e-05 |
| `final_fully_emerged` | 1 | 1 | 1 | 1 | 1 |
| `final_near_tip_mass_kg` | 7.0656e-05 | 1.024e-06 | 8.1408e-05 | 0 | 1.8432e-05 |
| `final_near_armour_mass_kg` | 7.3728e-05 | 1.024e-06 | 7.424e-05 | 0 | 6.8096e-05 |
| `final_tip_sag_m` | 0.00525581 | 0.000591231 | 0.00795314 | 0.00116526 | -2.70617e-16 |
| `final_wet_area_fraction` | 0.295425 | 0.0239395 | 0.28947 | 0 | 0.21112 |
| `final_clearance_above_bath_m` | 0.0223646 | 0.0237559 | 0.0203743 | 0.0233911 | 0.0239 |
| `final_bath_bridge` | 0 | 0 | 0 | 0 | 0 |
| `final_observed_break_time_s` | 0.127 | 0.067 | 0.136 | N/A | 0.108 |
| `peak_carried_mass_kg` | 0.000152064 | 2.048e-06 | 0.000178176 | 0 | 0.000198656 |
| `peak_tip_sag_m` | 0.0182732 | 0.0149183 | 0.0192877 | 0.0179491 | 8.22259e-16 |
| `longest_observed_bridge_s` | 0.009 | 0 | 0.014 | N/A | 0.067 |
| `wall_time_s` | 2241.67 | 808.203 | 2003.22 | 182.312 | 670.25 |
| `ms_per_outer_frame` | 11208.4 | 4041.01 | 10016.1 | 911.56 | 3351.25 |
| `peak_vram_mib` | 897.154 | 858.58 | 883.361 | 3.34301 | 888.706 |
| `peak_ram_mib` | 442.633 | 417.594 | 441.645 | 172.004 | 230.879 |
| `accepted_segments` | 202 | 200 | 202 | 201 | 200 |
| `outer_frames` | 200 | 200 | 200 | 200 | 200 |
| `bisection_rejections` | 2 | 0 | 2 | 1 | 0 |
| `max_true_linear_residual` | 0.0499685 | 0.04998 | 0.049984 | 9.99654e-05 | 0.049956 |
