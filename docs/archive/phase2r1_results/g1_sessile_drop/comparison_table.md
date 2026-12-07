# g1_sessile_drop · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | angle_60 · sphipc_cuda | angle_30 · sphipc_cuda | angle_90 · sphipc_cuda | angle_120 · sphipc_cuda | angle_140 · sphipc_cuda |
|---|---|---|---|---|---|
| `status` | completed | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.04 | 0.04 | 0.04 | 0.04 | 0.04 |
| `target_time_s` | 0.04 | 0.04 | 0.04 | 0.04 | 0.04 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 | 0 |
| `max_speed_m_s` | 0.447925 | 0.456024 | 0.437731 | 0.434246 | 0.433645 |
| `geometry_audit_passed` | True | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | 0 | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A | N/A |
| `initial_kg` | 1.67552e-05 | 1.67552e-05 | 1.67552e-05 | 1.67552e-05 | 1.67552e-05 |
| `final_kg` | 1.67552e-05 | 1.67552e-05 | 1.67552e-05 | 1.67552e-05 | 1.67552e-05 |
| `mass_balance_error_kg` | 2.03288e-20 | 2.03288e-20 | 2.03288e-20 | 2.03288e-20 | 2.03288e-20 |
| `mass_budget_passed` | True | True | True | True | True |
| `final_drop_height_m` | 0.00122 | 0.000530432 | 0.00178685 | 0.00229957 | 0.00263794 |
| `final_spread_radius_m` | 0.00276067 | 0.00402954 | 0.00209596 | 0.00157611 | 0.00120454 |
| `final_apparent_angle_deg` | 47.6834 | 14.9981 | 80.8964 | 111.147 | 130.915 |
| `final_centroid_y_m` | 0.000431611 | 0.000203892 | 0.000674191 | 0.000964934 | 0.00120703 |
| `final_y_min_over_dx` | 0.230142 | 0.218763 | 0.354047 | 0.384599 | 0.519996 |
| `final_young_angle_deg` | 60 | 30 | 90 | 120 | 140 |
| `final_ba_height_m` | 0.00137938 | 0.000835485 | 0.00185811 | 0.00228328 | 0.00250783 |
| `final_ba_footprint_m` | 0.00261616 | 0.00347386 | 0.00208152 | 0.00160217 | 0.00127984 |
| `final_ba_apparent_angle_deg` | 55.6013 | 27.0463 | 83.5086 | 109.885 | 125.926 |
| `final_gravity_angle_correction_deg` | -4.39867 | -2.95369 | -6.49143 | -10.1146 | -14.0739 |
| `final_angle_error_deg` | -7.91789 | -12.0482 | -2.61217 | 1.26171 | 4.98918 |
| `max_spread_radius_m` | 0.00276459 | 0.00404011 | 0.00213249 | 0.00210142 | 0.00210142 |
| `wall_time_s` | 1681.03 | 5911.64 | 358.422 | 578.546 | 508.047 |
| `ms_per_outer_frame` | 13448.2 | 47293.1 | 2867.38 | 4628.37 | 4064.38 |
| `peak_vram_mib` | 276.709 | 394.868 | 66.2372 | 133.747 | 141.94 |
| `peak_ram_mib` | 237.938 | 1037.05 | 183.926 | 995.488 | 181.039 |
| `accepted_segments` | 132 | 230 | 127 | 127 | 131 |
| `outer_frames` | 125 | 125 | 125 | 125 | 125 |
| `bisection_rejections` | 7 | 105 | 2 | 2 | 6 |
| `max_true_linear_residual` | 9.99999e-05 | 9.99995e-05 | 9.9994e-05 | 9.99986e-05 | 9.9997e-05 |

| Metric | no_surface_tension · sphipc_cuda |
|---|---|
| `status` | completed |
| `completed_ratio` | 1 |
| `final_time_s` | 0.04 |
| `target_time_s` | 0.04 |
| `active_liquid_mass_drift_rel` | 0 |
| `max_speed_m_s` | 0.112411 |
| `geometry_audit_passed` | True |
| `audit_method` | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 |
| `solid_solid_ccd_hits` | 0 |
| `tet_inversion_failures` | N/A |
| `min_endpoint_det_F` | N/A |
| `min_segment_det_F` | N/A |
| `initial_kg` | 1.67552e-05 |
| `final_kg` | 1.67552e-05 |
| `mass_balance_error_kg` | 2.03288e-20 |
| `mass_budget_passed` | True |
| `final_drop_height_m` | 0.000507854 |
| `final_spread_radius_m` | 0.00500759 |
| `final_apparent_angle_deg` | 11.5819 |
| `final_centroid_y_m` | 9.63131e-05 |
| `final_y_min_over_dx` | 0.28371 |
| `final_young_angle_deg` | 60 |
| `final_ba_height_m` | N/A |
| `final_ba_footprint_m` | N/A |
| `final_ba_apparent_angle_deg` | N/A |
| `final_gravity_angle_correction_deg` | N/A |
| `final_angle_error_deg` | N/A |
| `max_spread_radius_m` | 0.00500759 |
| `wall_time_s` | 39.547 |
| `ms_per_outer_frame` | 316.376 |
| `peak_vram_mib` | 39.8944 |
| `peak_ram_mib` | 177.977 |
| `accepted_segments` | 125 |
| `outer_frames` | 125 |
| `bisection_rejections` | 0 |
| `max_true_linear_residual` | 9.99711e-05 |
