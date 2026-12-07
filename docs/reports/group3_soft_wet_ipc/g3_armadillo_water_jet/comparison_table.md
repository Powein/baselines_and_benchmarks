# g3_armadillo_water_jet · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | hydrophilic · sphipc_cuda | hydrophobic · sphipc_cuda | no_surface_tension · sphipc_cuda | rigid_armadillo · sphipc_cuda | dry_gravity · sphipc_cuda |
|---|---|---|---|---|---|
| `status` | completed | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.032 | 0.032 | 0.032 | 0.032 | 0.032 |
| `target_time_s` | 0.032 | 0.032 | 0.032 | 0.032 | 0.032 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 | N/A |
| `max_speed_m_s` | 2.00049 | 2.04034 | 2.29279 | 2.21878 | 0.35547 |
| `geometry_audit_passed` | True | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | 0 | N/A |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | 0 | 0 | 0 | 0 | 0 |
| `min_endpoint_det_F` | 0.402122 | 0.440343 | 0.437315 | 1 | 0.494094 |
| `min_segment_det_F` | 0.402122 | 0.440343 | 0.437315 | 1 | 0.494094 |
| `linear_collision_tet_failures` | 0 | 0 | 0 | 0 | 0 |
| `min_linear_collision_segment_det_F` | 0.402122 | 0.440343 | 0.437315 | 1 | 0.494094 |
| `initial_kg` | 9.65097e-05 | 9.65097e-05 | 9.65097e-05 | 9.65097e-05 | N/A |
| `final_kg` | 9.65097e-05 | 9.65097e-05 | 9.65097e-05 | 9.65097e-05 | N/A |
| `mass_balance_error_kg` | 5.14996e-19 | 5.14996e-19 | 5.14996e-19 | 5.14996e-19 | N/A |
| `mass_budget_passed` | True | True | True | True | N/A |
| `final_ear_deflection_m` | 0.00724349 | 0.00535798 | 0.00518174 | 0 | 0.00325298 |
| `final_torso_deflection_m` | 0.00712371 | 0.0054752 | 0.00547979 | 0 | 0.00334199 |
| `final_wet_area_fraction` | 0.254001 | 0.0159934 | 0.0038757 | 0.262796 | 0 |
| `final_attached_mass_kg` | 4.82549e-05 | 2.77831e-06 | 5.36165e-07 | 5.11307e-05 | 0 |
| `final_axial_fluid_impulse_Ns` | 8.85026e-05 | 4.93769e-05 | 5.23316e-05 | 9.85369e-05 | 0 |
| `final_axial_jet_drag_N` | 0.00090677 | 2.65111e-05 | 8.46443e-07 | 0.000694777 | 0 |
| `peak_ear_deflection_m` | 0.00724349 | 0.00535798 | 0.00518174 | 0 | 0.00325298 |
| `peak_torso_deflection_m` | 0.00712371 | 0.0054752 | 0.00547979 | 0 | 0.00334199 |
| `peak_jet_drag_N` | 0.00785329 | 0.00655522 | 0.00743169 | 0.0138437 | 0 |
| `wall_time_s` | 827 | 607.469 | 297.797 | 974.515 | 39.5 |
| `ms_per_outer_frame` | 10337.5 | 7593.36 | 3722.46 | 12181.4 | 493.75 |
| `peak_vram_mib` | 346.028 | 318.437 | 88.9286 | 349.695 | 3.26797 |
| `peak_ram_mib` | 228.492 | 204.648 | 199.051 | 209.387 | 171.543 |
| `accepted_segments` | 82 | 83 | 85 | 88 | 80 |
| `outer_frames` | 80 | 80 | 80 | 80 | 80 |
| `bisection_rejections` | 2 | 3 | 5 | 8 | 0 |
| `max_true_linear_residual` | 0.0499338 | 0.049925 | 0.0490163 | 0.0499306 | 9.99872e-05 |
