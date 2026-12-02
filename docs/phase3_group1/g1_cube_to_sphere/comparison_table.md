# g1_cube_to_sphere · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | standard · sphipc_cuda | high_gamma · sphipc_cuda | high_viscosity · sphipc_cuda | no_surface_tension · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.036 | 0.036 | 0.036 | 0.036 |
| `target_time_s` | 0.036 | 0.036 | 0.036 | 0.036 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 |
| `max_speed_m_s` | 0.538716 | 0.663073 | 0.470897 | 0 |
| `geometry_audit_passed` | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | N/A | N/A | N/A | N/A |
| `solid_solid_ccd_hits` | N/A | N/A | N/A | N/A |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A |
| `initial_kg` | 6.4e-05 | 6.4e-05 | 6.4e-05 | 6.4e-05 |
| `final_kg` | 6.4e-05 | 6.4e-05 | 6.4e-05 | 6.4e-05 |
| `mass_balance_error_kg` | 1.35525e-19 | 1.35525e-19 | 1.35525e-19 | 1.35525e-19 |
| `mass_budget_passed` | True | True | True | True |
| `final_sphericity` | 0.996947 | 0.99824 | 0.99772 | 0.805996 |
| `final_inertia_axis_ratio` | 1.01259 | 1.00547 | 1.00888 | 1 |
| `final_hull_area_m2` | 6.12061e-05 | 6.10738e-05 | 6.12338e-05 | 7.776e-05 |
| `final_hull_surface_energy_J` | 4.40684e-06 | 8.79463e-06 | 4.40884e-06 | 0 |
| `final_core_minus_rim_pressure_Pa` | -308.697 | -620.288 | -240.847 | 0 |
| `final_laplace_pressure_Pa` | 58.0317 | 116.063 | 58.0317 | 0 |
| `final_central_virial_pressure_Pa` | 39.8526 | 86.6535 | 37.1102 | 0 |
| `final_virial_compression_Pa` | 101.394 | 216.36 | 124.842 | 0 |
| `final_virial_surface_Pa` | -61.5506 | -129.707 | -87.7654 | 0 |
| `final_virial_repulsion_Pa` | 0.0088757 | 0 | 0.0331716 | 0 |
| `final_core_density_over_rho0` | 1.00149 | 1.00225 | 1.00164 | 0.999972 |
| `final_shell_density_over_rho0` | 1.00315 | 1.00528 | 1.00304 | 0.852359 |
| `final_shell_to_core_density_ratio` | 1.00167 | 1.00303 | 1.0014 | 0.852383 |
| `max_sphericity` | 0.997668 | 0.998288 | 0.99772 | 0.805996 |
| `wall_time_s` | 12.954 | 12.875 | 10.75 | 2.812 |
| `ms_per_outer_frame` | 89.9583 | 89.4097 | 74.6528 | 19.5278 |
| `peak_vram_mib` | 117.465 | 126.578 | 135.297 | 29.7864 |
| `peak_ram_mib` | 146.176 | 146.504 | 146.738 | 140.707 |
| `accepted_segments` | 144 | 144 | 144 | 144 |
| `outer_frames` | 144 | 144 | 144 | 144 |
| `bisection_rejections` | 0 | 0 | 0 | 0 |
| `max_true_linear_residual` | 9.99966e-05 | 9.99952e-05 | 9.99836e-05 | 0 |
