# g1_cube_to_sphere · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | standard · sphipc_cuda | high_gamma · sphipc_cuda | high_viscosity · sphipc_cuda | no_surface_tension · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.036 | 0.036 | 0.036 | 0.036 |
| `target_time_s` | 0.036 | 0.036 | 0.036 | 0.036 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 |
| `max_speed_m_s` | 0.538714 | 0.663074 | 0.470895 | 0 |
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
| `final_sphericity` | 0.997183 | 0.998178 | 0.997773 | 0.805996 |
| `final_inertia_axis_ratio` | 1.0077 | 1.01285 | 1.0138 | 1 |
| `final_hull_area_m2` | 6.11822e-05 | 6.10776e-05 | 6.12121e-05 | 7.776e-05 |
| `final_hull_surface_energy_J` | 4.40512e-06 | 8.79518e-06 | 4.40727e-06 | 0 |
| `final_core_minus_rim_pressure_Pa` | -319.581 | -612.267 | -254.611 | 0 |
| `final_laplace_pressure_Pa` | 58.0317 | 116.063 | 58.0317 | 0 |
| `final_central_virial_pressure_Pa` | 39.1716 | 80.0836 | 35.2336 | 0 |
| `final_virial_compression_Pa` | 101.702 | 204.433 | 119.192 | 0 |
| `final_virial_surface_Pa` | -62.53 | -124.349 | -83.991 | 0 |
| `final_virial_repulsion_Pa` | 0 | 0 | 0.0321321 | 0 |
| `final_core_density_over_rho0` | 1.00151 | 1.00214 | 1.0016 | 0.999972 |
| `final_shell_density_over_rho0` | 1.00318 | 1.00528 | 1.00308 | 0.852359 |
| `final_shell_to_core_density_ratio` | 1.00167 | 1.00313 | 1.00147 | 0.852383 |
| `max_sphericity` | 0.997764 | 0.998178 | 0.997773 | 0.805996 |
| `wall_time_s` | 69.328 | 98.641 | 48.594 | 3.953 |
| `ms_per_outer_frame` | 481.444 | 685.007 | 337.458 | 27.4514 |
| `peak_vram_mib` | 43.7673 | 41.8407 | 43.6996 | 6.02959 |
| `peak_ram_mib` | 158.355 | 157.488 | 159.273 | 136.695 |
| `accepted_segments` | 144 | 144 | 144 | 144 |
| `outer_frames` | 144 | 144 | 144 | 144 |
| `bisection_rejections` | 0 | 0 | 0 | 0 |
| `max_true_linear_residual` | 9.99895e-05 | 9.99989e-05 | 9.99861e-05 | 0 |
