# g2_droplet_crown_splash · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | standard_water · sphipc_cuda | low_gamma · sphipc_cuda | no_surface_tension · sphipc_cuda | high_viscosity · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.0105 | 0.0105 | 0.0105 | 0.0105 |
| `target_time_s` | 0.0105 | 0.0105 | 0.0105 | 0.0105 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 |
| `max_speed_m_s` | 3.49361 | 3.37713 | 3.54508 | 3.41027 |
| `geometry_audit_passed` | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A |
| `initial_kg` | 0.000613862 | 0.000613862 | 0.000613862 | 0.000613862 |
| `final_kg` | 0.000613862 | 0.000613862 | 0.000613862 | 0.000613862 |
| `mass_balance_error_kg` | 3.79471e-18 | 3.79471e-18 | 3.79471e-18 | 3.79471e-18 |
| `mass_budget_passed` | True | True | True | True |
| `final_crown_height_m` | 0.00529225 | 0.00846441 | 0.00845945 | 0.00321947 |
| `final_crown_radius_m` | 0.0114157 | 0.0118952 | 0.0110412 | 0.0106476 |
| `final_escaped_particle_fraction` | 0.0439733 | 0.0408237 | 0.0474864 | 0 |
| `final_detached_pool_splash_particles` | 20 | 240 | 668 | 0 |
| `final_detached_pool_splash_components` | 20 | 72 | 505 | 0 |
| `final_liquid_kinetic_energy_J` | 6.31591e-05 | 9.06176e-05 | 0.000115663 | 1.5541e-05 |
| `final_net_kinetic_loss_J` | 0.000233319 | 0.00020586 | 0.000180815 | 0.000280937 |
| `peak_crown_height_m` | 0.00529225 | 0.00846441 | 0.00845945 | 0.00330848 |
| `peak_crown_radius_m` | 0.0114157 | 0.0118952 | 0.0110412 | 0.0106476 |
| `wall_time_s` | 254.781 | 246.109 | 83.5 | 198.844 |
| `ms_per_outer_frame` | 3033.11 | 2929.87 | 994.048 | 2367.19 |
| `peak_vram_mib` | 1610.48 | 1610.39 | 654.649 | 1616.79 |
| `peak_ram_mib` | 689.086 | 686.988 | 405.484 | 687.082 |
| `accepted_segments` | 84 | 84 | 84 | 84 |
| `outer_frames` | 84 | 84 | 84 | 84 |
| `bisection_rejections` | 0 | 0 | 0 | 0 |
| `max_true_linear_residual` | 9.99785e-05 | 9.99834e-05 | 9.97535e-05 | 9.98728e-05 |
