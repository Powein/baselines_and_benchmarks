# g2_stream_over_sphere · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | hydrophilic_30 · sphipc_cuda | neutral_90 · sphipc_cuda | hydrophobic_130 · sphipc_cuda | no_surface_tension · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.0336 | 0.0336 | 0.0336 | 0.0336 |
| `target_time_s` | 0.0336 | 0.0336 | 0.0336 | 0.0336 |
| `active_liquid_mass_drift_rel` | N/A | N/A | N/A | N/A |
| `max_speed_m_s` | 2.21521 | 2.41512 | 1.62555 | 1.34051 |
| `geometry_audit_passed` | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A |
| `spawn_clearance_failures` | 0 | 0 | 0 | 0 |
| `spawned_particles` | 8129 | 8145 | 8138 | 8148 |
| `despawned_particles` | 3 | 0 | 0 | 2131 |
| `max_active_particles` | 8126 | 8145 | 8138 | 6017 |
| `upper_aabb_exits` | 0 | 0 | 0 | 0 |
| `initial_kg` | 0 | 0 | 0 | 0 |
| `spawned_kg` | 0.000520256 | 0.00052128 | 0.000520832 | 0.000521472 |
| `despawned_kg` | 1.92e-07 | 0 | 0 | 0.000136384 |
| `final_kg` | 0.000520064 | 0.00052128 | 0.000520832 | 0.000385088 |
| `mass_balance_error_kg` | 5.61617e-17 | 5.5728e-17 | 5.59448e-17 | 6.06069e-17 |
| `mass_budget_passed` | True | True | True | True |
| `final_upper_wet_fraction` | 0.974455 | 0.98163 | 0.964188 | 0.751402 |
| `final_equator_wet_fraction` | 0.993856 | 0.983824 | 0.868392 | 0.000584612 |
| `final_lower_wet_fraction` | 0.965795 | 0.943743 | 0.15298 | 0 |
| `final_separation_angle_deg` | 180 | 180 | 150 | 60 |
| `final_attached_mass_kg` | 0.00015264 | 0.000152512 | 0.000109824 | 2.3552e-05 |
| `final_sphere_load_y_N` | -0.00834549 | -0.00878754 | -0.00839379 | -0.00693325 |
| `final_particles_behind_nozzle_cap` | 0 | 0 | 0 | 0 |
| `max_separation_angle_deg` | 180 | 180 | 160 | 70 |
| `max_particles_behind_nozzle_cap` | 0 | 0 | 0 | 0 |
| `wall_time_s` | 672.875 | 567.016 | 555.063 | 60.672 |
| `ms_per_outer_frame` | 8010.42 | 6750.19 | 6607.89 | 722.286 |
| `peak_vram_mib` | 1339.46 | 1263.02 | 1127.77 | 189.08 |
| `peak_ram_mib` | 421.051 | 426.457 | 352.379 | 204.738 |
| `accepted_segments` | 85 | 85 | 85 | 84 |
| `outer_frames` | 84 | 84 | 84 | 84 |
| `bisection_rejections` | 1 | 1 | 1 | 0 |
| `max_true_linear_residual` | 9.99978e-05 | 9.99982e-05 | 9.9998e-05 | 9.99888e-05 |
