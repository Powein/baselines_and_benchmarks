# g1_droplet_coalescence · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | water_merge · sphipc_cuda | viscous_merge · sphipc_cuda | asymmetric_radii · sphipc_cuda | no_surface_tension · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.04 | 0.04 | 0.04 | 0.04 |
| `target_time_s` | 0.04 | 0.04 | 0.04 | 0.04 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 |
| `max_speed_m_s` | 0.582329 | 0.396273 | 0.649931 | 0.150517 |
| `geometry_audit_passed` | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | N/A | N/A | N/A | N/A |
| `solid_solid_ccd_hits` | N/A | N/A | N/A | N/A |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A |
| `initial_kg` | 3.43146e-05 | 3.43146e-05 | 2.43955e-05 | 3.43146e-05 |
| `final_kg` | 3.43146e-05 | 3.43146e-05 | 2.43955e-05 | 3.43146e-05 |
| `mass_balance_error_kg` | 1.49078e-19 | 1.49078e-19 | 6.77626e-20 | 1.49078e-19 |
| `mass_budget_passed` | True | True | True | True |
| `final_neck_radius_m` | 0.00187248 | 0.00199341 | 0.00174318 | N/A |
| `final_mixed_midplane_equivalent_radius_m` | 0.00187248 | 0.00199341 | 0.00174318 | 0.00442523 |
| `final_components` | 1 | 1 | 1 | 41 |
| `final_largest_component_mass_fraction` | 1 | 1 | 1 | 0.946738 |
| `final_axis_ratio` | 1.21657 | 1.03387 | 1.02004 | 3.85559 |
| `final_hull_energy_drop_J` | 1.08302e-06 | 1.09769e-06 | 7.58614e-07 | 0 |
| `first_single_component_s` | 0.00096 | 0.00128 | 0.00096 | 0.00192 |
| `max_neck_radius_m` | 0.00235753 | 0.00205752 | 0.00202993 | 0.00292757 |
| `wall_time_s` | 493.312 | 298.937 | 249.297 | 20.094 |
| `ms_per_outer_frame` | 3946.5 | 2391.5 | 1994.38 | 160.752 |
| `peak_vram_mib` | 56.7772 | 56.595 | 37.9652 | 21.2004 |
| `peak_ram_mib` | 173.746 | 170.922 | 156.305 | 151.547 |
| `accepted_segments` | 134 | 129 | 137 | 125 |
| `outer_frames` | 125 | 125 | 125 | 125 |
| `bisection_rejections` | 9 | 4 | 12 | 0 |
| `max_true_linear_residual` | 9.9998e-05 | 9.99956e-05 | 9.99994e-05 | 9.99622e-05 |
