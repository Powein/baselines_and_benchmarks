# g1_droplet_coalescence · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | water_merge · sphipc_cuda | viscous_merge · sphipc_cuda | asymmetric_radii · sphipc_cuda | no_surface_tension · sphipc_cuda |
|---|---|---|---|---|
| `status` | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.04 | 0.04 | 0.04 | 0.04 |
| `target_time_s` | 0.04 | 0.04 | 0.04 | 0.04 |
| `active_liquid_mass_drift_rel` | 0 | 0 | 0 | 0 |
| `max_speed_m_s` | 0.70024 | 0.396286 | 0.801463 | 0.150514 |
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
| `final_neck_radius_m` | 0.0018794 | 0.00210124 | 0.00179457 | N/A |
| `final_mixed_midplane_equivalent_radius_m` | 0.0018794 | 0.00210124 | 0.00179457 | 0.00442523 |
| `final_components` | 1 | 1 | 1 | 43 |
| `final_largest_component_mass_fraction` | 1 | 1 | 1 | 0.925433 |
| `final_axis_ratio` | 1.20634 | 1.0526 | 1.03766 | 3.85488 |
| `final_hull_energy_drop_J` | 1.08612e-06 | 1.09616e-06 | 7.57861e-07 | 0 |
| `first_single_component_s` | 0.00096 | 0.00128 | 0.00096 | 0.00192 |
| `max_neck_radius_m` | 0.00234095 | 0.002138 | 0.00201764 | 0.00292757 |
| `wall_time_s` | 27.828 | 15.047 | 24.11 | 6.5 |
| `ms_per_outer_frame` | 222.624 | 120.376 | 192.88 | 52 |
| `peak_vram_mib` | 204.18 | 196.624 | 135.922 | 48.4519 |
| `peak_ram_mib` | 150.875 | 149.402 | 146.59 | 143.188 |
| `accepted_segments` | 125 | 125 | 126 | 125 |
| `outer_frames` | 125 | 125 | 125 | 125 |
| `bisection_rejections` | 0 | 0 | 1 | 0 |
| `max_true_linear_residual` | 9.99988e-05 | 9.99657e-05 | 9.99854e-05 | 9.99581e-05 |
