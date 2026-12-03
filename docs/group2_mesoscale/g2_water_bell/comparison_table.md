# g2_water_bell · base

[Side-by-side video](comparison_side_by_side.mp4) · [Keyframes](comparison_keyframes.png) · [Curves](comparison_curves.png) · [Full-precision CSV](comparison_table.csv)

| Metric | standard_bell · sphipc_cuda | low_gamma · sphipc_cuda | high_gamma_closed · sphipc_cuda | no_surface_tension · sphipc_cuda | speed_sweep · sphipc_cuda |
|---|---|---|---|---|---|
| `status` | completed | completed | completed | completed | completed |
| `completed_ratio` | 1 | 1 | 1 | 1 | 1 |
| `final_time_s` | 0.02688 | 0.02688 | 0.02688 | 0.02688 | 0.02688 |
| `target_time_s` | 0.02688 | 0.02688 | 0.02688 | 0.02688 | 0.02688 |
| `active_liquid_mass_drift_rel` | N/A | N/A | N/A | N/A | N/A |
| `max_speed_m_s` | 1.68032 | 1.76998 | 1.91922 | 1.8035 | 2.13061 |
| `geometry_audit_passed` | True | True | True | True | True |
| `audit_method` | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay | native independent accepted-segment replay |
| `fluid_solid_ccd_hits` | 0 | 0 | 0 | 0 | 0 |
| `solid_solid_ccd_hits` | 0 | 0 | 0 | 0 | 0 |
| `tet_inversion_failures` | N/A | N/A | N/A | N/A | N/A |
| `min_endpoint_det_F` | N/A | N/A | N/A | N/A | N/A |
| `min_segment_det_F` | N/A | N/A | N/A | N/A | N/A |
| `spawn_clearance_failures` | 0 | 0 | 0 | 0 | 0 |
| `spawned_particles` | 8528 | 8656 | 8274 | 8720 | 10299 |
| `despawned_particles` | 0 | 0 | 0 | 22 | 0 |
| `max_active_particles` | 8528 | 8656 | 8274 | 8700 | 10299 |
| `upper_aabb_exits` | 0 | 0 | 0 | 0 | 0 |
| `initial_kg` | 0 | 0 | 0 | 0 | 0 |
| `spawned_kg` | 0.000323493 | 0.000328349 | 0.000313858 | 0.000330776 | 0.000390673 |
| `despawned_kg` | 0 | 0 | 0 | 8.34527e-07 | 0 |
| `final_kg` | 0.000323493 | 0.000328349 | 0.000313858 | 0.000329942 | 0.000390673 |
| `mass_balance_error_kg` | 8.78204e-18 | 1.0842e-17 | 4.60786e-18 | 1.19262e-17 | 3.82181e-17 |
| `mass_budget_passed` | True | True | True | True | True |
| `final_bell_radius_m` | 0.00663139 | 0.0070949 | 0.00537895 | 0.011932 | 0.00803979 |
| `final_lower_ring_radius_m` | 0.00581938 | 0.00604998 | 0.00411518 | 0.00911576 | 0.00633586 |
| `final_lower_ring_y_m` | -0.0085488 | -0.0105682 | -0.00620654 | -0.00957853 | -0.0135667 |
| `final_closure_fraction` | 0 | 0.00695098 | 0.0544615 | 0 | 0.0442231 |
| `final_ring_azimuthal_fraction` | 0.916667 | 0.958333 | 0.958333 | 0.75 | 0.791667 |
| `final_ring_radial_rms_m` | 0.000264165 | 0.000466434 | 0.000542943 | 0.000328271 | 0.000528918 |
| `final_connected_sheet_fraction` | 1 | 0.999812 | 1 | 0.676649 | 1 |
| `final_widest_ring_radius_m` | 0.00581938 | 0.00609232 | 0.00435221 | 0.00911576 | 0.00662901 |
| `final_widest_ring_volume_thickness_m` | 0.000824391 | 0.00158376 | 0.001639 | 0.000112352 | 0.00193801 |
| `final_particles_behind_nozzle_cap` | 0 | 0 | 0 | 0 | 0 |
| `max_bell_radius_m` | 0.00663139 | 0.0070949 | 0.00543833 | 0.012567 | 0.00803979 |
| `max_particles_behind_nozzle_cap` | 0 | 0 | 0 | 0 | 0 |
| `wall_time_s` | 659.359 | 535.078 | 864.172 | 130.297 | 605.844 |
| `ms_per_outer_frame` | 4120.99 | 3344.24 | 5401.08 | 814.356 | 3786.53 |
| `peak_vram_mib` | 1174.79 | 1140.88 | 1267.62 | 336.611 | 1262.74 |
| `peak_ram_mib` | 450.523 | 451.977 | 453.059 | 312.113 | 451.348 |
| `accepted_segments` | 161 | 164 | 160 | 163 | 161 |
| `outer_frames` | 160 | 160 | 160 | 160 | 160 |
| `bisection_rejections` | 1 | 4 | 0 | 3 | 1 |
| `max_true_linear_residual` | 9.99927e-05 | 9.99956e-05 | 9.99959e-05 | 9.99693e-05 | 9.99912e-05 |
