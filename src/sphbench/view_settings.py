"""Portable visualization fields shared by bundle validation and the renderer."""
import numpy as np


VIEWS = ("xy", "xz", "yz", "iso", "slice_xy")
MODES = ("group", "density", "speed", "owner")


def validate_visualization(vis):
    bounds = np.asarray(vis["bounds_m"], float)
    views = vis["views"]
    modes = vis.get("view_colors", {})
    positive = [vis.get("preview_fps", 24), vis.get("playback_s", 5), vis.get("slice_half_width_dx", 1)]
    if (bounds.shape != (2,3) or not np.isfinite(bounds).all() or not (bounds[1] > bounds[0]).all()
            or not views or len(set(views)) != len(views) or not set(views) <= set(VIEWS)
            or not np.isfinite(positive).all() or min(positive) <= 0):
        raise ValueError("Invalid fixed camera, views, slice width or playback clock")
    if (vis.get("color_by", "group") not in MODES or not isinstance(modes, dict)
            or not set(modes) <= set(views) or not set(modes.values()) <= set(MODES)):
        raise ValueError("Invalid particle color mode or view override")
    for key in ("density_ratio_range", "speed_range_m_s"):
        if key in vis:
            values = np.asarray(vis[key], float)
            if values.shape != (2,) or not np.isfinite(values).all() or values[1] <= values[0]:
                raise ValueError(f"Expected an increasing two-value {key}")
    if not np.isfinite(vis.get("slice_z_m", 0.)):
        raise ValueError("Invalid slice plane")
    comparison = vis.get("comparison_views", views[:1])
    if not comparison or len(set(comparison)) != len(comparison) or not set(comparison) <= set(views):
        raise ValueError("Comparison views must be distinct registered scene views")
    if not isinstance(vis.get("fit_active", True), bool):
        raise ValueError("fit_active must be a boolean")
    opacity = vis.get("material_opacity", {})
    if not isinstance(opacity, dict) or any(not 0 <= v <= 1 for v in opacity.values()):
        raise ValueError("Material opacities must be between zero and one")
    if any(not (isinstance(v.get("field"), str) and np.isfinite(v.get("scale",1))) for v in vis.get("overlay", [])):
        raise ValueError("Invalid metric overlay")
