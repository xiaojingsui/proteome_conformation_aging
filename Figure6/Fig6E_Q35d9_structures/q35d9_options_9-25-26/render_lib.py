"""Headless PyMOL (open-source) renderer that reproduces the ChimeraX camera used in
fig2_structures_3comparisons.py, so preview renders match the Fig 2 / Fig 6 orientation.

ChimeraX `view matrix camera a..l` is a 3x4 camera->scene transform (row-major):
    p_scene = R @ p_cam + t    ->   p_cam = R.T @ (p_scene - t)
We move the coordinates into the camera frame and render with an identity PyMOL view,
which looks down -z with +x right and +y up, exactly like the ChimeraX camera.
"""
import numpy as np
from pymol import cmd


def cx_camera(mat12):
    m = np.array(mat12, float).reshape(3, 4)
    return m[:, :3], m[:, 3]


def to_camera_frame(obj, mat12):
    R, t = cx_camera(mat12)
    xyz = cmd.get_coords(obj, state=1)
    cmd.load_coords((xyz - t) @ R, obj, state=1)


def project(xyz, mat12):
    """scene xyz (n,3) -> camera-frame xyz (n,3)"""
    R, t = cx_camera(mat12)
    return (np.asarray(xyz, float) - t) @ R


def style(ortho=True, outline=True):
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1 if ortho else 0)
    cmd.set("ambient", 0.55)
    cmd.set("direct", 0.45)
    cmd.set("reflect", 0.25)
    cmd.set("specular", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("light_count", 2)
    cmd.set("surface_quality", 1)
    cmd.set("sphere_quality", 1)
    cmd.set("antialias", 2)
    cmd.set("depth_cue", 0)
    cmd.set("fog", 0)
    if outline:
        cmd.set("ray_trace_mode", 1)
        cmd.set("ray_trace_color", "grey30")
        cmd.set("ray_trace_gain", 0.08)
    else:
        cmd.set("ray_trace_mode", 0)


def frame_view(sele="all", buffer=2.0):
    """identity rotation, centred on sele, orthoscopic; zoom keeps the rotation"""
    cmd.set_view((1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, -300, 0, 0, 0, 200, 400, 1))
    cmd.zoom(sele, buffer=buffer, complete=1)


def view_to_pixels(xyz_cam, width, height):
    """map camera-frame xyz to pixel coordinates of the current orthoscopic view"""
    v = cmd.get_view()
    origin = np.array(v[12:15])
    # rotation is identity, so model == camera axes; field width from fov + distance
    dist = -v[11]
    fov = cmd.get("field_of_view", quiet=1)
    fov = float(fov)
    half_h = dist * np.tan(np.radians(fov / 2.0))
    aspect = width / height
    half_w = half_h * aspect
    x = (np.asarray(xyz_cam)[:, 0] - origin[0]) / half_w
    y = (np.asarray(xyz_cam)[:, 1] - origin[1]) / half_h
    px = (x + 1) / 2 * width
    py = (1 - y) / 2 * height
    return np.c_[px, py]
