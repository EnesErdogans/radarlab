"""3-D geometry (docs/design/3d.md §1–2.3): frames, trajectories, attitude."""
from .frames import (rot_x, rot_y, rot_z, rot_zxy, euler_from_matrix, omega_world, wrap_angle, MountPose,
                     radar_observables, rodrigues, segment_frame)
from .trajectory import Trajectory, trajectory_from_spec
from .attitude import Attitude, attitude_from_spec, G

__all__ = ["rot_x", "rot_y", "rot_z", "rot_zxy", "euler_from_matrix", "omega_world", "wrap_angle", "MountPose",
           "radar_observables", "rodrigues", "segment_frame", "Trajectory", "trajectory_from_spec", "Attitude",
           "attitude_from_spec", "G"]
