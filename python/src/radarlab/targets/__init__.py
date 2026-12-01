"""3-D 6-DoF targets (docs/design/3d.md §2): TargetSpec → body-frame primitives → world → samples."""
from .assemble import Box, Part, Target3D, TargetSamples, WorldPrim
from .bird import BirdTarget3D
from .cyclist import CyclistTarget3D
from .drone import DroneTarget3D
from .pedestrian import PedestrianTarget3D
from .simple import CarTarget3D, CornerTarget3D, CustomTarget3D, PointTarget3D, SphereTarget3D
from .spec import from_spec, resolve_spec

CLASSES = {"point": PointTarget3D, "sphere": SphereTarget3D, "corner": CornerTarget3D, "custom": CustomTarget3D,
           "car": CarTarget3D, "drone": DroneTarget3D, "bird": BirdTarget3D, "pedestrian": PedestrianTarget3D,
           "cyclist": CyclistTarget3D}

__all__ = ["from_spec", "resolve_spec", "CLASSES", "Target3D", "TargetSamples", "Part", "Box", "WorldPrim",
           "PointTarget3D", "SphereTarget3D", "CornerTarget3D", "CustomTarget3D", "CarTarget3D", "DroneTarget3D",
           "BirdTarget3D", "PedestrianTarget3D", "CyclistTarget3D"]
