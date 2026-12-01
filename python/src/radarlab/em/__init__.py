"""Electromagnetics: materials, Fresnel/layered reflection, scattering primitives and
polarization (docs/design/3d.md §2.4, §2.5, §3)."""
from .fresnel import csqrt, kz, interface, layered_gamma, normalize_gamma
from .materials import Material, MaterialWarning, get_material, material_ids, EPS0
from .polarization import project, material_factor_single, material_factor_wire, \
    material_factor_dihedral, material_factor_trihedral
from .primitives import PrimitiveResult, evaluate_primitive, PRIMITIVE_KINDS

__all__ = ["csqrt", "kz", "interface", "layered_gamma", "normalize_gamma", "Material", "MaterialWarning",
           "get_material", "material_ids", "EPS0", "project", "material_factor_single",
           "material_factor_wire", "material_factor_dihedral", "material_factor_trihedral",
           "PrimitiveResult", "evaluate_primitive", "PRIMITIVE_KINDS"]
