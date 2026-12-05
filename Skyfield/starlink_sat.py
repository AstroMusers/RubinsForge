# Imports
from lumos.geometry import Surface
from lumos.brdf.library import BINOMIAL, PHONG
import numpy as np
from starlink_models import build_starlink_v15_surfaces

# This code implements two satellite models
# The first model is for a Starlink v1.5 satellite with
# laboratory measured BRDFs.
# The second model is for a Starlink v1.5 satellite with
# BRDFs inferred from on-orbit brightness observations.

# Constants
chassis_area = 3.65 # m^2
solar_array_area = 22 # m^2

(chassis_normal, solar_array_normal, B, C, lab_chassis_brdf, lab_solar_array_brdf,
 SURFACES_LAB_BRDFS, SURFACES_INFER_BRDFS) = build_starlink_v15_surfaces(chassis_area, solar_array_area)