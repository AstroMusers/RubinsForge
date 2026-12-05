"""Shared construction of the historical Starlink v1.5 surface models."""

import numpy as np
from lumos.geometry import Surface
from lumos.brdf.library import BINOMIAL, PHONG


def build_starlink_v15_surfaces(chassis_area, solar_array_area):
    """Build independent laboratory and inferred surfaces using the supplied areas."""
    chassis_normal = np.array([0, 0, -1])
    solar_array_normal = np.array([0, 1, 0])
    chassis_b = np.array([[3.34, -98.085]])
    chassis_c = np.array([[-999.999, 867.538, 1000., 1000., -731.248, 618.552, -294.054, 269.248, -144.853, 75.196]])
    lab_chassis_brdf = BINOMIAL(chassis_b, chassis_c, d=3.0, l1=-5)
    solar_b = np.array([[0.534, -20.409]])
    solar_c = np.array([[-527.765, 1000., -676.579, 430.596, -175.806, 57.879]])
    lab_solar_array_brdf = BINOMIAL(solar_b, solar_c, d=3.0, l1=-3)
    laboratory = [Surface(chassis_area, chassis_normal, lab_chassis_brdf),
                  Surface(solar_array_area, solar_array_normal, lab_solar_array_brdf)]
    inferred = [Surface(1.0, chassis_normal, PHONG(0.34, 0.40, 8.9)),
                Surface(1.0, solar_array_normal, PHONG(0.15, 0.25, 0.26))]
    return (chassis_normal, solar_array_normal, solar_b, solar_c,
            lab_chassis_brdf, lab_solar_array_brdf, laboratory, inferred)