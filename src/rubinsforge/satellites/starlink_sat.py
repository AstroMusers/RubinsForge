from .starlink_models import build_starlink_v15_surfaces

# Starlink v1.5 model parameters
chassis_area = 3.64       # m²
solar_array_area = 22.68  # m²

(
    chassis_normal,
    solar_array_normal,
    B,
    C,
    lab_chassis_brdf,
    lab_solar_array_brdf,
    SURFACES_LAB_BRDFS,
    SURFACES_INFER_BRDFS,
) = build_starlink_v15_surfaces(
    chassis_area,
    solar_array_area,
)