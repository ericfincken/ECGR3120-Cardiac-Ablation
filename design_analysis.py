"""Reproduce the grid sensitivity and coil costs used in the design decision."""

import json
from dataclasses import replace

import numpy as np

from emlab import conduction, magnetostatics, steering, thermal
from emlab.geometry import AblationSettings, Catheter, CoilPair, seating_depth


def analyze_design():
    catheter = Catheter()
    baseline = CoilPair()
    center_field = float(magnetostatics.on_axis_pair_bz(0.0, baseline))
    designs = []
    for field in (0.040, 0.080, 0.160):
        coil = replace(baseline, current=baseline.current * field / center_field)
        rows = []
        for command in (15, 30, 45, 60, 75):
            commanded = np.radians(command)
            reached = steering.equilibrium_tilt(commanded, field, catheter)
            error = commanded - reached
            depth = float(seating_depth(error))
            settings = AblationSettings(depth=depth, cells_per_tip_radius=12)
            coarse = conduction.solve(settings)
            fine = conduction.solve(replace(settings, cells_per_tip_radius=24))
            rows.append({
                "command_deg": command,
                "achieved_deg": float(np.degrees(reached)),
                "depth_mm": depth * 1e3,
                "impedance_ohm": float(coarse["impedance"]),
                "tissue_percent": float(coarse["fraction_myocardium"]) * 100,
                "volume_12_mm3": float(coarse["lesion_volume"]) * 1e9,
                "volume_24_mm3": float(fine["lesion_volume"]) * 1e9,
            })
        designs.append({
            "field_mT": field * 1e3,
            "current_A": coil.current,
            "power_kW_per_coil": thermal.coil_dissipation(coil) / 1e3,
            "axial_force_N": thermal.force_between_coils(coil, n_seg=480),
            "current_density_A_mm2": thermal.current_density(coil) / 1e6,
            "rows": rows,
        })
    return designs


if __name__ == "__main__":
    print(json.dumps(analyze_design(), indent=2))
