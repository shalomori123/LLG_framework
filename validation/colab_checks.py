"""
Post-processing checks for two book results (no GPU needed for this script).

    python validation/colab_checks.py openclose <dir>   # full_width Co_Pt open + close bundles
    python validation/colab_checks.py rt <dir>          # rt Co_Pt close bundle

openclose: open-closed Δ(m_y/M), Δ(m_z/M) with the formula of the lab's
           reference analysis (mean over the last two optical cycles of
           M / initial Mx, then over the magnetic cells).
rt:        R, T into the stack (Table 9.1 definition), T through the stack and
           the absorbed fraction A = 1 - R - T_through.
"""
import json
import sys
from pathlib import Path

import numpy as np

SPEED_OF_LIGHT = 1 / (8.854e-12 * 4 * np.pi * 1e-7) ** 0.5
IMPEDANCE = (4 * np.pi * 1e-7 / 8.854e-12) ** 0.5


def load_bundle(path: Path) -> dict:
    with (path / "manifest.json").open() as fh:
        manifest = json.load(fh)
    data = dict(manifest["metadata"])
    for key, file_name in manifest["arrays"].items():
        data[key] = np.load(path / file_name, mmap_mode="r")
    return data


def magnetization_ratios(bundle: dict) -> tuple[float, float]:
    ms = bundle["ms in locations"]
    z = bundle["matitral location"]
    n_mag = int(z[1] - z[0])
    frames_per_cycle = int((bundle["mean wave lenght"] / SPEED_OF_LIGHT)
                           / (bundle["dt"] * bundle["time intervals"]))
    window = np.asarray(ms[-2 * frames_per_cycle:, :n_mag, :], dtype=np.float64)
    mx0 = np.asarray(ms[0, :n_mag, 0], dtype=np.float64)
    return tuple(float(np.mean(np.mean(window[:, :, k] / mx0, axis=0))) for k in (1, 2))


def open_close(bundle_dir: Path, material: str = "Co_Pt"):
    vals = {s: magnetization_ratios(load_bundle(bundle_dir / f"{material}_{s}.simdata"))
            for s in ("open", "close")}
    (my_o, mz_o), (my_c, mz_c) = vals["open"], vals["close"]
    print(f"m_z/M (close)        : {mz_c * 1e5:9.4f} x 1e-5   (CPU float64: -0.0232)")
    print(f"open-closed d(m_y/M) : {(my_o - my_c) * 1e9:9.4f} x 1e-9   "
          f"(CPU float64: -1.586, earlier GPU fp64 sweep: -3.172)")
    print(f"open-closed d(m_z/M) : {(mz_o - mz_c) * 1e9:9.4f} x 1e-9   "
          f"(CPU float64: -0.0394, earlier GPU fp64 sweep: -0.0790)")


def reflection_transmission(bundle_dir: Path, material: str = "Co_Pt"):
    b = load_bundle(bundle_dir / f"{material}_close.simdata")
    locs = [int(x) for x in b["locations"]]
    z = [int(x) for x in b["matitral location"]]
    data_dt = b["dt"] * int(b["time intervals"])
    sigma_pulse = (0.5 / np.log(2)) ** 0.5 * b["pulse width (FWHM)"]
    t1 = int(int(b["safety_start"]) * sigma_pulse / data_dt + 2 * z[0] / int(b["time intervals"]))

    E = IMPEDANCE * np.real(np.asarray(b["E in locations"], dtype=np.complex128))
    H = np.real(np.asarray(b["H in locations"], dtype=np.complex128))
    Sz = E[:, :, 0] * H[:, :, 1] - E[:, :, 1] * H[:, :, 0]

    def energy(probe, frames=slice(None)):
        return float(np.sum(Sz[frames, probe])) * data_dt

    send = energy(0, slice(None, t1))
    R = abs(energy(0, slice(t1, None)) / send)
    T_in = abs(energy(locs.index(z[0])) / send)
    T_interface = abs(energy(locs.index(z[1])) / send)
    T_out = abs(energy(locs.index(z[-1])) / send)
    print(f"probes (cells)            : {locs}, layers {z}")
    print(f"R                          : {R:.5f}   (Table 9.1: 0.91267)")
    print(f"T into the stack           : {T_in:.5f}   (Table 9.1: 0.08717)")
    print(f"R + T into the stack       : {R + T_in:.5f}")
    print(f"flux at magnetic/cap edge  : {T_interface:.5f}")
    print(f"T through the stack        : {T_out:.5f}")
    print(f"absorbed A = 1 - R - T_out : {1 - R - T_out:.5f}")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("openclose", "rt"):
        sys.exit(__doc__)
    (open_close if sys.argv[1] == "openclose" else reflection_transmission)(Path(sys.argv[2]))
