# 10. Discussion

The coupled Maxwell-LLG problem suits the GPU well, but where the speedup comes
from depends on the grid size. On the small subwavelength grid one simulation
uses a single block, and the step time is mostly launch overhead. The gain
comes from replacing many per-step array operations with two kernels, and
batching independent cases along `blockIdx.y` uses the rest of the GPU. On the
large propagation grid one case runs from the L2 cache, and a batch of cases
reaches the memory-bandwidth limit. The main design decisions followed
from these two regimes (Section 8.4):

- one thread per cell, with independent cases as a second grid dimension to
  fill the GPU when one case cannot;
- two kernels per step, the minimum that the dependence of E on H across blocks
  allows, with the LLG step fused into the magnetic kernel;
- in-place updates in a monolithic SoA layout, with neighbour values taken
  from registers, shared memory or global memory in that order;
- the source and boundary inside the kernels to cut launches, made safe on
  any number of blocks by the owner-thread rule, so one kernel serves both
  grids;
- output streamed to disk in fixed chunks, so memory use does not grow with
  run length.

Precision was one more parameter of this kind. The same regimes explain the
measured trade-off (Section 9.5): float64 costs 7% on the host-bound small
grid and doubles the GPU time on the large one, while only the smallest
open-closed differences need it. Batching follows the same logic, with one
exception found in the measurements: it divides the cost per case by six on the
small grid, but on the large grid it pushes the state out of the L2 cache and
makes each case 1.3× slower (Table 9.5).

Developing two GPU implementations in parallel also helped verification.
Diffing them on identical inputs revealed eight discrepancies
(Section 8.10) that neither implementation exposed on its own. Some of them,
such as a sign error in the field update or a coupling switch that was always
on, change the physics without making the program fail.

Some discrepancies remain. The
reflection/transmission validation reproduces the lab's reference values to
their full reported precision, but the light-induced magnetization table
does not: m_z/M agrees to 93%, and the reference open-closed differences lie
a factor of ≈√2 below the full-back-action GPU values and ≈√2 above the
CPU values, which apply half of it. The post-processing script of the previous
method was not preserved, so our reconstruction of it (averaging windows and
normalization) is a plausible source of the residual gap, alongside minor
configuration drift since those results were produced. Also, the
open-closed energy-difference labels (ΔR vs ΔT) appear swapped relative to
the reference convention: the magnitudes match at ~3×10⁻⁹ but the
attribution awaits a convention check. The same kind of comparison also
exposed a difference in the CPU method itself: the float64 GPU runs (Table
9.2, Figure 9.5) give open-closed differences exactly twice the float64 CPU values,
although the absolute m_z/M agrees. The CPU loop swaps its two H buffers
after every step but refreshes only H_x and H_y from the previous step, so
each buffer's H_z collects the coupling increment of every other step, and
the CPU applies only half of the back-action $H_z = -\Delta M_z$ that
Faraday's law requires in one dimension ($B_z$ constant). The GPU kernels,
which update H in place, apply it in full, so the float64 CPU open-closed
values understate the effect by a factor of 2.
Finally, the full-length CPU validation of the
large-grid preset was truncated (30,000 steps) for practicality; the full
CPU run of Table 9.4 was a timing run, so the element-wise large-grid CPU-GPU
equivalence is verified on the truncated window only.

Possible improvements are:

- *Small-grid launch overhead.* CUDA Graphs (recording many steps and
  replaying them with one launch) or a persistent kernel that loops over time
  steps inside one block would remove most   of the remaining launch cost. This removes the 9 µs of launches from the
  23 µs step (Table 9.6), a gain of about 1.6× with the output path
  unchanged; moving the frame capture to the device as well would approach
  the pure GPU time of 5.0 µs, about 4.6×.
- *Validation tables.* Running the remaining material combinations, now a
  single batched run, would complete them.
- *Faraday rotation.* A preset with M along the propagation direction and
  linearly polarized light (`ms0_vectors` and `phase_diff` in
  `sim_config.py`) would measure the rotation angle directly.
- *Higher dimensions.* The per-cell structure extends to 2-D and 3-D
  geometries, where the GPU's advantage grows with the cell count.

---

# 11. Conclusions

We built and validated a GPU-accelerated framework for the mutually coupled
Maxwell-LLG equations, packaged as four files: one CUDA kernel source for
both precisions, any grid size and batched cases; a host loop with bounded
memory use; a configuration file; and a command-line runner. The implementation
reproduces the lab's previous reflection/transmission results to five decimal
places, conserves the magnetization magnitude to the machine floor over twenty
million integration steps, and resolves magneto-optical signatures at 10⁻⁹ of
the driving field directly on the GPU, at speedups over the lab's previous
CPU method of 16× for one small case, 100× for twelve batched cases and 510×
for one reflection/transmission case. We started from a code that needed a
day per full run, could not finish within the memory of a single computer,
and mixed its configuration with the algorithm. We leave a framework that is
not only far faster but also organized and simple to use: one command runs
any preset, set of materials and precision, all parameters live in one
configuration file, and memory use no longer grows with the length of the
run. The main conclusion from the
development is that the design had to follow where the run time is spent: where the parallelism is placed, how the step
is split into kernels, how memory is laid out and how data leaves the GPU
decided the performance, and each decision held up only after it was measured
and cross-checked against an independent implementation.

---

# 4. List of Abbreviations and Symbols

**Abbreviations**

| Abbrev. | Meaning |
|---|---|
| ABC | Absorbing Boundary Condition (Sullivan's one-dimensional form) |
| NVRTC | NVIDIA runtime compiler (kernels compiled for the installed GPU) |
| SM | Streaming Multiprocessor (GPU core cluster that runs blocks) |
| CPU / GPU | Central / Graphics Processing Unit |
| CUDA | NVIDIA's GPU programming platform |
| FDTD | Finite-Difference Time-Domain |
| fp32 / fp64 | 32-/64-bit IEEE floating point |
| FWHM | Full Width at Half Maximum |
| LLG | Landau-Lifshitz-Gilbert (equation) |
| MO | Magneto-Optical |
| R / T | Reflection / transmission-into-the-stack energy ratio |
| RK4 | 4th-order Runge-Kutta |
| SoA | Structure of Arrays (memory layout) |

**Symbols**

| Symbol | Meaning | Units |
|---|---|---|
| E, H | Electric / magnetic field | V/m, A/m |
| M, Ms | Magnetization, saturation magnetization | A/m |
| α | Gilbert damping factor | - |
| γ | Gyromagnetic ratio | rad·s⁻¹·T⁻¹ |
| λ | Wavelength (784 nm) | m |
| σ | Electrical conductivity | S/m |
| ε_r | Relative permittivity | - |
| Δz, Δt | Spatial / temporal step | m, s |
| σ± | Circular polarization states (helicities) | - |
| θ_F | Faraday rotation angle | rad |
| c₀, ε₀, μ₀ | Speed of light, permittivity and permeability of vacuum | m/s, F/m, H/m |
| S_z | Poynting flux along z | W/m² |
| ca, cb | Per-cell coefficients of the E update | - |
| N, C | Grid cells per case, cases per launch | - |

---

# 13. References

1. B. Assouline and A. Capua, "Helicity-dependent optical control of the
   magnetization state emerging from the Landau-Lifshitz-Gilbert equation,"
   *Phys. Rev. Research*, vol. 6, no. 1, Art. no. 013012, Jan. 2024,
   doi: 10.1103/PhysRevResearch.6.013012.
2. B. Assouline and A. Capua, "Faraday effects emerging from the optical
   magnetic field," *Sci. Rep.*, vol. 15, Art. no. 39566, Nov. 2025,
   doi: 10.1038/s41598-025-24492-9.
3. D. M. Sullivan, *Electromagnetic Simulation Using the FDTD Method*.
   New York, NY, USA: IEEE Press, 2000.
4. L. D. Landau and E. M. Lifshitz, "On the theory of the dispersion of
   magnetic permeability in ferromagnetic bodies," *Phys. Z. Sowjetunion*,
   vol. 8, pp. 153-169, 1935.
5. T. L. Gilbert, "A phenomenological theory of damping in ferromagnetic
   materials," *IEEE Trans. Magn.*, vol. 40, no. 6, pp. 3443-3449, Nov. 2004,
   doi: 10.1109/TMAG.2004.836740.
6. G.-M. Choi, A. Schleife, and D. G. Cahill, "Optical-helicity-driven
   magnetization dynamics in metallic ferromagnets," *Nat. Commun.*, vol. 8,
   Art. no. 15085, Apr. 2017, doi: 10.1038/ncomms15085.
7. NVIDIA Corp., *CUDA C++ Programming Guide*, Release 13.4, Oct. 2026.
   [Online]. Available:
   https://docs.nvidia.com/cuda/pdf/CUDA_C_Programming_Guide.pdf
8. R. Okuta, Y. Unno, D. Nishino, S. Hido, and C. Loomis, "CuPy: A
   NumPy-compatible library for NVIDIA GPU calculations," in *Proc. Workshop
   on Machine Learning Systems (LearningSys), 31st Conf. Neural Information
   Processing Systems (NIPS)*, Long Beach, CA, USA, 2017.
9. NVIDIA Corp., *Nsight Systems User Guide*, 2026. [Online]. Available:
   https://docs.nvidia.com/nsight-systems/UserGuide/index.html

---

# 14. Appendices

**A. Simulation configurations.** All inputs live in `gpu_tools/sim_config.py`.
Both presets share λ = 784 nm, a peak optical field of 2.4×10⁵ A/m, circular
polarization (a phase difference of π/2 between the x and y components), a
nominal 10 nm magnetic layer and a 2 nm conductive cap. The time step is
always Δt = Δz/(2c₀). The number of cells
per layer is the floating-point floor division thickness // Δz, which rounds
10 nm / 0.25 nm and 10 nm / 1 nm down to 39 and 9 cells, so the simulated
magnetic layer is 9.75 nm (`full_width`) and 9 nm (`rt`). The lab's CPU
method computes the layers the same way, so the comparison with its
reference values is like for like.

| Quantity | `full_width` | `rt` |
|---|---|---|
| Purpose | In-material magnetization dynamics | Reflection / transmission |
| Cell size Δz | 0.25 nm | 1 nm |
| Pulse FWHM | 1.1 ps | 0.22 ps |
| Grid cells | 78 | 240,889 |
| Magnetic + conductive cells | 39 + 8 (9.75 + 2 nm) | 9 + 2 (9 + 2 nm) |
| Time steps (full run) | 20,173,021 | 2,046,297 |
| Simulated time | 8.4 ps | 3.4 ps |
| Full-grid snapshots | 20 (between 50% and 80% of the run) | 300 |

*Materials.* All metals have ε_r = 1; they differ in conductivity, and the
Gilbert damping is set per magnetic/cap pair:

| Magnetic layer | σ [S/m] | Cap | σ [S/m] |
|---|---|---|---|
| Co | 1.7×10⁷ | Au | 1.0×10⁶ |
| Fe | 1.0×10⁷ | Pt | 7.0×10⁶ |
| Ni | 1.4×10⁷ | | |

| Pair | Co/Au | Co/Pt | Fe/Au | Fe/Pt | Ni/Au | Ni/Pt |
|---|---|---|---|---|---|---|
| α | 0.02 | 0.025 | 0.02 | 0.025 | 0.05 | 0.06 |

*LLG constants and initial magnetization.* γ = g·e/(2m_e) = 1.76×10¹¹
rad·s⁻¹·T⁻¹ with g = 2, and μ₀ = 4π×10⁻⁷ H/m. As in the lab's method, the
initial magnetization is given per layer and divided evenly among the layer's
cells: ms0 = 3×10⁵ A/m × (1, 0, 0) for the magnetic layer, so each magnetic
cell starts along x with 3×10⁵/39 ≈ 7.7×10³ A/m (`full_width`) or
3×10⁵/9 ≈ 3.3×10⁴ A/m (`rt`), and 3×10⁵ A/m × (0, 0, −10⁻⁴) (−10⁻⁵ for
`rt`) for the cap, a small seed along −z. The light propagates along z, so M
starts in the film plane, perpendicular to the propagation direction.

**B. Output bundle format.** Each run writes `<material>_<state>.simdata/`
containing `manifest.json` and one `.npy` file per array (`array_00.npy`,
`array_01.npy`, …): field time series at the probes, full-grid E and H
snapshots, and the magnetization of every magnetic cell. The manifest maps
each array name to its file and stores the scalar run metadata (preset
parameters, material, precision). `load_simulation_data(bundle)` in
`simulation_gpu.py` returns all of it as one dictionary, with the arrays
opened as memory maps. `manifest.json` is written last, so a bundle without it
is an interrupted run.

**C. Reproduction guide.** Bundles are
produced first by `python gpu_tools/sim_run.py --preset <full_width|rt>
--state both`.

| Item | Script | Command / notes |
|---|---|---|
| Figures 9.1, 9.2 | `analysis/advisor_view_compare.py` | `<GPU Co_Pt_close.simdata> <orig_data/Co_Pt_close.npy> --label-reference "lab previous method (CPU)"` |
| Figure 9.3 | `analysis/make_video.py` | `rt` Co/Pt bundle; frames 60, 112 and 187 of the H_x video |
| Table 9.1 | `comparison/compute_table3_RT.py` | `rt` bundles, Co/Pt and Ni/Pt |
| Table 9.2 | `comparison/compute_table2_mz_my.py` | `full_width` open and closed bundles |
| Section 9.4 | `analysis/check_M_norm.py` | final frame of the closed bundle |
| Figures 9.4, 9.5 | `analysis/run_ms_sweep.py`, `analysis/compare_open_close_sweep.py` | about 20 min per Ms scale |
| Table 9.3 | `benchmarks/profile_modes.py`; `comparison/*` | each observable from float32 and float64 bundles; times from `report.md` |
| Tables 9.4, 9.5, Figure 9.6 | `benchmarks/profile_modes.py` | `--full --precisions fp64 --batches 1 12` ; output in `report.md` |
| Table 9.6 | `benchmarks/profile_modes.py` | `--precisions fp32 fp64 --batches 1 12 --nsys` ; output in `report.md` and `nsys/*.csv` |

**D. Repository guide.** `LLG_framework` contains `gpu_tools/` (the four files
of Section 8.9), `benchmarks/` (`profile_modes.py`, `bench_common.py`) and a
README with installation (Python 3, NumPy, CuPy for the installed CUDA
version) and a quick start:
`python gpu_tools/sim_run.py --preset full_width --materials Co_Pt --state both --precision fp64`.

**E. Supplementary material.** Not printable, available with the project code:
wave-propagation and magnetization videos (`analysis/make_video.py`,
`analysis/make_M_video.py`), the open-closed field-difference video
(`analysis/make_open_close_diff_video.py`), one-page overviews of every
final run (`analysis/advisor_view.py`) and the full mode-profile tables of
all presets, precisions and batch sizes (`report.md` of
`benchmarks/profile_modes.py`).

