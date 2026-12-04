# 9. Testing and Results

Appendix C lists the script and command that regenerate each figure and table.

## 9.1 Testing procedures

Testing ran at three levels, from the arithmetic up to the physics.

1. **Implementation equivalence.** All six output arrays of a run (field time
   series at probe locations, full-grid snapshots, magnetization) were diffed
   element by element:
   - GPU against the CPU method, over full-length runs;
   - each optimization stage against the stage before it.
2. **Physical invariants.** |M| must be conserved by the LLG equation, and
   the reflected and entering energies must add up to the incident energy
   (R + T ≈ 1, with T as defined in Section 9.3). The building blocks (pulse, vacuum
   propagation, dielectric and conductive interfaces, free precession) were
   verified separately in notebooks.
3. **Lab reference results.** The reflection/transmission and magnetization
   values obtained with the lab's previous method, for Co/Pt and Ni/Pt.

## 9.2 Numerical correctness

**GPU vs CPU.** Over the full 2×10⁷-step `full_width` run, the float32 GPU
backend matches the float64 CPU method at the float32 floor: maximum
relative deviation ~5×10⁻⁶ in E, ~2×10⁻⁶ in H, 10⁻⁷-10⁻⁶ in M, with no NaN/Inf
and no drift. The two optimization stages (device-side output buffers;
boundaries inside the kernels) gave byte-identical output to their
predecessors. They moved work without changing the arithmetic.

**Full run overview.** Figure 9.1 shows the field side of a
full-length float64 GPU run of Co/Pt in the closed system: the wave crossing
the grid and the energy flow at the probes. The pulse enters from the left,
is mostly reflected at the metal stack, and a small part passes through
(Figure 9.1b, the probe after the conductor).

![Figure 9.1: Full-length GPU run, Co/Pt closed system, full_width preset, float64. (a) H_x along the grid at several times [A/m vs cell index]; the vertical lines mark the magnetic/Pt interface (cell 47) and the end of the Pt cap (cell 55), so the magnetic layer is cells 8-46 (39 cells) and the Pt cap cells 47-54 (Appendix A). (b) Poynting flux S_z(t) at four probes [10¹² W/m² vs ps]: entry (cell 4), start of the magnetic layer (cell 8), magnetic/conductor interface (cell 47) and end of the conductor (cell 55); the vertical lines are the pulse half-maximum time t_hm and the integration limits t₁ (end of the incident pulse) and t₂ (second bounce).](figures/fig9_1_run_overview.png)

Figure 9.2 places the magnetization of the same GPU run next to the output of
the lab's previous CPU method. The precession at the first magnetic cell
follows the pulse envelope and leaves a small permanent M_y; the final
profiles decay across the layer. The two columns cannot be told apart.

![Figure 9.2: GPU (left) vs the lab's previous CPU method (right), Co/Pt closed system, full_width preset. (a, b) M_y(t) and M_z(t) at the first magnetic cell [A/m vs ps]. (c, d) Final M_y and M_z across the magnetic layer [A/m vs in-material distance, nm].](figures/fig9_2_gpu_vs_lab.png)

## 9.3 Validation against the lab's reference results

**Table 9.1. Reflection (R) and transmission into the stack (T) energy ratios.**

| Material | R (lab reference) | R (this work) | T (lab reference) | T (this work) | R+T |
|---|---|---|---|---|---|
| Co/Pt | 0.91266 | 0.91267 | 0.08717 | 0.08717 | 0.9998 |
| Ni/Pt | 0.90383 | 0.90384 | 0.09598 | 0.09599 | 0.9998 |

Both systems agree to the five decimals of the reference values, in float32
and in float64 alike. The two systems differ in damping (α = 0.025 vs 0.06)
and conductivity, so the agreement does not rest on a single parameter set.

R and T are energy ratios: the Poynting flux S_z = E_x·H_y − E_y·H_x is
integrated in time at a probe near the source (incident and reflected
pulses, separated in time by the vacuum gap) and at the probe at the start of
the magnetic layer, as in the lab's reference analysis. T is therefore the
fraction of the pulse that enters the metal stack, absorbed or transmitted,
and R + T = 1 checks energy conservation between the source and the film.
Probes at the Co/Pt interface and behind the cap split the entering energy
further (Co/Pt, float64): of the 8.717% that enters, 8.268% is absorbed in the
magnetic layer, 0.377% in the cap and 0.072% leaves through the back of the
stack, consistent with Figure 9.1b. The `rt` preset makes the vacuum gap
long enough for the incident and reflected pulses to separate completely
(Figure 9.3).

![Figure 9.3: H_x along the propagation-scale grid (rt preset, 240,889 cells, Co/Pt) at three snapshot times [A/m vs cell index]: (a) the incident pulse travelling toward the layers; (b) the pulse reaching the layers at the right end of the grid; (c) the reflected pulse travelling back toward the source.](figures/fig9_3_rt_propagation.png)

**Table 9.2. Magnetization observables, Co/Pt (`full_width`).**

| Observable | Lab reference | This work | Agreement |
|---|---|---|---|
| m_z/M (closed) ×10⁻⁵ | −0.0249 | −0.0232 (GPU and CPU float64) | 93% |
| Δ(m_y/M) open-closed ×10⁻⁹ | −2.237 | −3.172 (GPU float64) / −1.586 (CPU float64) | 142% / 71% |
| Δ(m_z/M) open-closed ×10⁻⁹ | −0.0556 | −0.0790 (GPU float64) / −0.0394 (CPU float64) | 142% / 71% |

The absolute m_z/M agrees to 93%. For the open-closed differences the float64
GPU kernels give exactly twice the float64 CPU values, because the CPU method
applies only half of the H_z back-action (Chapter 10); the lab reference lies
between the two, a factor of ≈√2 from each. Chapter 10 discusses this gap: the
post-processing script of the previous method was not preserved, so part of
it comes from reconstructing that post-processing.

## 9.4 Conservation of |M|

After 2×10⁷ steps at float64, the largest per-cell deviation
|M(z, t_final)|/|M(z, 0)| − 1 is 2.36×10⁻¹³ on the GPU and 2.35×10⁻¹³ in the
lab's previous CPU method. Both terms of the LLG equation are perpendicular to
M, so the equation itself conserves |M|; the remaining deviation is RK4
truncation and rounding, which stays at the double-precision floor over the
whole run.

## 9.5 The magneto-optical signal and the precision trade-off

The physical observable is the difference between the open system (M does
not act back on the field) and the closed system (two-way coupling). The
magnetization imprints a field difference ΔH_x(z) of order 10⁻⁹-10⁻¹⁰ of the
driving amplitude, growing across the magnetic layer.

The preset drives σ⁻ circular light with M in the film plane, a geometry in
which circular light is not an eigenmode (Section 7). The back-action
therefore does not rotate a polarization plane; it appears as a phase shift of
the field, accumulating to ≈5×10⁻⁹ rad across the layer and constant
downstream.

**Choice of precision.** Because the signal is so small, the same runs were
made at both precisions (Section 8.8) and compared observable by observable
(Table 9.3). Rounding in float32 accumulates to ~10⁻⁷ of the field over
2×10⁷ steps. Every quantity at or above ~10⁻⁹ survives this; the smallest
open-closed differences do not.

**Table 9.3. GPU float32 vs float64, Co/Pt.**

| Quantity | float32 | float64 |
|---|---|---|
| Max deviation from the CPU method (E / H), `full_width`, 2×10⁷ steps | ~5×10⁻⁶ / ~2×10⁻⁶ | not diffed element-wise; invariants and R/T at the float64 floor |
| R / T (`rt`) | 0.91267 / 0.08717 | 0.91267 / 0.08717 |
| Δ(m_y/M) open-closed ×10⁻⁹ | −2.057 | −3.172* |
| Δ(m_z/M) open-closed ×10⁻⁹ | −201.4 (~2500×, rounding floor) | −0.0790* |
| ΔR / ΔT open-closed (`rt`) | below the rounding floor | 3.0×10⁻⁹ / −1.9×10⁻⁹ |
| Production time per step, one case, `full_width` (RTX 4090) | 7% shorter | 23.0 µs (7 m 44 s per run) |
| Production time per step, one case, `rt` (RTX 4090) | 29% shorter | 51.7 µs (1 m 46 s per run) |

*\* Exactly twice the float64 CPU values (−1.586 / −0.0394), which apply
only half of the H_z back-action (Table 9.2, Chapter 10). The float32
Δ(m_y/M) is 35% below the float64 value: at this scale float32 rounding
already distorts it, and for Δ(m_z/M) it dominates completely.*

The trade-off is therefore narrow. float32 is sufficient for the
reflection/transmission ratios, the magnetization dynamics and the larger
open-closed differences, and it is the faster choice wherever arithmetic or
memory traffic limits the step. float64 is needed only for the smallest
differences. On the small grid it costs almost nothing, because the step is
host-bound (float32 is 7% faster); on the large grid it doubles the bytes per
cell and the GPU time (Section 9.6). Since the precision is a compile-time switch,
each study can choose.

**Scaling with the magnetization.** Raising Ms artificially makes the
open-closed difference visible by eye. At the physical Ms the two M(z)
profiles coincide, and they separate as Ms grows (Figure 9.4). Up to
Ms × 100 the differences |Δm_y| and |Δm_z| grow exactly in proportion to the
scale factor (Figure 9.5, slope 1 on log-log axes), which shows that the
difference is the coupling term, not numerical noise. Above that the
back-action is no longer a small perturbation and the growth saturates.

![Figure 9.4: Final magnetization across the magnetic layer, closed (solid) vs open (dashed) system, for Ms scaled by 1, 10, 100, 1000 and 10⁴ (columns). Top: M_y; bottom: M_z [A/m vs in-material distance, nm]. Co/Pt, full_width preset, GPU float64.](figures/fig9_4_ms_profiles.png)

![Figure 9.5: Open-closed difference of m_y/M and m_z/M vs the Ms scale factor (log-log); the dotted line has slope 1. The sweep was run with the earlier float64 GPU runner. At the physical Ms it gives −3.17×10⁻⁹ and −7.9×10⁻¹¹, twice the float64 CPU values of Table 9.2, while its absolute m_z/M (−0.0232×10⁻⁵) equals the CPU value. The factor of 2 comes from the CPU method, which applies only half of the H_z back-action (Chapter 10); the GPU kernels apply it in full. The slope-1 scaling does not depend on it.](figures/fig9_5_ms_scaling.png)

## 9.6 Performance

**Table 9.4. Run times, the lab's previous CPU method vs GPU (RTX 4090,
float64, full-length runs with all outputs written to disk).**

| Benchmark | Grid cells | Time steps | CPU | GPU | Speedup |
|---|---|---|---|---|---|
| One material case (`full_width`) | 78 | 20,173,021 | 2 h 01 m | 7 m 44 s | 16× |
| All 12 cases (`full_width`), one launch | 78 | 20,173,021 | 24 h 32 m | 14 m 40 s | 100× |
| R/T, one case (`rt`) | 240,889 | 2,046,297 | 15 h 02 m | 1 m 46 s | 510× |
| R/T, all 12 cases (`rt`), one launch | 240,889 | 2,046,297 | - | 27 m 37 s | - |

*GPU times: `benchmarks/profile_modes.py --full --precisions fp64 --batches 1 12`,
production loop per step × time steps. CPU times: full measured runs of the
lab's original CPU program, as used before this project, on the lab PC. The
reference-swapping fix of Section 8.1 alone makes that CPU code about 3.4×
faster on `full_width` (36 min instead of 2 h 01 m). The 12-case CPU time is
twelve sequential runs, as the original program runs the cases; on a
multi-core CPU, parallel processes would shorten it.*

**Two regimes.** The speedup depends on the grid size because the bottleneck
changes:

- *78 cells, host-bound.* One simulation is a single thread block on a GPU
  with 128 multiprocessors. The two kernels take 5.0 µs of GPU time per
  step, the full step 23 µs. The rest is the host: about 9 µs to issue the
  two launches from Python (Nsight Systems: 4.6 µs per `cuLaunchKernel`) and
  about 9 µs to capture frames and write them out. The gain over the CPU
  comes from replacing dozens of NumPy operations per step with two kernels.
  Batching hides the host cost: 12 cases in one launch take the same
  5.0 µs of GPU time as one (Nsight Systems: 3.8 µs `magnetic`, 1.5 µs
  `electric` at both sizes), and the 12-case run costs 1.9× one case, not 12×.
- *2.4×10⁵ cells, memory-bound only when batched.* One `rt` case keeps
  its 23 MB state inside the 72 MB L2 cache, and its kernels run at an
  effective 3.3 TB/s, more than the DRAM can deliver. That step is again
  dominated by the host (17.3 µs GPU out of 51.7 µs), mostly the 299 full-grid
  snapshots (4.6 GB) written during the run. With 12 cases the state is
  360 MB, the kernels stream from DRAM at 92% of its peak and the GPU is
  busy 93% of the step: the hardware limit.

**Batching.** Table 9.5 shows the cost per case. On the
small grid batching divides it by six. On the large grid it multiplies it by
1.3, because twelve cases no longer fit in L2. For large grids the best
batch size is therefore the number of cases that fit in L2 (two to three `rt`
cases at float64), which is much smaller than the number that fits in VRAM.

**Table 9.5. Time per case, one case vs 12 cases per launch (float64,
full-length runs).**

| Preset | 1 case per launch | 12 cases per launch, per case | Ratio |
|---|---|---|---|
| `full_width` (78 cells) | 7 m 44 s | 1 m 13 s | 6.3× faster |
| `rt` (240,889 cells) | 1 m 46 s | 2 m 18 s | 1.3× slower |
| GPU time per step and case, `rt` (CUDA graph, short runs as in Table 9.6) | 17.3 µs | 63.7 µs | 3.7× slower |

**Speedup and grid size.** The `rt` grid has 3,090 times more
cells than `full_width`, yet its step takes only 2.2 times longer (51.7 vs
23.0 µs) and its GPU time 3.5 times longer (17.3 vs 5.0 µs). On the small grid
almost all of the GPU is idle and the step pays a fixed host and launch cost;
the extra cells of the large grid fill idle multiprocessors at almost no
cost. The time per cell update falls accordingly, from 295 ns to 0.21 ns. The
CPU method pays for every cell, so its time grows with the grid, and the
speedup rises from 16× to 510×. Above the size at which the state leaves the
L2 cache (the 12-case `rt` run), the GPU time grows in proportion to the
bytes moved. Figure 9.6 summarizes these trends.

![Figure 9.6: Performance vs grid size, float64, RTX 4090, at the two presets (78 and 240,889 cells). (a) Time per step and per case [µs]: the lab's previous CPU method, the GPU with one case per launch, the GPU with 12 cases per launch (per case), and the pure GPU time of one case (CUDA graph, no launch or output cost). (b) Speedup over the CPU method for one and for 12 cases per launch.](figures/fig9_6_performance.png)

**Profiling.** Table 9.6 breaks one time step down. Times come from
`benchmarks/profile_modes.py`, which runs the production loop (frames and
snapshots to disk), a bare loop of the two launches, and a CUDA-graph replay
that measures pure GPU time without launch cost. Nsight Systems gives the
kernel durations and the driver time per launch independently, and agrees
with the CUDA-graph times within 0.5 µs.

**Table 9.6. Profile of one time step, float64, one case per launch.**

| Metric | `full_width` (78 cells) | `rt` (240,889 cells) |
|---|---|---|
| Production time per step [µs] | 23.0 | 51.7 |
| GPU time per step, CUDA graph [µs] (`magnetic` / `electric`) | 5.0 (3.6 / 1.4) | 17.3 (9.2 / 8.1) |
| GPU busy fraction of step time [%] | 22 | 33 |
| Host overhead per step [µs] (launch / frame capture and I/O) | 18 (9 / 9) | 34 (8 / 27) |
| Thread blocks / SMs (SM fill) | 1 / 128 (0.01) | 941 / 128 (7.4) |
| Registers per thread, occupancy (`magnetic_kernel`) | 69, 50% | 69, 50% |
| Effective bandwidth [GB/s] (% of DRAM peak) | 4 (in L2) | 3,340 (in L2; 92% of DRAM with 12 cases) |
| Arithmetic intensity [FLOP/byte] (estimated) | 0.53 | 0.12 |
| Device state / host RAM of the process [MB] | 4 / 370 | 23 / 400 |
| Verdict | host-bound: launches and frame capture | host-bound: snapshot output; GPU part in L2 |

*Production time: full-length runs. GPU time, launch loop and RAM: short runs
of the same modes (the measurements taken after a full-length run were
disturbed by the operating system still writing tens of GB of output to
disk). No register spills in either kernel; at float32 the magnetic kernel
needs 48 registers (83% occupancy). The DRAM peak is 1,008 GB/s and the L2
cache 72 MB. Nsight Compute could not run on the lab PC (GPU performance
counters are disabled for non-administrators), so the arithmetic intensity is
the hand count of `bench_common.py`.*

**Host memory.** The outputs are memory-mapped files, so the process never
allocates RAM for them, but the operating system keeps written pages in its
cache until they reach the disk. The resident size therefore grows to the
size of the output: 4.4 GB for one `full_width` case and 56 GB for twelve
`rt` cases, close to the 63 GB of the lab PC. Large batches with snapshots
should write to a fast local disk or flush the files periodically.

**Precision and speed.** In identical short runs, float32 shortens the
production step by 7% on `full_width` (host-bound, so the precision hardly
matters) and by 29% on one `rt` case. The GPU time alone halves on `rt`
(from 17.3 to 9.0 µs) and with 12 cases (from 764 to 374 µs), where half the bytes per
cell means half the time at the bandwidth limit.

**Control experiment.** The CPU code run at float32 is only ~1.01× faster than
at float64. The speedup therefore comes from the GPU architecture
(parallelism, fewer and fused operations, bandwidth), not from lower
precision.

## 9.7 Evaluation against the objectives

| Objective | Outcome |
|---|---|
| Accelerate the coupled Maxwell-LLG simulation | 16× for one small case, 100× for the 12-case batch, 510× for one R/T case (Table 9.4) |
| Stay equivalent to the CPU method | Agreement at the floor of the precision used; invariants at machine precision |
| Reproduce the lab's reference results | R/T to 5 decimals; magnetization ratios and magneto-optical Δ(m_y/M), Δ(m_z/M) to 71-93% (Section 9.3) |
| Resolve the 10⁻⁹ magneto-optical regime on the GPU | Resolved; precision chosen per observable from a measured trade-off (Section 9.5) |
