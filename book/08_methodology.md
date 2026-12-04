# 8. Methodology and Implementation

Section 8.1 describes the development stages,
Section 8.4 collects the architecture decisions and the evidence behind each,
and Section 8.10 lists the problems met on the way.

## 8.1 Development stages

The work advanced in small steps, each one checked against the previous
version before the next began.

1. **Learning the physics.** We started with the theory: ferromagnetism and
   the magnetization of thin films, the LLG equation with its precession and
   Gilbert damping terms, the magneto-optical effects studied in our
   supervisors' work [1, 2], and the one-dimensional FDTD method from the first
   chapter of Sullivan's book [3].
2. **Studying the existing code.** We then read the lab's previous CPU
   (NumPy) simulation line by line: the time loop, the pulse generator, the
   material layers, the LLG step and the saved outputs. Running it was a
   problem in itself: a full run took about 24 hours, and the outputs it held
   in memory grew until they exhausted the computer's RAM. It took us about a
   month just to make the program finish without using up all the resources
   of the machine, and only then did we have reference outputs and a first
   measure of the run time. The code was spread over many files, with
   configuration values mixed into the core of the algorithm, which made every
   change risky.
3. **Choosing the computing environment.** This step took much longer than
   planned. We tried cloud GPUs on AWS, Google Colab and other cloud services.
   Quotas and approvals, session time limits, cost and unstable GPU
   availability made runs of several hours impractical. We finally moved to
   the lab's GPU computer with an RTX 4090, which became our production
   machine; Colab was kept for short checks.
4. **Optimizing the CPU code.** Profiling the CPU loop showed that every step
   copied all field arrays (`np.copy`). Swapping references instead removed
   most of the loop cost (Section 9.6 quotes the GPU speedups against the
   original program).
5. **The first kernel.** A stand-alone RK4 LLG kernel, checked against the
   CPU. Constants were pre-computed and pre-negated on the host, so the
   derivative reduces to fused multiply-adds, and the real part of the complex
   H is read directly from its buffer with a stride.
6. **The whole loop on the GPU.** The CPU loop was ported to CuPy, running all
   materials together, and a batched CPU version gave the first form of case
   batching.
7. **The field kernels.** A two-kernel baseline with warp-shuffle stencils,
   written in float32 to test whether single precision suffices. The memory
   layout went from interleaved N×3 arrays, to one array per component, to a
   monolithic structure of arrays, which also fixed an LLG indexing error.
   Sullivan's absorbing boundary was added, and a deadlock caused by
   out-of-range threads skipping barriers was fixed with a `valid` mask.
8. **Fusing the step.** The LLG update became a device function inside
   `magnetic_kernel`, so $H^n$ is read once and one launch per step
   disappears. M is updated in place and coupled to H from registers.
9. **Placing the boundary.** The boundary moved to the host, and back into
   the kernels after a step profiler showed that launch overhead dominated
   the small grid (Section 8.7).
10. **Validation tools.** Scripts that reproduce the lab's reference R/T and
    magnetization tables, a check of |M| conservation, field plots, videos and
    a run overview figure.
11. **Precision.** A float32 CPU version served as a control, float64 GPU
    versions of both presets were built for comparison, and an Ms sweep tested
    the coupling term (Section 9.5).
12. **Consolidation.** Comparing implementations on identical inputs exposed
    eight discrepancies, each fixed in its own commit (Section 8.10). The code
    was then restructured into four files, with one kernel source for both
    precisions, chunked output to disk and case batching on `blockIdx.y`.
13. **Benchmarking.** A profiling suite with CUDA-graph and Nsight Systems
    timing, followed by the full-length runs and the figures of Chapter 9.

Three practices from this history shaped the final design:

- **Measure before moving work.** The boundary moved from the host to the
  kernel, back to the host and finally into the kernel again. It stayed in
  the kernel only after a profile and an A/B benchmark showed what each
  placement cost.
- **Keep an independent reference.** Several errors were found only by
  comparing two implementations on the same inputs (Section 8.10).
- **Small, reversible commits.** Every optimization was a separate commit
  whose output could be diffed against its predecessor (Section 9.2).

## 8.2 Tools

| Tool | Role |
|---|---|
| Python 3, NumPy | Host orchestration, CPU method, pulse pre-computation |
| CuPy (`RawModule`) | Device arrays; runtime compilation (NVRTC) and launch of the CUDA kernels |
| CUDA C++ | `magnetic_kernel`, `electric_kernel` |
| NVIDIA Nsight Systems, CUDA graphs, cProfile | Timeline profiling (kernel durations, launch cost), pure device time, host function profile |
| RTX 4090 (lab PC), Colab T4 | Production and portability runs |
| git | One commit per change: each fix traceable and revertible |

## 8.3 One time step

A time step is two kernel launches (Figure 8.1). Each grid cell is handled by
one GPU thread.

**`magnetic_kernel`**
1. *Source:* the thread of cell 3 adds the pre-computed pulse value (Ex, Ey).
2. *Absorbing boundary:* the threads of cells 0 and N−1 take their values from a
   2-slot buffer, $E^{n}(0) = E^{n-2}(1)$ (Section 7). The two-step delay follows
   from $\Delta t = \Delta z / 2c_0$: a wave needs two steps to cross one cell.
3. *LLG (material cells):* RK4 step of M, driven by the current field $H^n$, with
   the per-cell |M| in the damping term.
4. *Faraday:* H update from the left E neighbour.
5. *Coupling (closed system only):* $\mathbf{H} \leftarrow \mathbf{H} + (\mathbf{M}_{old} - \mathbf{M}_{new})$, which keeps
   $\mathbf{B} = \mu_0(\mathbf{H} + \mathbf{M})$ continuous across the update.

**`electric_kernel`**
6. *Boundary buffer:* the threads of cells 1 and N−2 store their $E^n$ for use two
   steps later.
7. *Ampère:* E update from the right H neighbour with per-cell coefficients
   ca, cb (Section 7). This is what makes the metal layers reflect and absorb.

The launch boundary between the two kernels is the only global
synchronization. The fields are updated **in place**: `magnetic_kernel` writes
only H and M and reads E, while `electric_kernel` writes only E and reads H. No
thread therefore reads a value another thread is writing in the same launch.
This halves the field memory compared with double buffering and removes the
pointer swap.

![Figure 8.1: Per-step parallelism: the same cell program runs in one thread per grid cell, and the time steps follow one another sequentially (about 2×10⁷ for the full_width preset). Each time step is two launches, magnetic_kernel then electric_kernel. The edge threads also apply the absorbing boundary, and the thread of cell 3 adds the source.](figures/fig8_1_parallelism.png)

Figure 8.2 shows how the work is divided between the host and the device.
The host (Python) runs the time loop, issues the two launches per step and
saves the output; the device holds the whole simulation state in global
memory and executes the kernels.

![Figure 8.2: Host and device roles. The host runs the time loop, pre-computes the pulse values and saves checkpoints; the device keeps E, H and M in global memory (structure of arrays). The magnetic kernel injects the pulse and applies the absorbing boundary; the electric kernel fills the boundary buffer.](figures/fig8_2_host_device.png)

## 8.4 Design decisions

| Decision | Options considered | Choice | Why / evidence |
|---|---|---|---|
| Where the parallelism goes | One thread per case (whole run serial); CPU processes per case; one thread per cell | One thread per cell on `blockIdx.x`, **and** one case per `blockIdx.y` | Within a half step all cells are independent. On the 78-cell grid one case is a single block, which occupies only one of the 128 SMs, so the independent cases are the second axis (a batched CPU version first, `blockIdx.y` in the final kernel) |
| How the step is split into kernels | One kernel per operation (pulse, ABC, Faraday, LLG, coupling, Ampère); one persistent kernel with grid-wide sync; two kernels | Two kernels: magnetic (pulse, ABC, LLG, Faraday, coupling) and electric (ABC buffer, Ampère) | The E update needs the new H of a neighbour that may live in another block, so a grid-wide barrier is unavoidable between them; the launch boundary provides it. Everything that touches the same cells and data between barriers is fused (LLG as a device function in `magnetic_kernel`) |
| Buffers | Double buffering with swap; in place | In place | Each kernel writes only fields the other reads (Section 8.3); half the memory |
| Memory layout | Interleaved N×3 (AoS); SoA per component; monolithic SoA | Monolithic SoA per field and case, complex as `real2` pairs | Coalesced access; one pointer per field with offsets in the kernel; extends directly to the case dimension |
| Neighbour values | Global memory for all; shared-memory tile; warp shuffle | Shuffle, then shared memory at warp edges, then global memory at block edges | Cheapest level that holds the value (Section 8.6) |
| Source and boundary placement | Host CuPy operations; in kernel with `__syncthreads()`; in kernel with owner threads | In kernel, owner-thread rule | Host placement costs six extra launches per step, which dominate the small grid (from 29 to 8 min); owner threads make it correct for any block count (Section 8.7) |
| Host loop | Python loop per step; CUDA graph; persistent kernel | Python loop of two launches; pulse pre-computed in float64 for 65,536 steps at a time; constants pre-computed on the host | Simple and portable; the cost is the launch floor measured in Section 9.6, and CUDA graphs are the next step (Chapter 10) |
| Saving data | Python lists in RAM; device buffers copied every step; device buffers flushed in chunks | Device frame buffers flushed every K frames into memory-mapped `.npy` files of a self-describing bundle, manifest written last | RAM and VRAM independent of run length (a full run is ~4 GB per case); an interrupted run is never mistaken for a finished one |
| Arithmetic precision | float32; float64 | One kernel source, compile-time choice | An accuracy-performance trade-off that depends on the observable; both were measured (Section 8.8, 9.5) |
| Configuration and compilation | One runner script per preset and precision; YAML files; Python presets | Python presets with derived quantities in one file; kernels compiled at run time for the installed GPU | One place to change a parameter; no hard-coded GPU architecture |

## 8.5 Parallel mapping

The kernels are launched on a 2-D grid of blocks, `(blocks_x, C)`, with 256
threads per block:

- `blockIdx.x` splits the cells of one simulation across blocks.
- `blockIdx.y = c` selects the simulation case (material × open/closed). At the
  top of each kernel the case's arrays are found by offsetting the pointers
  (`E += c·2N`, `H += c·3N`, `M += c·3N_mat`, …). Per-case scalars (damping,
  open/closed) are small arrays indexed by `c`.

C = 1 is an ordinary single run; C = 12 advances all material cases in the same
launches. On the 78-cell grid one simulation occupies a single block and leaves
almost the whole GPU idle, so batching fills it at no extra launch cost.

## 8.6 Memory

**Layout.** Each field is one contiguous SoA array per case: E as [Ex | Ey], H
as [Hx | Hy | Hz], complex values as `real2` pairs, and M as [Mx | My | Mz] over
the material cells. Consecutive threads read consecutive addresses, so every
global access is coalesced. Each thread loads its field values into registers
once, updates them there, and writes them back once.

**Neighbour exchange (Figure 8.3).** Each update needs one neighbouring value.
It is fetched from the cheapest level that holds it:

- *within a warp:* register-to-register shuffle (`__shfl_up_sync` /
  `__shfl_down_sync`), with no memory traffic;
- *between warps of a block:* a small `__shared__` array of warp-edge values;
- *between blocks:* global memory, which is consistent because the other field
  is not written in this launch.

All threads, including those past the end of the grid, take part in the
shuffles and barriers; out-of-range threads are masked only for memory access.
An early `return` there caused the kernel deadlock mentioned in Section 8.1
(stage 7) and Section 8.10.

**Output.** Fixed-size buffers on the device collect K output frames. When a
buffer fills, it is flushed into `.npy` files opened as memory maps inside the
result bundle. RAM and VRAM use is therefore independent of run length. A
full-length `full_width` run produces about 4 GB of output per case at float64,
which earlier versions held entirely in memory.

![Figure 8.3: Memory hierarchy used for the neighbour exchange (top): registers and warp shuffles, shared memory at warp edges, global memory at block edges, and the per-case boundary (ABC) buffer. Thread organization (bottom): 32 threads per warp, 8 warps per 256-thread block, ⌈N/256⌉ blocks per case.](figures/fig8_3_memory.png)

## 8.7 Boundary and source handling inside the kernels

The source and the boundary each touch only one or two cells, but on the host
each such operation is a separate kernel launch. On the small grid, launches
are the main cost: moving six boundary operations from the host into the
kernels reduced a 20-million-step run from 29 to 8 minutes (the step before,
moving the output buffers to the device, had reduced it from 35 to 29).

The first in-kernel version used `__syncthreads()`, which only synchronizes
threads of one block, so it was correct only for single-block grids. The large
grid kept a separate host-side copy. The final design avoids block
synchronization with an **owner-thread rule**: only the thread that owns a cell
reads or writes its boundary buffer.

- Cell 0's thread swaps in the boundary value as its own register value. Cell 1
  receives it by warp shuffle, which is possible because cells 0 and 1 are
  always in the same warp.
- Cell N−1 is needed by no other cell in that launch.
- Cells 1 and N−2 fill the buffers in the next kernel, after the launch
  boundary.

The same kernel is therefore correct for any number of blocks. One source
file serves both the 78-cell and the 2.4×10⁵-cell grids.

The pulse itself is computed on the CPU, in float64, for 65,536 steps at a
time. The kernel only adds one pre-computed value in one thread. This keeps the
transcendental functions off the GPU and does not increase the register count,
which is set by the heaviest path (the RK4 step).

## 8.8 Precision

Precision was treated as a parameter of the study, to be chosen by
measurement. The CPU method ran in float64. When the full time step was first
assembled on the GPU, it was written in float32 on purpose: consumer GPUs
execute float32 far faster than float64 (1/64 of the float32 rate on the
RTX 4090), and the question was whether single precision suffices for this
problem. A float32 CPU version served as a control, and float64 GPU versions
of both presets were then built to compare.

The answer depends on the observable (Section 9.5). float32 reproduces the
reflection/transmission ratios, the magnetization dynamics and the larger
open-closed differences; the smallest open-closed differences need float64.
The cost of float64 depends on the regime (Section 9.6): on the host-bound
small grid the arithmetic is not the limit (float32 is 7% faster per step),
while on the large grid each cell moves twice the bytes and the GPU time
doubles (17.3 vs 9.0 µs per step for one `rt` case).

The final kernel is therefore written once against two type names, and the
precision is a compile-time choice:

```cpp
#ifdef USE_FP32
typedef float real;   typedef float2 real2;
#else
typedef double real;  typedef double2 real2;
#endif
```

The default is float64, because the open/closed studies are the main use of the
framework; `--precision fp32` compiles with `-DUSE_FP32` and fast math for
quick exploration.

## 8.9 Software structure

| File | Content |
|---|---|
| `maxwell_kernel.cu` | Device code: LLG RK4, stencils, the two kernels |
| `simulation_gpu.py` | Host: device state, coefficients, time loop, chunked output, bundle I/O |
| `sim_config.py` | Physical constants, materials table, the two presets and the formulas that derive Δt, grid indices and run length |
| `sim_run.py` | Command line: preset, materials, open/closed, precision, batching, truncated runs, benchmark |

Each run produces a self-describing bundle (`<material>_<state>.simdata/`:
`manifest.json` plus one `.npy` per array). `manifest.json` is written last, so
an interrupted run is never mistaken for a finished one. The `benchmarks/`
folder (Section 9.6) sits beside these four files.

## 8.10 Challenges and solutions

**Performance and correctness of the GPU design**

| Challenge | Solution |
|---|---|
| CPU loop copied all field arrays every step | Reference swapping on the CPU; in-place updates on the GPU (Section 8.3) |
| Kernel hung when N was not a multiple of the block size: out-of-range threads returned early and skipped `__syncthreads()` / shuffles | All threads take part in barriers and shuffles; out-of-range threads are masked (`valid` flag) only for memory access |
| Neighbour reads of the stencil | Hierarchy of warp shuffle, shared memory and global memory (Section 8.6) |
| Repeated global reads of H and M inside a step | LLG fused into `magnetic_kernel`; each value loaded once into registers, coupling applied from registers |
| Small grid is launch-bound: profiling the early kernels (frames kept on the device, no disk writes) attributed ~95% of step time to launch overhead; in the final production loop, which also writes the output to disk, the host share is 78% (Table 9.6) | Source and boundary moved into the kernels (from 29 to 8 min); batching via `blockIdx.y` fills the idle GPU |
| `__syncthreads()` cannot order work across blocks, so in-kernel boundaries only worked on one block | Owner-thread rule; one kernel for all grid sizes (Section 8.7) |
| Output time series grew with run length and exhausted RAM | Fixed device buffers flushed to memory-mapped files (Section 8.6) |
| Six runners and four near-identical kernels (precision × grid size) | One kernel source, four files, Python presets |

**Discrepancies found by comparing implementations**

Running both implementations on identical inputs turned up the following
differences. Each was resolved against Sullivan's FDTD text or the CPU
method, and fixed in its own commit:

| Discrepancy | Effect | Resolution |
|---|---|---|
| Open/closed switch was a compile-time `#define`, always on | Every "open" run was actually closed | Runtime per-case flag |
| Out-of-range threads read and wrote past the field arrays | Corrupted Ey near the array start | Guarded loads and stores |
| One sign in each E/H update pair was flipped | Not a wave equation: pulses grow instead of propagating | Signs from Sullivan Ch. 1; stencil direction matched to the CPU (H uses left E, E uses right H) |
| Constant 0.5 coefficient in Ampère's law | Conductors behaved like vacuum | Per-cell ca/cb (Section 7) |
| LLG driven by $H^{n+1}$ instead of $H^n$ | Half-step shift relative to the CPU method | LLG evaluated before the Faraday update |
| Damping term divided by a fixed reference value instead of the cell's |M| | Did not match the CPU method cell by cell (|M| itself is conserved either way, since both LLG terms are perpendicular to M) | |M| computed per cell from M at the start of each step, as in the CPU method |
| 1-slot boundary buffer | Partial reflection at the boundary for $\Delta t = \Delta z / 2c_0$ | 2-slot buffer, $E^{n}(0) = E^{n-2}(1)$ |
| Initial magnetization 10⁶× too large | Divergence at the pulse peak through the coupling term | ms0 = 3×10⁵ A/m, the value of the lab's method (Appendix A) |
