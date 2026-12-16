# Lc2pKpi dev script

Local smoke check for Λc⁺ → p K⁻ π⁺ against [ThreeBodyDecays.jl](https://github.com/gw2ssi/ThreeBodyDecays.jl) on the **same** K* and Λ(1520) LS chains. This is **not** a performance benchmark and **timing numbers must not be quoted** elsewhere.

## What is compared

- 1000 phase-space points from [RamboOnDiet.jl](https://github.com/mmikhasenko/RamboOnDiet.jl)
- Unit lineshape (`σ -> 1`), minimal LS vertices
- External helicity array shape **`(2, 1, 1, 2)`** for `(λ_p, λ_K, λ_π, λ_Λc)` when `ThreeBodySpins(1, 0, 0; two_h0 = 1)` (not `h0 = 1`)

| Chain | ThreeBodyDecays | CascadeDecays topology |
|-------|-----------------|------------------------|
| K* in (p,K), π spectator | `DecayChainLS(k=3, jp="1-")` | `((1,2),3)` |
| Λ(1520) in (p,π), K spectator | `DecayChainLS(k=2, jp="3/2-")` | `((1,3),2)` |

## Why timings are not comparable

`ThreeBodyDecays.amplitude(dc, σs)` returns the **helicity-frame** amplitude: it builds the aligned chain (`aligned_amplitude`, vertex × Wigner × vertex) and then applies **four Wigner `d` rotations** (parent + three finals) via `@tullio`.

`CascadeDecays.amplitude` stops after the **line buffer** and **internal helicity contraction** (aligned-style vertex product, no extra frame rotations). It does **not** include those helicity-frame Wigner steps yet. Any side-by-side `@benchmark` output compares different physics workloads; a smaller elapsed time for Cascade is **misleading**, not a speed win.

Use the script only to sanity-check shapes (e.g. `(2, 1, 1, 2)`, `A[:,1,1,:]` is `2×2` for the Λc–p block) while developing the cascade evaluator.

Run:

```bash
julia --project=benchmark benchmark/Lc2pKpi.jl
```

# Heterogeneous-chain benchmark

`heterogeneous_chains.jl` **is** a performance benchmark: it times
`amplitude(chain, point)` and `unpolarized_intensity(model, point)` for a
pp → p p K⁺ K⁻ cascade whose chains mix payload types (BreitWigner with
l = 0…3, Flatté, constant lineshapes; `BlattWeisskopf{L}` vertex form factors
with different `L`). It guards against payloads losing their concrete types.

Run:

```bash
julia --project=benchmark benchmark/heterogeneous_chains.jl
```

The total includes the HadronicLineshapes lineshape calls. They are
type-stable and allocation-free since HadronicLineshapes 0.5 (`BreitWigner`
went from ~1 μs to ~130 ns per call).

## Lowered evaluation

The second part of the script times the same model through the factorized
evaluator in `src/lowering.jl` (internal, not exported):

```julia
using CascadeDecays: lower, precompute, prepare, intensities!

spec = lower(model, task)                 # structure, once per model
cache = precompute(spec, events)          # event-only part, once per sample
out = zeros(length(cache))
for θ in parameter_points
    coeffs = prepare(spec, build_model(θ))     # parameter-only part
    intensities!(out, spec, coeffs, cache)     # threaded loop over events
end
```

It prints the largest difference to `unpolarized_intensity`, the time per event
on one thread, and the cache size. One run on an Apple silicon laptop that was
also busy with other work, Julia 1.11.5, 1000 events:

| | 8 chains | 10 chains |
|---|---:|---:|
| existing path | 30.9 μs, 25.7 kB allocated | 40.7 μs, 35.3 kB allocated |
| lowered, Float64 cache | 1.55 μs, no allocations | 1.71 μs, no allocations |
| of which lineshape calls | 1.12 μs | 1.14 μs |
| `precompute`, once per sample | 133 μs | 127 μs |
| cache size, Float64 / Float32 | 1160 / 640 bytes | 1352 / 736 bytes |

All numbers are per event. `prepare` takes 70–80 μs per parameter point.
`precompute` spends nearly all of its time building the `KinematicPoint`.
