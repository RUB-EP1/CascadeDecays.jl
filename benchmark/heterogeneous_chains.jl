# Evaluation-speed benchmark for a cascade whose chains mix payload types.
# Run: julia --project=benchmark benchmark/heterogeneous_chains.jl
#
# pp -> p p K+ K- with eight chains on four topologies. Lineshapes mix
# BreitWigner (l = 0..3), Flatte, and ConstantLineshape; vertices carry
# BlattWeisskopf{L} form factors with L from the minimal LS coupling. Such a
# chain cannot be stored in a concretely typed `SVector`, which is what this
# benchmark is meant to guard.
#
# The timing includes the HadronicLineshapes lineshape calls. Since
# HadronicLineshapes 0.5 they are type-stable and allocation-free, so the whole
# model passes `@inferred`.

using BenchmarkTools
using CascadeDecays
using HadronicLineshapes
using Random
using RamboOnDiet
using ThreeBodyDecays: @jp_str, RecouplingLS

const mp, mK = 0.9382720813, 0.493677
const quantum = SystemSpinParities("1/2+", "1/2+", "0-", "0-"; jp0 = "0+")

const_ls = ConstantLineshape(1.0 + 0.0im)
bw(m, Γ, ma, mb, l) = BreitWigner(; m, Γ, ma, mb, l, d = 1.5)
flatte_a0 = Flatte(; m = 0.98, gsq1 = 0.2, ma1 = mK, mb1 = mK, gsq2 = 0.1, ma2 = 0.14, mb2 = 0.55)

function chain_with_form_factors(topology, propagators)
    specs = minimal_vertex_couplings(topology, quantum, propagators)
    vertices = map(specs) do (address, (two_l, two_s))
        address => Vertex(RecouplingLS((two_l, two_s)), BlattWeisskopf{div(two_l, 2)}(1.5))
    end
    return DecayChain(topology, quantum.spins; propagators, vertices)
end

t_KK = DecayTopology(((1, 2), (3, 4)))
t_L1 = DecayTopology(((1, 4), (2, 3)))
t_L2 = DecayTopology(((2, 4), (1, 3)))
t_seq = DecayTopology((((1, 4), 3), 2))

chains = (
    chain_with_form_factors(t_KK, ((1, 2) => Propagator(jp"0+", const_ls), (3, 4) => Propagator(jp"1-", bw(1.019, 0.0042, mK, mK, 1)))),
    chain_with_form_factors(t_KK, ((1, 2) => Propagator(jp"0+", const_ls), (3, 4) => Propagator(jp"2+", bw(1.525, 0.073, mK, mK, 2)))),
    chain_with_form_factors(t_KK, ((1, 2) => Propagator(jp"1-", const_ls), (3, 4) => Propagator(jp"0+", flatte_a0))),
    chain_with_form_factors(t_L1, ((1, 4) => Propagator(jp"3/2-", bw(1.5195, 0.0156, mp, mK, 2)), (2, 3) => Propagator(jp"1/2-", const_ls))),
    chain_with_form_factors(t_L2, ((2, 4) => Propagator(jp"3/2-", bw(1.5195, 0.0156, mp, mK, 2)), (1, 3) => Propagator(jp"1/2-", const_ls))),
    chain_with_form_factors(t_L1, ((1, 4) => Propagator(jp"1/2-", bw(1.6, 0.15, mp, mK, 0)), (2, 3) => Propagator(jp"1/2+", const_ls))),
    chain_with_form_factors(t_L1, ((1, 4) => Propagator(jp"5/2+", bw(1.82, 0.08, mp, mK, 3)), (2, 3) => Propagator(jp"1/2-", const_ls))),
    chain_with_form_factors(
        t_seq, (
            (1, 4) => Propagator(jp"3/2-", bw(1.5195, 0.0156, mp, mK, 2)),
            ((1, 4), 3) => Propagator(jp"1/2+", bw(2.1, 0.2, 1.5195, mK, 1)),
        )
    ),
)

model = CascadeDecay(chains, t_KK; couplings = ntuple(i -> complex(1.0 / i, 0.3), length(chains)))

task = KinematicTask((t_KK, t_L1, t_L2, t_seq); reference_topology = t_KK, wigner_finals = (1, 2))
rng = MersenneTwister(1)
generator = PhaseSpaceGenerator([mp, mp, mK, mK], 3.5)
points = [KinematicPoint(task, Tuple(rand(rng, generator).momenta)) for _ in 1:200]
point = first(points)

println("CascadeDecays ", pkgversion(CascadeDecays))
println("payload storage: ", nameof(typeof(first(chains).propagators)))
for (i, chain) in enumerate(chains)
    trial = @benchmark amplitude($chain, $point)
    println("chain $i: ", round(median(trial).time / 1.0e3; digits = 2), " μs, ", trial.memory, " bytes")
end
trial = @benchmark unpolarized_intensity($model, $point)
println(
    "model, ", length(chains), " chains: ",
    round(median(trial).time / 1.0e3; digits = 2), " μs/point, ", trial.memory, " bytes/point",
)
trial = @benchmark sum(p -> unpolarized_intensity($model, p), $points)
println(length(points), " points: ", round(median(trial).time / 1.0e6; digits = 2), " ms")

# Lowered evaluation of the same model. Setup runs once per sample, `prepare`
# once per parameter point, and the event loop once per event and parameter point.
using CascadeDecays: lower, precompute, prepare, intensities!, Workspace

# Trials of the two evaluators for `model` on `events` (tuples of four-vectors).
function benchmark_lowered(label, model, events)
    points = [KinematicPoint(task, objs) for objs in events]
    spec = lower(model, task)
    coeffs = prepare(spec, model)
    cache = precompute(spec, events; ntasks = 1)
    work = [Workspace(spec)]
    out = zeros(length(cache))
    reference = unpolarized_intensity.(Ref(model), points)
    mismatch = maximum(abs, intensities!(out, spec, coeffs, cache, work) ./ reference .- 1)

    per_event(trial) = round(median(trial).time / length(events); digits = 1)
    bytes(cache) = sum(sizeof, (cache.masses2, cache.form_factors, cache.wigner)) ÷ length(cache)
    compact = precompute(spec, events; T = Float32, ntasks = 1)
    reference_trial = @benchmark sum(p -> unpolarized_intensity($model, p), $points)
    lowered_trial = @benchmark intensities!($out, $spec, $coeffs, $cache, $work)
    compact_trial = @benchmark intensities!($out, $spec, $coeffs, $compact, $work)
    lineshapes = @benchmark foreach(
        i -> CascadeDecays._evaluate_blocks!($(work[1].factors), $(coeffs.blocks), view($(cache.masses2), :, i)),
        1:length($cache),
    )
    setup = @benchmark precompute($spec, $events; ntasks = 1)
    once = @benchmark prepare($spec, $model)

    println("\n", label, ": ", spec)
    println("  largest relative difference   ", mismatch)
    println("  existing path                 ", per_event(reference_trial), " ns/event, ", reference_trial.memory ÷ length(events), " bytes allocated/event")
    println("  lowered, Float64 cache        ", per_event(lowered_trial), " ns/event, ", lowered_trial.memory, " bytes allocated in total")
    println("  lowered, Float32 cache        ", per_event(compact_trial), " ns/event, ", compact_trial.memory, " bytes allocated in total")
    println("  of which lineshapes           ", per_event(lineshapes), " ns/event")
    println("  precompute, one task          ", per_event(setup), " ns/event")
    println("  prepare                       ", round(median(once).time / 1.0e3; digits = 1), " μs")
    println("  cache size                    ", bytes(cache), " bytes/event in Float64, ", bytes(compact), " in Float32")
    return nothing
end

events = [Tuple(rand(rng, generator).momenta) for _ in 1:1000]
benchmark_lowered("8 chains", model, events)

# Every LS combination of one resonance pair: these chains share their lineshapes.
extra_propagators = (
    (1, 4) => Propagator(jp"3/2-", bw(1.5195, 0.0156, mp, mK, 2)),
    (2, 3) => Propagator(jp"3/2+", bw(1.6, 0.15, mp, mK, 0)),
)
extra = Tuple(all_ls_decay_chains(t_L1, quantum, extra_propagators))
all_chains = (chains..., extra...)
extended = CascadeDecay(all_chains, t_KK; couplings = ntuple(i -> complex(1.0 / i, 0.3), length(all_chains)))
benchmark_lowered("$(length(all_chains)) chains", extended, events)
