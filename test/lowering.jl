import CascadeDecays: lower, precompute, prepare, intensity, intensities!, lowered_amplitude,
    Workspace, depends_on_parameters, lineshape_group, evaluate_group
using ThreeBodyDecays: ParityRecoupling, NoFormFactor

# ---------- payloads for the extension points ----------

struct FloatedRadius{L}
    d::Float64
end
(ff::FloatedRadius{L})(m0², m1², m2²) where {L} = BlattWeisskopf{L}(ff.d)(m0², m1², m2²)
CascadeDecays.depends_on_parameters(::FloatedRadius) = true

struct ComplexFormFactor end
(::ComplexFormFactor)(m0², m1², m2²) = cis(m1² - m2²)

# A two-channel shape (1 - i V ρ) A = P with an energy-dependent 2x2 solve
struct TwoChannel
    m::Float64
    g::Vector{Float64} # a separately built copy must still be recognized
end
struct TwoChannelComponent
    shape::TwoChannel
    channel::Int
end
const SOLVES = Ref(0)
function CascadeDecays.evaluate_group(shape::TwoChannel, σ)
    SOLVES[] += 1
    (; m, g) = shape
    v = SVector(g[1], g[2])
    D = SMatrix{2, 2, ComplexF64}(1, 0, 0, 1) - 1im * (v * v') * sqrt(σ) / (m^2 - σ)
    return D \ v
end
CascadeDecays.lineshape_group(ls::TwoChannelComponent) = (ls.shape, ls.channel)
(ls::TwoChannelComponent)(σ) = evaluate_group(ls.shape, σ)[ls.channel]

# ---------- models ----------

# Reproducible momenta of a moving parent. The amplitude does not need a fixed parent mass.
function _lowering_events(masses, n)
    component(i, k, c) = 0.9 * sin(12.9898 * i + 78.233 * k + 37.719 * c)
    return map(1:n) do i
        ntuple(length(masses)) do k
            p = ntuple(c -> component(i, k, c), 3)
            FourVector(p...; E = sqrt(masses[k]^2 + sum(abs2, p)))
        end
    end
end

_bw(m, Γ, l) = BreitWigner(; m, Γ, ma = 0.3, mb = 0.3, l, d = 1.5)

function _with_form_factors(topology, quantum, propagators; FF = L -> BlattWeisskopf{L}(1.5))
    specs = minimal_vertex_couplings(topology, quantum, propagators)
    vertices = map(specs) do (address, ls)
        address => Vertex(RecouplingLS(ls), FF(div(ls[1], 2)))
    end
    return DecayChain(topology, quantum.spins; propagators, vertices)
end

_couplings(n) = ntuple(i -> cis(1.3 * i) / sqrt(i), n)

# spin-0 parent, four final particles, mixed lineshapes, several LS of one resonance
function _scalar_parent_model()
    quantum = SystemSpinParities("1/2+", "1/2+", "0-", "0-"; jp0 = "0+")
    t1 = DecayTopology(((1, 2), (3, 4)))
    t2 = DecayTopology(((1, 4), (2, 3)))
    t3 = DecayTopology((((1, 4), 3), 2))
    one_ = ConstantLineshape(1.0 + 0.0im)
    flatte = Flatte(; m = 0.98, gsq1 = 0.2, ma1 = 0.5, mb1 = 0.5, gsq2 = 0.1, ma2 = 0.14, mb2 = 0.55)
    chains = (
        _with_form_factors(t1, quantum, ((1, 2) => Propagator(jp"0+", one_), (3, 4) => Propagator(jp"1-", _bw(1.02, 0.02, 1)))),
        _with_form_factors(t1, quantum, ((1, 2) => Propagator(jp"1-", ConstantLineshape(0.5)), (3, 4) => Propagator(jp"0+", flatte))),
        _with_form_factors(t2, quantum, ((1, 4) => Propagator(jp"3/2-", _bw(1.52, 0.02, 2)), (2, 3) => Propagator(jp"1/2-", one_))),
        _with_form_factors(
            t3, quantum,
            ((1, 4) => Propagator(jp"3/2-", _bw(1.52, 0.02, 2)), ((1, 4), 3) => Propagator(jp"1/2+", _bw(2.1, 0.2, 1))),
        ),
        all_ls_decay_chains(
            t2, quantum,
            ((1, 4) => Propagator(jp"3/2-", _bw(1.52, 0.02, 2)), (2, 3) => Propagator(jp"1/2+", _bw(1.6, 0.15, 0))),
        )...,
    )
    cascade = CascadeDecay(chains, t1; couplings = _couplings(length(chains)))
    task = KinematicTask((t1, t2, t3); reference_topology = t1, wigner_finals = (1, 2))
    return cascade, task, _lowering_events((0.94, 0.94, 0.49, 0.49), 40)
end

# spin-3/2 parent and a spin-1 final particle, which is also particle 2 of a vertex
function _spinful_model()
    quantum = SystemSpinParities("1-", "1/2+", "0-", "0-"; jp0 = "3/2-")
    t1 = DecayTopology((((1, 3), 4), 2))
    t2 = DecayTopology(((2, 4), (3, 1)))
    t3 = DecayTopology(((4, (2, 1)), 3))
    chains = (
        all_ls_decay_chains(
            t1, quantum,
            ((1, 3) => Propagator(jp"1+", _bw(1.3, 0.2, 0)), ((1, 3), 4) => Propagator(jp"2-", _bw(1.8, 0.2, 1))),
        )...,
        all_ls_decay_chains(
            t2, quantum,
            ((2, 4) => Propagator(jp"5/2+", _bw(1.7, 0.1, 3)), (3, 1) => Propagator(jp"1+", _bw(1.3, 0.2, 0))),
        )...,
        _with_form_factors(
            t3, quantum,
            ((2, 1) => Propagator(jp"3/2+", _bw(2.0, 0.1, 1)), (4, (2, 1)) => Propagator(jp"1/2-", _bw(2.4, 0.3, 0))),
        ),
    )
    cascade = CascadeDecay(chains, t1; couplings = _couplings(length(chains)))
    task = KinematicTask((t1, t2, t3); reference_topology = t1, wigner_finals = (1, 2, 3, 4))
    return cascade, task, _lowering_events((0.78, 0.94, 0.49, 0.14), 25)
end

# three-body spin-1/2 parent; `form_factor(L)` for both vertices
function _three_body_chain(address, lineshape; jp = jp"3/2-", form_factor = L -> BlattWeisskopf{L}(1.5))
    quantum = SystemSpinParities("1/2+", "0-", "0-"; jp0 = "1/2+")
    topology = DecayTopology((address, only(setdiff(1:3, address))))
    return _with_form_factors(topology, quantum, (address => Propagator(jp, lineshape),); FF = form_factor)
end

function _three_body_setup(chains; couplings = _couplings(length(chains)))
    reference = DecayTopology(((1, 2), 3))
    topologies = Tuple(unique((reference, (chain.topology for chain in chains)...)))
    task = KinematicTask(topologies; reference_topology = reference, wigner_finals = (1,))
    return CascadeDecay(chains, reference; couplings), task, _lowering_events((0.94, 0.49, 0.14), 20)
end

# Largest relative differences of intensities and amplitudes to the reference path
function _lowering_mismatch(cascade, task, events; spec = lower(cascade, task), T = Float64)
    points = [KinematicPoint(task, objs) for objs in events]
    cache = precompute(spec, points; T)
    coeffs = prepare(spec, cascade)
    out = intensities!(zeros(length(events)), spec, coeffs, cache)
    reference = [unpolarized_intensity(cascade, point) for point in points]
    amplitudes = maximum(eachindex(points)) do i
        A = amplitude(cascade, points[i])
        B = lowered_amplitude(spec, coeffs, cache, i)
        size(A) == size(B) || return Inf
        maximum(abs, A .- B) / sqrt(reference[i])
    end
    return maximum(abs, out ./ reference .- 1), amplitudes
end

_rechain(chain; propagators = chain.propagators, vertices = chain.vertices) =
    DecayChain(chain.topology, propagators, vertices, chain.propagating_line_inds, chain.line_two_js)
_recouple(cascade, couplings) = CascadeDecay(cascade.chains, cascade.reference_topology; couplings)

@testset "Lowering: agreement with the reference" begin
    for (cascade, task, events) in (_scalar_parent_model(), _spinful_model())
        @test all(<(1.0e-12), _lowering_mismatch(cascade, task, events))
        # each chain alone, so that a wrong chain cannot hide in the sum
        for i in 1:length(cascade)
            alone = _recouple(cascade, ntuple(j -> complex(Float64(i == j)), length(cascade)))
            @test all(<(1.0e-12), _lowering_mismatch(alone, task, events[1:5]))
        end
    end
    cascade, task, events = _scalar_parent_model()
    spec = lower(cascade, task)
    @test length(spec.layout.topologies) == 3
    @test sum(top -> length(top.signatures), spec.layout.topologies) == 4
    # the resonance on (1, 4) is one lineshape in two topologies
    @test length(spec.layout.factors) == 5
    @test occursin("LoweredModel", sprint(show, spec))

    # a parent at rest uses other instruction programs
    σs = x2σs([0.45, 0.35], ThreeBodyMasses(0.94, 0.49, 0.14; m0 = 2.5); k = 3)
    at_rest = Tuple(
        FourVector(p[1], p[2], p[3]; E = p[4])
            for p in aligned_four_vectors(σs, ThreeBodyMasses(0.94, 0.49, 0.14; m0 = 2.5); k = 3)
    )
    chains = (_three_body_chain((1, 2), _bw(1.5, 0.1, 2)), _three_body_chain((3, 1), _bw(1.4, 0.1, 1)))
    cascade, task, events = _three_body_setup(chains)
    @test all(<(1.0e-12), _lowering_mismatch(cascade, task, [at_rest]))
    # without alignment
    unaligned = KinematicTask(task.topologies; task.reference_topology)
    @test all(<(1.0e-12), _lowering_mismatch(cascade, unaligned, events))
end

@testset "Lowering: couplings and interference" begin
    cascade, task, events = _spinful_model()
    spec = lower(cascade, task)
    cache = precompute(spec, events) # from four-vectors
    points = [KinematicPoint(task, objs) for objs in events]
    matches(model) = all(
        isapprox(intensity(spec, prepare(spec, model), cache, i), unpolarized_intensity(model, points[i]); rtol = 1.0e-12)
            for i in eachindex(points)
    )
    # B -> iB for the second half of the chains changes the interference only
    n = length(cascade)
    turned = _recouple(cascade, ntuple(i -> cascade.couplings[i] * (2i > n ? 1im : 1), n))
    @test matches(turned)
    @test !isapprox(unpolarized_intensity(turned, points[1]), unpolarized_intensity(cascade, points[1]); rtol = 1.0e-3)

    # zero couplings change no structure, and the model can be lowered at zero
    zeroed = _recouple(cascade, ntuple(i -> i == 1 ? 0.0im : cascade.couplings[i], n))
    @test matches(zeroed)
    from_zero = lower(zeroed, task)
    @test from_zero.layout.term_factors == spec.layout.term_factors
    @test from_zero.chain_vectors == spec.chain_vectors
    @test all(<(1.0e-12), _lowering_mismatch(cascade, task, events[1:3]; spec = from_zero))

    # term vectors are linear in the couplings with the stored unit vectors
    coeffs = prepare(spec, zeroed)
    term = spec.layout.chain_term[1]
    @test iszero(coeffs.couplings[1])
    @test spec.layout.term_class[term] == 0
    @test any(!iszero, coeffs.chain_vectors[spec.layout.chain_offset[1] .+ (1:length(spec.layout.topologies[1].signatures[1].slots))])
end

@testset "Lowering: which lineshapes are shared" begin
    model(m1, m2; Γ = 0.1) = _three_body_setup((_three_body_chain((1, 2), _bw(m1, Γ, 2)), _three_body_chain((1, 2), _bw(m2, Γ, 2))))
    cascade, task, events = model(1.5, 1.5)
    moved = first(model(1.5, 1.7))
    merged = lower(cascade, task)
    @test length(merged.layout.factors) == 1
    @test all(<(1.0e-12), _lowering_mismatch(first(model(1.6, 1.6)), task, events; spec = merged))
    @test_throws "merged by `lower`" prepare(merged, moved)

    generic = lower(cascade, task; sharing = first(model(1.51, 1.53)))
    labelled = lower(cascade, task; lineshape_labels = [(:a,), (:b,)])
    for spec in (generic, labelled)
        @test length(spec.layout.factors) == 2
        @test all(<(1.0e-12), _lowering_mismatch(cascade, task, events; spec))
        @test all(<(1.0e-12), _lowering_mismatch(moved, task, events; spec))
    end
    same_label = lower(moved, task; lineshape_labels = [(:a,), (:a,)])
    @test length(same_label.layout.factors) == 1
    @test_throws "merged by `lower`" prepare(same_label, moved)
    @test_throws ArgumentError lower(cascade, task; lineshape_labels = [(:a,)])

    # constants are coefficients: their value may change, their place may not
    constant(value) = first(_three_body_setup((_three_body_chain((1, 2), ConstantLineshape(value)),)))
    spec = lower(constant(1.0), task)
    @test isempty(spec.layout.factors)
    @test all(<(1.0e-12), _lowering_mismatch(constant(0.3 - 2.0im), task, events; spec))
    @test_throws ArgumentError prepare(spec, first(_three_body_setup((_three_body_chain((1, 2), _bw(1.5, 0.1, 2)),))))
end

@testset "Lowering: form factors" begin
    model(form_factor) = _three_body_setup(
        (
            _three_body_chain((1, 2), _bw(1.5, 0.1, 2); form_factor),
            _three_body_chain((3, 1), _bw(1.2, 0.1, 1); jp = jp"1/2+", form_factor),
        )
    )
    fixed(d) = L -> BlattWeisskopf{L}(d)
    floated(d) = L -> FloatedRadius{L}(d)
    cascade, task, events = model(fixed(1.5))
    spec = lower(cascade, task)
    @test_throws "depends_on_parameters" prepare(spec, first(model(fixed(2.0))))

    spec = lower(first(model(floated(1.5))), task)
    @test isempty(spec.layout.form_factor_classes)
    @test all(<(1.0e-12), _lowering_mismatch(first(model(floated(2.0))), task, events; spec))
    @test all(<(1.0e-12), _lowering_mismatch(first(model(L -> NoFormFactor())), task, events))
    @test all(<(1.0e-12), _lowering_mismatch(first(model(L -> ComplexFormFactor())), task, events))
end

@testset "Lowering: recouplings" begin
    chain = _three_body_chain((1, 2), _bw(1.5, 0.1, 2))
    with_h(h) = first(_three_body_setup((_rechain(chain; vertices = (Vertex(h), chain.vertices[2])),)))
    cascade, task, events = _three_body_setup((chain,))
    spec = lower(with_h(ParityRecoupling(1, 0, '+')), task)
    for h in (ParityRecoupling(1, 0, '+'), ParityRecoupling(1, 0, '-'), NoRecoupling(1, 0))
        @test all(<(1.0e-12), _lowering_mismatch(with_h(h), task, events; spec))
    end
end

@testset "Lowering: coupled channels are solved once" begin
    shape(m) = TwoChannel(m, [0.7, 0.4])
    function model(m)
        chains = map((1, 2, 1)) do channel
            _three_body_chain((1, 2), TwoChannelComponent(shape(m), channel); jp = channel == 1 ? jp"1/2-" : jp"3/2-")
        end
        other = _three_body_chain((1, 3), TwoChannelComponent(shape(m), 2))
        return _three_body_setup((chains..., other))
    end
    cascade, task, events = model(1.6)
    spec = lower(cascade, task)
    @test spec.layout.ngroups == 2 # one per invariant mass
    @test length(spec.layout.factors) == 3
    cache = precompute(spec, events)
    coeffs = prepare(spec, cascade)
    SOLVES[] = 0
    intensity(spec, coeffs, cache, 1)
    @test SOLVES[] == 2
    @test all(<(1.0e-12), _lowering_mismatch(cascade, task, events; spec))
    @test all(<(1.0e-12), _lowering_mismatch(first(model(1.7)), task, events; spec))
end

@testset "Lowering: storage, tasks and allocations" begin
    for (cascade, task, events) in (_scalar_parent_model(), _spinful_model())
        spec = lower(cascade, task)
        coeffs = prepare(spec, cascade)
        events = repeat(events, 8) # several batches
        cache = precompute(spec, events; ntasks = 1)
        threaded = precompute(spec, events; ntasks = 4)
        @test cache.wigner == threaded.wigner
        @test cache.masses2 == threaded.masses2
        @test cache.form_factors == threaded.form_factors

        one_task, four_tasks = zeros(length(cache)), zeros(length(cache))
        work = [Workspace(spec)]
        intensities!(one_task, spec, coeffs, cache, work)
        intensities!(four_tasks, spec, coeffs, cache, [Workspace(spec) for _ in 1:4])
        @test one_task == four_tasks
        allocated(out, spec, coeffs, cache, work) = @allocated intensities!(out, spec, coeffs, cache, work)
        allocated(one_task, spec, coeffs, cache, work)
        @test allocated(one_task, spec, coeffs, cache, work) == 0

        compact = precompute(spec, events; T = Float32)
        @test eltype(compact.masses2) == Float64
        @test eltype(compact.wigner) == ComplexF32
        single = intensities!(similar(one_task), spec, coeffs, compact)
        @test single ≈ one_task rtol = 1.0e-5
        @test single != one_task
    end
end

@testset "Lowering: rejected input" begin
    chain = _three_body_chain((1, 2), _bw(1.5, 0.1, 2))
    cascade, task, events = _three_body_setup((chain, _three_body_chain((3, 1), _bw(1.4, 0.1, 1))))
    spec = lower(cascade, task)
    coeffs, cache = prepare(spec, cascade), precompute(spec, events)

    custom = CascadeDecay((_rechain(chain; vertices = (TestVertex(:a), chain.vertices[2])),), chain.topology)
    @test_throws "Lowering needs a `Vertex`" lower(custom, task)
    @test_throws ArgumentError lower(cascade, KinematicTask((chain.topology,)))
    @test_throws ArgumentError prepare(spec, cascade[1])
    @test_throws ArgumentError prepare(spec, cascade[[2, 1]])
    @test_throws BoundsError intensity(spec, coeffs, cache, 0)
    @test_throws BoundsError intensity(spec, coeffs, cache, length(events) + 1)
    @test_throws DimensionMismatch intensities!(zeros(2), spec, coeffs, cache)
    @test_throws ArgumentError intensity(lower(cascade, task), coeffs, cache, 1)
    unaligned = KinematicTask(task.topologies; task.reference_topology)
    @test_throws ArgumentError precompute(spec, [KinematicPoint(unaligned, events[1])])
    @test isempty(intensities!(Float64[], spec, coeffs, precompute(spec, events[1:0])))
end
