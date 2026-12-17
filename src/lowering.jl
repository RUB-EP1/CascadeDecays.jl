# Factorized evaluation of a `CascadeDecay` for repeated calls on the same events.
#
#   spec   = lower(cascade, task)              structure only, once per model
#   cache  = precompute(spec, events)          event only, once per sample
#   coeffs = prepare(spec, cascade_at_θ)       parameters only, once per call
#   intensities!(out, spec, coeffs, cache)     both, per event and per call
#
# The amplitude is a chain of small linear maps. `t` runs over terms, `g` over
# angular signatures `(topology, line_two_js)`, and `s` over helicity slots:
#
#   V_t[s]         = Σ_{i in t} w_i B_i[s]                      prepare
#   G_g[s]         = Σ_{t in g} (Π_u L_u) ff_t V_t[s]           lineshapes
#   K[finals, Δ]  += G_g[s] Π_{v ≠ root} conj(D_v)              all g of a topology
#   A             += K rotated along the root and final axes    all topologies
#
# `B_i` is the unit-coupling vector of chain `i`, and `w_i` its coupling times
# its constant lineshapes. The root D function and the alignment matrices act
# on one axis each and have the same form, so they share one kernel.

# ---------- extension points ----------

"""
    depends_on_parameters(form_factor)

Tell [`lower`](@ref) whether a vertex form factor changes between calls. The
default is `false`: the form factor is evaluated once per event in
[`precompute`](@ref). Return `true` for types with floated parameters, such as
a fitted radius. They are then evaluated per event and per call.
"""
depends_on_parameters(form_factor) = false

"""
    lineshape_group(lineshape)

Return `nothing` (default) for a standalone lineshape, or `(group, component)`
for one component of a coupled-channel shape. Lineshapes with the same `group`
and the same invariant mass share one call of [`evaluate_group`](@ref) per event,
and each reads its own `component::Integer` from the result.
"""
lineshape_group(lineshape) = nothing

"""
    evaluate_group(group, σ)

Evaluate all components of a `group` returned by [`lineshape_group`](@ref). The
result is indexed by component. Return an isbits container (for instance an
`SVector`) to keep the event loop free of allocations.
"""
function evaluate_group end

# ---------- structure ----------

# Address of a payload in a cascade: the form factor of a vertex or a propagator
struct PayloadRef
    chain::Int
    is_vertex::Bool
    position::Int
end

_payload(cascade::CascadeDecay, ref::PayloadRef) = ref.is_vertex ?
    cascade.chains[ref.chain].vertices[ref.position].ff :
    cascade.chains[ref.chain].propagators[ref.position]

_describe(ref::PayloadRef) = string(
    ref.is_vertex ? "form factor of vertex " : "propagator ", ref.position, " of chain ", ref.chain,
)

# One distinct function of the event invariants. All `members` are the same function.
struct SharedPayload
    members::Vector{PayloadRef}
    masses2::Vector{Int}
    group::Int # 0: standalone
end

# One entry of conj(D^j_{mn}), at a vertex or in the alignment of a final particle
struct WignerEntry
    topology::Int
    is_vertex::Bool
    position::Int
    two_j::Int
    two_m::Int
    two_n::Int
end

# out[.., n, ..] = Σ_m in[.., m, ..] R[m, n], with R at wigner[offset + m + dim * (n - 1)]
struct AxisRotation
    stride::Int
    dim::Int
    offset::Int
end

struct AngularSignature
    two_js::Vector{Int}
    slots::Vector{Vector{Int}}  # doubled helicity of every line; 0 for the root
    wigner::Matrix{Int}         # cached D entries to multiply, one column per slot
    output::Vector{Int}         # linear index in (finals..., Δ_root)
    terms::UnitRange{Int}
end

struct LoweredTopology
    task_slot::Int
    signatures::Vector{AngularSignature}
    rotations::Vector{AxisRotation}
end

struct LoweredLayout
    external_size::Vector{Int}
    topologies::Vector{LoweredTopology}
    masses2::Vector{Tuple{Int, Int}}            # (task slot, line)
    wigner::Vector{WignerEntry}
    form_factors::Vector{SharedPayload}         # event only
    form_factor_classes::Vector{Vector{Int}}    # products of them
    factors::Vector{SharedPayload}              # evaluated per call
    ngroups::Int
    term_factors::Vector{Vector{Int}}
    term_class::Vector{Int}                     # 0: no form factor
    term_offset::Vector{Int}
    chain_term::Vector{Int}
    chain_offset::Vector{Int}
    chain_signature::Vector{Tuple{Int, Int}}    # (topology, signature) index
end

"""
    LoweredModel

Structure of a [`CascadeDecay`](@ref) in factorized form, built by [`lower`](@ref).
It does not depend on parameter values.
"""
struct LoweredModel{F <: Tuple}
    # Boxed on purpose. Both are large isbits structs, and code that copies or
    # compares them inline takes minutes to compile. The event loop uses neither.
    template::CascadeDecay
    task::KinematicTask
    layout::LoweredLayout
    form_factors::F
    chain_vectors::Vector{ComplexF64}
end

function Base.show(io::IO, spec::LoweredModel)
    layout = spec.layout
    signatures = sum(top -> length(top.signatures), layout.topologies)
    return print(
        io, "LoweredModel: ", length(spec.template), " chains, ",
        length(layout.term_factors), " terms, ", signatures, " angular signatures, ",
        length(layout.topologies), " topologies, ", length(layout.factors), " lineshapes",
    )
end

# Equality of payloads by content. Arrays are compared elementwise, so equal
# lineshapes built separately match. Other mutable objects match by identity.
function _same_payload(a, b)
    a === b && return true
    typeof(a) == typeof(b) || return false
    a isa Number && return isequal(a, b)
    if a isa AbstractArray
        return axes(a) == axes(b) && all(i -> _same_payload(a[i], b[i]), eachindex(a, b))
    end
    (ismutable(a) || fieldcount(typeof(a)) == 0) && return false
    return all(k -> _same_payload(getfield(a, k), getfield(b, k)), 1:fieldcount(typeof(a)))
end

_index!(list::Vector, item) = something(findfirst(==(item), list), 0) |>
    (i -> i == 0 ? (push!(list, item); length(list)) : i)

function _check_lowerable(cascade::CascadeDecay, task::KinematicTask)
    task.reference_topology == cascade.reference_topology ||
        throw(ArgumentError("task reference_topology must match cascade reference_topology"))
    for (i, chain) in enumerate(cascade.chains)
        chain.topology in task.topologies ||
            throw(ArgumentError("the topology of chain $i is not part of the kinematic task"))
        for (v, vertex) in enumerate(chain.vertices)
            vertex isa Vertex || throw(
                ArgumentError(
                    "vertex $v of chain $i is a $(typeof(vertex)). Lowering needs a `Vertex`, " *
                        "whose recoupling and form factor can be evaluated separately",
                )
            )
        end
    end
    return nothing
end

# Everything `lower` fixed except sharing, which `prepare` checks per payload.
function _check_same_structure(template::CascadeDecay, cascade::CascadeDecay)
    length(cascade) == length(template) ||
        throw(ArgumentError("expected $(length(template)) chains, got $(length(cascade))"))
    cascade.reference_topology == template.reference_topology ||
        throw(ArgumentError("reference_topology differs from the lowered model"))
    for (i, (a, b)) in enumerate(zip(template.chains, cascade.chains))
        a.topology == b.topology && line_two_js(a) == line_two_js(b) &&
            propagating_line_inds(a) == propagating_line_inds(b) &&
            all(vertex -> vertex isa Vertex, b.vertices) ||
            throw(ArgumentError("topology, spins or vertices of chain $i differ from the lowered model"))
        map(P -> P isa ConstantLineshape, a.propagators) == map(P -> P isa ConstantLineshape, b.propagators) ||
            throw(ArgumentError("chain $i has its constant lineshapes on other lines than the lowered model"))
    end
    return nothing
end

# Helicities of every line with |λ1 - λ2| <= j0 at each vertex. The root
# helicity only enters the root D function, so it is not part of a slot.
function _helicity_slots(chain::DecayChain)
    two_js = line_two_js(chain)
    root = root_line_ind(chain)
    lines = [vertex_line_inds(chain, v) for v in 1:nvertices(chain)]
    for (l0, l1, l2) in lines
        iseven(two_js[l0] + two_js[l1] + two_js[l2]) ||
            throw(ArgumentError("spins at a vertex mix integer and half-integer total"))
    end
    # add one line at a time: `Iterators.product` over many lines compiles very slowly
    slots = [Int[]]
    for line in 1:nlines(chain)
        range = line == root ? (0:2:0) : _helicity_range(two_js[line])
        slots = [[two_λs; two_λ] for two_λ in range for two_λs in slots]
    end
    allowed(two_λs) = all(((l0, l1, l2),) -> abs(two_λs[l1] - two_λs[l2]) <= two_js[l0], lines)
    return filter(allowed, slots)
end

# Unit-coupling vector: spin normalization, particle-2 phases and recouplings.
function _chain_vector!(out::AbstractVector, chain::DecayChain, slots)
    norm = prod(two_j -> sqrt(two_j + 1), propagator_two_js(chain); init = 1.0)
    for (s, two_λs) in enumerate(slots)
        value = complex(norm)
        for (v, vertex) in enumerate(chain.vertices)
            _, l1, l2 = vertex_line_inds(chain, v)
            spins = vertex_spins(chain, v)
            value *= _particle_two_phase(spins[3], two_λs[l2]) *
                ThreeBodyDecays.amplitude(vertex.h, (two_λs[l1], two_λs[l2]), spins)
        end
        out[s] = value
    end
    return out
end

function _lower_signature(chain::DecayChain, task_slot::Int, wigner::Vector{WignerEntry}, terms)
    two_js = line_two_js(chain)
    root = root_line_ind(chain)
    slots = _helicity_slots(chain)
    isempty(slots) && throw(ArgumentError("a chain has no allowed helicity combination"))
    lines = [(v, vertex_line_inds(chain, v)) for v in 1:nvertices(chain)]
    # a spin-0 parent has D = 1, and the root D is applied to the whole topology
    rotating = [(v, ls) for (v, ls) in lines if ls[1] != root && two_js[ls[1]] > 0]
    entries = Matrix{Int}(undef, length(rotating), length(slots))
    for (s, two_λs) in enumerate(slots), (k, (v, (l0, l1, l2))) in enumerate(rotating)
        entry = WignerEntry(task_slot, true, v, two_js[l0], two_λs[l0], two_λs[l1] - two_λs[l2])
        entries[k, s] = _index!(wigner, entry)
    end
    _, (_, r1, r2) = only(filter(((v, ls),) -> ls[1] == root, lines))
    finals = final_line_inds(chain)
    external = LinearIndices(Tuple(_external_two_js(chain)) .+ 1)
    output = map(slots) do two_λs
        indices = (_helicity_index.(two_λs[finals], two_js[finals])...,)
        external[indices..., _helicity_index(two_λs[r1] - two_λs[r2], two_js[root])]
    end
    return AngularSignature(collect(Int, two_js), slots, entries, output, terms)
end

# Rotations that take (finals..., Δ_root) of one topology to the aligned amplitude.
function _lower_rotations(chain::DecayChain, task::KinematicTask, task_slot::Int, wigner::Vector{WignerEntry})
    external_two_js = _external_two_js(chain)
    dims = external_two_js .+ 1
    strides = cumprod((1, dims...))
    rotations = AxisRotation[]
    two_j0 = last(external_two_js)
    if two_j0 > 0
        root_vertex = consumed_by(chain.topology, root_line_ind(chain))
        push!(rotations, AxisRotation(strides[length(dims)], two_j0 + 1, length(wigner)))
        for two_λ0 in _helicity_range(two_j0), two_Δ in _helicity_range(two_j0)
            push!(wigner, WignerEntry(task_slot, true, root_vertex, two_j0, two_λ0, two_Δ))
        end
    end
    for (final, (path_ref, path)) in zip(task.wigner_finals, task.programs[task_slot].alignment_paths)
        two_j = external_two_js[final]
        (two_j == 0 || path_ref == path) && continue
        push!(rotations, AxisRotation(strides[final], two_j + 1, length(wigner)))
        for two_n in _helicity_range(two_j), two_m in _helicity_range(two_j)
            push!(wigner, WignerEntry(task_slot, false, final, two_j, two_m, two_n))
        end
    end
    return rotations
end

function _label(labels, ref::PayloadRef)
    (isnothing(labels) || ref.is_vertex) && return nothing
    return labels[ref.chain][ref.position]
end

# Index of the distinct payload `ref` belongs to, and the group it is solved with.
function _shared_index!(shared, groups, @nospecialize(sharing), labels, ref::PayloadRef, masses2)
    payload = _payload(sharing, ref)
    label = _label(labels, ref)
    for (i, other) in enumerate(shared)
        other.masses2 == masses2 || continue
        other_label = _label(labels, first(other.members))
        same = isnothing(label) && isnothing(other_label) ?
            _same_payload(payload, _payload(sharing, first(other.members))) :
            isequal(label, other_label)
        same && (push!(other.members, ref); return i)
    end
    grouped = lineshape_group(payload)
    group = 0
    if !isnothing(grouped)
        found = findfirst(((g, m),) -> m == masses2 && _same_payload(g, grouped[1]), groups)
        isnothing(found) && push!(groups, (grouped[1], masses2))
        group = something(found, length(groups))
    end
    push!(shared, SharedPayload([ref], masses2, group))
    return length(shared)
end

# Distinct payloads found so far, and the invariants they are functions of
struct CollectedPayloads
    descendants::Vector{Vector{Int}}
    masses2::Vector{Tuple{Int, Int}}
    form_factors::Vector{SharedPayload}
    classes::Vector{Vector{Int}}
    factors::Vector{SharedPayload}
    groups::Vector{Any}
end
CollectedPayloads() = CollectedPayloads(
    Vector{Int}[], Tuple{Int, Int}[], SharedPayload[], Vector{Int}[], SharedPayload[], Any[],
)

# The same final particles have the same invariant mass in every topology
function _mass_index!(collected, topology, task_slot, line)
    i = _index!(collected.descendants, collect(Int, final_descendants(topology, line)))
    i > length(collected.masses2) && push!(collected.masses2, (task_slot, line))
    return i
end

# Chains with equal keys differ by a parameter-only vector: they form one term.
function _collect_chain!(
        collected::CollectedPayloads, i::Int, chain::DecayChain,
        @nospecialize(task::KinematicTask), @nospecialize(cascade::CascadeDecay),
        @nospecialize(sharing::CascadeDecay), labels,
    )
    (; form_factors, classes, factors, groups) = collected
    task_slot = _topology_slot(task, chain.topology)::Int
    chain_factors, class = Int[], Int[]
    for (k, (payload, line)) in enumerate(zip(chain.propagators, propagating_line_inds(chain)))
        payload isa ConstantLineshape && continue
        σ = [_mass_index!(collected, chain.topology, task_slot, line)]
        ref = PayloadRef(i, false, k)
        push!(chain_factors, _shared_index!(factors, groups, sharing, labels, ref, σ))
    end
    for (v, vertex) in enumerate(chain.vertices)
        vertex.ff isa ThreeBodyDecays.NoFormFactor && continue
        m2 = [_mass_index!(collected, chain.topology, task_slot, line) for line in vertex_line_inds(chain, v)]
        ref = PayloadRef(i, true, v)
        if depends_on_parameters(vertex.ff)
            push!(chain_factors, _shared_index!(factors, groups, sharing, nothing, ref, m2))
        else
            push!(class, _shared_index!(form_factors, Any[], cascade, nothing, ref, m2))
        end
    end
    class_index = isempty(class) ? 0 : _index!(classes, sort!(class))
    return (task_slot, collect(Int, line_two_js(chain)), sort!(chain_factors), class_index)
end

"""
    lower(cascade, task; sharing = cascade, lineshape_labels = nothing)

Extract the factorized structure of `cascade` for events described by `task`.
Chains are grouped by angular signature (topology and line spins), and equal
lineshapes on the same invariant mass are evaluated once.

The structure does not depend on couplings, and it stays valid while the
parameters move as long as merged lineshapes stay equal. Two resonances that
merely start with the same mass and width would be merged by accident. Pass as
`sharing` the same model built at a generic parameter point to detect what is
really shared. Alternatively, set `lineshape_labels` to one tuple of labels per
chain, one label per propagator in the order of `chain.propagators`. Labelled
lineshapes are merged if and only if their labels are equal. [`prepare`](@ref)
throws if merged lineshapes differ.

Continue with [`precompute`](@ref) for the events, [`prepare`](@ref) for the
parameters and [`intensities!`](@ref) for the result. These companions are not
exported; see [Repeated evaluation on the same events](@ref lowered_evaluation).

Each vertex must be a [`Vertex`](@ref). Form factors are cached with the events
unless [`depends_on_parameters`](@ref) returns `true` for them.
"""
function lower(
        cascade::CascadeDecay,
        task::KinematicTask;
        sharing::CascadeDecay = cascade,
        lineshape_labels = nothing,
    )
    _check_lowerable(cascade, task)
    _check_same_structure(cascade, sharing)
    if !isnothing(lineshape_labels)
        length(lineshape_labels) == length(cascade) &&
            all(((labels, chain),) -> length(labels) == length(chain.propagators), zip(lineshape_labels, cascade.chains)) ||
            throw(ArgumentError("lineshape_labels must have one entry per propagator of every chain"))
    end

    collected = CollectedPayloads()
    keys = Tuple{Int, Vector{Int}, Vector{Int}, Int}[]
    for (i, chain) in enumerate(Any[cascade.chains...])
        push!(keys, _collect_chain!(collected, i, chain, task, cascade, sharing, lineshape_labels))
    end
    (; masses2, form_factors, factors, classes, groups) = collected

    wigner = WignerEntry[]
    topologies = LoweredTopology[]
    term_factors, term_class, term_offset = Vector{Int}[], Int[], Int[]
    chain_term, chain_signature = zeros(Int, length(cascade)), fill((0, 0), length(cascade))
    nvector = 0
    for task_slot in unique(first.(keys))
        signatures = AngularSignature[]
        of_topology = findall(key -> key[1] == task_slot, keys)
        for two_js in unique(key[2] for key in keys[of_topology])
            members = filter(i -> keys[i][2] == two_js, of_topology)
            terms = unique(keys[members])
            range = length(term_class) .+ eachindex(terms)
            signature = _lower_signature(cascade.chains[first(members)], task_slot, wigner, range)
            push!(signatures, signature)
            for (_, _, us, class) in terms
                push!(term_factors, us)
                push!(term_class, class)
                push!(term_offset, nvector)
                nvector += length(signature.slots)
            end
            for i in members
                chain_term[i] = range[findfirst(==(keys[i]), terms)]
                chain_signature[i] = (length(topologies) + 1, length(signatures))
            end
        end
        rotations = _lower_rotations(cascade.chains[first(of_topology)], task, task_slot, wigner)
        push!(topologies, LoweredTopology(task_slot, signatures, rotations))
    end

    nslots(i) = length(_signature(topologies, chain_signature[i]).slots)
    chain_offset = cumsum([0; map(nslots, 1:(length(cascade) - 1))])
    layout = LoweredLayout(
        collect(_external_two_js(cascade.chains[1]) .+ 1),
        topologies, masses2, wigner, form_factors, classes, factors, length(groups),
        term_factors, term_class, term_offset, chain_term, chain_offset, chain_signature,
    )
    return LoweredModel(
        cascade, task, layout,
        _payload_blocks([(_payload(cascade, ff.members[1]), ff.masses2, i) for (i, ff) in enumerate(form_factors)]),
        _chain_vectors(layout, cascade),
    )
end

_signature(topologies, (top, g)::Tuple{Int, Int}) = topologies[top].signatures[g]

function _chain_vectors(layout::LoweredLayout, cascade::CascadeDecay)
    lengths = map(key -> length(_signature(layout.topologies, key).slots), layout.chain_signature)
    out = zeros(ComplexF64, sum(lengths))
    for (i, chain) in enumerate(cascade.chains)
        slots = _signature(layout.topologies, layout.chain_signature[i]).slots
        _chain_vector!(view(out, layout.chain_offset[i] .+ eachindex(slots)), chain, slots)
    end
    return out
end

# ---------- statically dispatched payload calls ----------

# Payloads of one concrete type. A tuple of blocks is evaluated without dynamic dispatch.
struct PayloadBlock{P, N}
    payloads::Vector{P}
    masses2::Vector{NTuple{N, Int}}
    outputs::Vector{Int}
end

struct GroupBlock{G, N}
    groups::Vector{G}
    masses2::Vector{NTuple{N, Int}}
    outputs::Vector{Vector{Tuple{Int, Int}}} # (component, output)
end

# Items are (payload, masses2, output); outputs decide the type of block.
function _payload_blocks(items::Vector)
    key((payload, masses2, output)) = (typeof(payload), length(masses2), typeof(output))
    blocks = map(unique(map(key, items))) do (P, N, O)
        selected = filter(item -> key(item) == (P, N, O), items)
        Block = O == Int ? PayloadBlock{P, N} : GroupBlock{P, N}
        Block(P[item[1] for item in selected], [NTuple{N, Int}(item[2]) for item in selected], O[item[3] for item in selected])
    end
    return Tuple(blocks)
end

@inline _arguments(masses2, inds::NTuple{N, Int}) where {N} = map(i -> @inbounds(masses2[i]), inds)

_evaluate_blocks!(values, ::Tuple{}, masses2) = values
function _evaluate_blocks!(values, blocks::Tuple, masses2)
    _evaluate_block!(values, first(blocks), masses2)
    return _evaluate_blocks!(values, Base.tail(blocks), masses2)
end

function _evaluate_block!(values, block::PayloadBlock, masses2)
    @inbounds for k in eachindex(block.payloads, block.masses2, block.outputs)
        values[block.outputs[k]] = block.payloads[k](_arguments(masses2, block.masses2[k])...)
    end
    return values
end

function _evaluate_block!(values, block::GroupBlock, masses2)
    @inbounds for k in eachindex(block.groups, block.masses2, block.outputs)
        solved = evaluate_group(block.groups[k], _arguments(masses2, block.masses2[k])...)
        for (component, output) in block.outputs[k]
            values[output] = @inbounds(solved)[component]
        end
    end
    return values
end

# ---------- event only ----------

"""
    EventCache

Event-only part of a [`LoweredModel`](@ref) for a sample, built by
[`precompute`](@ref): invariant masses, form-factor products and Wigner D
entries, one column per event.
"""
struct EventCache{T, F}
    layout::LoweredLayout
    masses2::Matrix{Float64}
    form_factors::Matrix{F}
    wigner::Matrix{Complex{T}}
end

Base.length(cache::EventCache) = size(cache.masses2, 2)

# Kinematics of one event in concretely typed arrays, indexed by task slot
struct KinematicBuffer{S}
    masses2::Vector{Vector{Float64}}
    vertex_angles::Vector{Vector{WignerAngles}}
    alignments::Vector{Vector{WignerAngles}}
    form_factors::Vector{S}
end

function KinematicBuffer{S}(spec::LoweredModel) where {S}
    empties() = [WignerAngles[] for _ in spec.task.topologies]
    return KinematicBuffer{S}(
        [Float64[] for _ in spec.task.topologies], empties(), empties(),
        zeros(S, length(spec.layout.form_factors)),
    )
end

_fill_kinematics!(buffer, slot, ::Tuple{}, ::Tuple{}) = buffer
function _fill_kinematics!(buffer, slot, kinematics::Tuple, alignments::Tuple)
    x = first(kinematics)
    copyto!(resize!(buffer.masses2[slot], length(x.line_masses2)), x.line_masses2)
    angles = map(a -> (α = Float64(a.ϕ), cosβ = Float64(a.cosθ), γ = 0.0), x.vertex_angles)
    copyto!(resize!(buffer.vertex_angles[slot], length(angles)), angles)
    copyto!(resize!(buffer.alignments[slot], length(first(alignments))), first(alignments))
    return _fill_kinematics!(buffer, slot + 1, Base.tail(kinematics), Base.tail(alignments))
end

_matches_task(a::KinematicTask, b::KinematicTask) = a.topologies == b.topologies &&
    a.reference_topology == b.reference_topology && a.wigner_finals == b.wigner_finals

# Separate methods behind a function barrier: `task` is concretely typed here
@noinline function _load_event!(buffer, task::KinematicTask, objs)
    point = KinematicPoint(task, objs)
    return _fill_kinematics!(buffer, 1, point.kinematics, point.alignments)
end
@noinline function _load_event!(buffer, task::KinematicTask, point::KinematicPoint)
    _matches_task(task, point.task) ||
        throw(ArgumentError("a KinematicPoint was built for another KinematicTask than the lowered model"))
    return _fill_kinematics!(buffer, 1, point.kinematics, point.alignments)
end

function _store_event!(cache::EventCache, form_factors::Tuple, buffer::KinematicBuffer, event::Int)
    layout = cache.layout
    for (i, (slot, line)) in enumerate(layout.masses2)
        cache.masses2[i, event] = buffer.masses2[slot][line]
    end
    _evaluate_blocks!(buffer.form_factors, form_factors, view(cache.masses2, :, event))
    for (i, class) in enumerate(layout.form_factor_classes)
        cache.form_factors[i, event] = prod(k -> buffer.form_factors[k], class)
    end
    for (i, e) in enumerate(layout.wigner)
        angles = (e.is_vertex ? buffer.vertex_angles : buffer.alignments)[e.topology][e.position]
        cache.wigner[i, event] =
            conj(wignerD_doublearg(e.two_j, e.two_m, e.two_n, angles.α, angles.cosβ, angles.γ))
    end
    return cache
end

# Hand out batches of 1:n to one task per worker. A single worker runs inline.
function _foreach_batch(f::F, workers::AbstractVector, n::Int, batch::Int) where {F}
    isempty(workers) && throw(ArgumentError("provide at least one workspace"))
    length(workers) == 1 && return f(first(workers), 1:n)
    next = Threads.Atomic{Int}(1)
    @sync for worker in workers
        Threads.@spawn while true
            start = Threads.atomic_add!(next, batch)
            start > n && break
            f(worker, start:min(n, start + batch - 1))
        end
    end
    return nothing
end

_all_real(::Tuple{}, masses2) = true
_all_real(blocks::Tuple, masses2) =
    all(zip(blocks[1].payloads, blocks[1].masses2)) do (ff, inds)
    ff(_arguments(masses2, inds)...) isa Real
end && _all_real(Base.tail(blocks), masses2)

"""
    precompute(spec, events; T = Float64, ntasks = Threads.nthreads())

Evaluate everything that depends only on the events. `events` is a vector of
[`KinematicPoint`](@ref)s for `spec.task`, or of tuples of four-vectors.

`T = Float32` halves the memory for Wigner D entries and form factors, at a
relative accuracy of the intensity around `1e-6`. Invariant masses are always
kept in `Float64`, since narrow resonances are sensitive to them.
"""
function precompute(
        spec::LoweredModel, events::AbstractVector;
        T::Type{<:AbstractFloat} = Float64, ntasks::Integer = Threads.nthreads(),
    )
    Base.require_one_based_indexing(events)
    S = Float64
    if !isempty(events)
        buffer = KinematicBuffer{Float64}(spec)
        _load_event!(buffer, spec.task, first(events))
        masses2 = [buffer.masses2[slot][line] for (slot, line) in spec.layout.masses2]
        _all_real(spec.form_factors, masses2) || (S = ComplexF64)
    end
    return _precompute(spec, spec.task, events, T, S, S <: Real ? T : Complex{T}, Int(ntasks))
end

function _precompute(
        spec::LoweredModel, task::KinematicTask, events::AbstractVector,
        ::Type{T}, ::Type{S}, ::Type{F}, ntasks::Int,
    ) where {T, S, F}
    layout = spec.layout
    n = length(events)
    cache = EventCache{T, F}(
        layout,
        Matrix{Float64}(undef, length(layout.masses2), n),
        Matrix{F}(undef, length(layout.form_factor_classes), n),
        Matrix{Complex{T}}(undef, length(layout.wigner), n),
    )
    buffers = [KinematicBuffer{S}(spec) for _ in 1:clamp(ntasks, 1, max(n, 1))]
    _foreach_batch(buffers, n, 16) do buffer, range
        for i in range
            _load_event!(buffer, task, events[i])
            _store_event!(cache, spec.form_factors, buffer, i)
        end
    end
    return cache
end

# ---------- parameters only ----------

"""
    ModelCoefficients

Parameter-only part of a [`LoweredModel`](@ref), built by [`prepare`](@ref).
"""
struct ModelCoefficients{B <: Tuple}
    layout::LoweredLayout
    blocks::B
    term_vectors::Vector{ComplexF64}
    # kept for derivatives: term vectors are Σ couplings * constants * chain_vectors
    couplings::Vector{ComplexF64}
    constants::Vector{ComplexF64}
    chain_vectors::Vector{ComplexF64}
end

"""
    prepare(spec, cascade)

Collect everything that depends only on parameters. `cascade` is the model at
the current parameter point, with the structure that was passed to
[`lower`](@ref). In a fit, call `prepare(spec, build_model(θ))` with your own
function `build_model`.

Throws an `ArgumentError` if the structure changed, if a cached form factor
changed, or if lineshapes that `spec` evaluates once are no longer equal.
"""
function prepare(spec::LoweredModel, cascade::CascadeDecay)
    layout, template = spec.layout, spec.template
    _check_same_structure(template, cascade)
    for shared in layout.form_factors, ref in shared.members
        _same_payload(_payload(template, ref), _payload(cascade, ref)) || throw(
            ArgumentError(
                "the $(_describe(ref)) changed but is cached with the events. " *
                    "Define `depends_on_parameters` for its type",
            )
        )
    end

    couplings = collect(ComplexF64, cascade.couplings)
    constants = ComplexF64[
        prod((ComplexF64(P.value) for P in chain.propagators if P isa ConstantLineshape); init = 1.0 + 0im)
            for chain in cascade.chains
    ]
    same_recouplings = all(zip(template.chains, cascade.chains)) do (a, b)
        all(((va, vb),) -> _same_payload(va.h, vb.h), zip(a.vertices, b.vertices))
    end
    chain_vectors = same_recouplings ? spec.chain_vectors : _chain_vectors(layout, cascade)

    nvector = sum(layout.topologies) do top
        sum(g -> length(g.terms) * length(g.slots), top.signatures)
    end
    term_vectors = zeros(ComplexF64, nvector)
    for i in eachindex(couplings)
        weight = couplings[i] * constants[i]
        offset, offset_chain = layout.term_offset[layout.chain_term[i]], layout.chain_offset[i]
        for s in eachindex(_signature(layout.topologies, layout.chain_signature[i]).slots)
            term_vectors[offset + s] += weight * chain_vectors[offset_chain + s]
        end
    end
    blocks = _factor_blocks(layout, cascade)
    return ModelCoefficients(layout, blocks, term_vectors, couplings, constants, chain_vectors)
end

function _factor_blocks(layout::LoweredLayout, cascade::CascadeDecay)
    items = Any[]
    groups = Vector{Any}(nothing, layout.ngroups)
    function require_same(a, b, ref, other)
        _same_payload(a, b) || throw(
            ArgumentError(
                "the $(_describe(ref)) and the $(_describe(other)) were merged by `lower` but now differ. " *
                    "Pass `sharing` or `lineshape_labels` to `lower`",
            )
        )
        return nothing
    end
    for (u, factor) in enumerate(layout.factors)
        ref = first(factor.members)
        payload = _payload(cascade, ref)
        foreach(other -> require_same(payload, _payload(cascade, other), ref, other), factor.members)
        grouped = lineshape_group(payload)
        isnothing(grouped) == (factor.group == 0) ||
            throw(ArgumentError("`lineshape_group` of the $(_describe(ref)) differs from the lowered model"))
        if isnothing(grouped)
            push!(items, (payload, factor.masses2, u))
        else
            group, component = grouped
            if isnothing(groups[factor.group])
                groups[factor.group] = (ref, group, factor.masses2, Tuple{Int, Int}[])
            end
            other, shared, _, outputs = groups[factor.group]
            require_same(shared, group, ref, other)
            push!(outputs, (Int(component), u))
        end
    end
    append!(items, (Base.tail(group) for group in groups))
    return _payload_blocks(items)
end

# ---------- event loop ----------

"""
    Workspace(spec)

Scratch arrays for evaluating one event at a time. Use one per task. The size
depends on the model and not on the number of events.
"""
struct Workspace
    factors::Vector{ComplexF64}
    slots::Vector{ComplexF64}
    external::Vector{ComplexF64}
    rotated::Vector{ComplexF64}
    amplitude::Vector{ComplexF64}
end

function Workspace(spec::LoweredModel)
    layout = spec.layout
    nslots = maximum(top -> maximum(g -> length(g.slots), top.signatures), layout.topologies)
    external() = zeros(ComplexF64, prod(layout.external_size))
    return Workspace(
        zeros(ComplexF64, length(layout.factors)), zeros(ComplexF64, nslots),
        external(), external(), external(),
    )
end

function _check_parts(spec::LoweredModel, coeffs::ModelCoefficients, cache::EventCache)
    spec.layout === coeffs.layout === cache.layout ||
        throw(ArgumentError("coefficients and event cache must be built from the same lowered model"))
    return nothing
end

# G[s] = Σ_t (Π_u L_u) ff_t V_t[s]
function _sum_terms!(slots, signature, coeffs, cache, factors, event)
    layout = coeffs.layout
    n = length(signature.slots)
    @inbounds for s in 1:n
        slots[s] = 0
    end
    @inbounds for t in signature.terms
        value = one(ComplexF64)
        for u in layout.term_factors[t]
            value *= factors[u]
        end
        class = layout.term_class[t]
        class == 0 || (value *= cache.form_factors[class, event])
        offset = layout.term_offset[t]
        @simd for s in 1:n
            slots[s] += value * coeffs.term_vectors[offset + s]
        end
    end
    return slots
end

# K[output[s]] += G[s] Π_v conj(D_v)
function _apply_vertices!(external, signature, slots, cache, event)
    @inbounds for s in eachindex(signature.output)
        value = slots[s]
        for k in axes(signature.wigner, 1)
            value *= cache.wigner[signature.wigner[k, s], event]
        end
        external[signature.output[s]] += value
    end
    return external
end

function _rotate_axis!(out, in, rotation, cache, event)
    (; stride, dim, offset) = rotation
    @inbounds for block in 0:(stride * dim):(length(in) - 1), n in 1:dim
        target = block + stride * (n - 1)
        for i in 1:stride
            out[target + i] = 0
        end
        for m in 1:dim
            R = ComplexF64(cache.wigner[offset + m + dim * (n - 1), event])
            source = block + stride * (m - 1)
            @simd for i in 1:stride
                out[target + i] += in[source + i] * R
            end
        end
    end
    return out
end

function _amplitude!(work::Workspace, coeffs::ModelCoefficients, cache::EventCache, event::Int)
    _evaluate_blocks!(work.factors, coeffs.blocks, view(cache.masses2, :, event))
    amplitude = fill!(work.amplitude, 0)
    for topology in coeffs.layout.topologies
        external, rotated = fill!(work.external, 0), work.rotated
        for signature in topology.signatures
            _sum_terms!(work.slots, signature, coeffs, cache, work.factors, event)
            _apply_vertices!(external, signature, work.slots, cache, event)
        end
        for rotation in topology.rotations
            _rotate_axis!(rotated, external, rotation, cache, event)
            external, rotated = rotated, external
        end
        @inbounds @simd for i in eachindex(amplitude, external)
            amplitude[i] += external[i]
        end
    end
    return amplitude
end

function _check_event(spec, coeffs, cache, event)
    _check_parts(spec, coeffs, cache)
    event in 1:length(cache) || throw(BoundsError(cache, event))
    return nothing
end

"""
    unpolarized_intensity(spec::LoweredModel, coeffs, cache, event, work = Workspace(spec))

Intensity of one cached event, equal to `unpolarized_intensity(cascade, point)` up to rounding.
"""
function unpolarized_intensity(
        spec::LoweredModel, coeffs::ModelCoefficients, cache::EventCache, event::Integer,
        work::Workspace = Workspace(spec),
    )
    _check_event(spec, coeffs, cache, event)
    return sum(abs2, _amplitude!(work, coeffs, cache, Int(event)))
end

"""
    amplitude(spec::LoweredModel, coeffs, cache, event)

Helicity amplitude of one cached event, with the axes of `amplitude(cascade, point)`.
"""
function amplitude(
        spec::LoweredModel, coeffs::ModelCoefficients, cache::EventCache, event::Integer,
    )
    _check_event(spec, coeffs, cache, event)
    values = _amplitude!(Workspace(spec), coeffs, cache, Int(event))
    return reshape(values, spec.layout.external_size...)
end

"""
    intensities!(out, spec, coeffs, cache, [workspaces])

Fill `out` with the intensity of every cached event. One task runs per element
of `workspaces`, by default one per thread. Pass the vector explicitly to reuse
it between calls. The result does not depend on the number of tasks.
"""
function intensities!(
        out::AbstractVector, spec::LoweredModel, coeffs::ModelCoefficients, cache::EventCache,
        workspaces::AbstractVector{Workspace} = [Workspace(spec) for _ in 1:Threads.nthreads()],
    )
    _check_parts(spec, coeffs, cache)
    axes(out, 1) == 1:length(cache) ||
        throw(DimensionMismatch("expected one output element per cached event"))
    _foreach_batch(workspaces, length(cache), 64) do work, range
        for i in range
            out[i] = sum(abs2, _amplitude!(work, coeffs, cache, i))
        end
    end
    return out
end
