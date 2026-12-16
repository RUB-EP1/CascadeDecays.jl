# CascadeDecay ↔ rows of a table. Rows are named tuples, which data-frame packages accept.

"""
    resonance_rows(cascade; labels = nothing, constant_lines = false)

Compact view of a [`CascadeDecay`](@ref) for review: a vector of named tuples, one per chain
and propagating line. It converts directly to a table, e.g. `DataFrame(resonance_rows(cascade))`.

- `chain`, `coupling`: name and coupling of the chain
- `node`: bracket address of the line, e.g. `(1, 2)`, as in the [`DecayChain`](@ref) constructor
- `system`: the same bracket as text; `labels` replaces the particle numbers
- `j`: spin of the line
- `production`, `decay`: `(L, S)` of the vertices where the line starts and ends, or the
  recoupling object if it is not `RecouplingLS`
- `lineshape`: the lineshape object
- `production_ff`, `decay_ff`: form factors of the two vertices

A chain does not know the names of its resonances. Join them by `chain` and
`node`, which together identify a row when the chain names are unique.

Lines with a [`ConstantLineshape`](@ref) are left out unless `constant_lines = true`.
Use [`chain_rows`](@ref) for rows that can be turned back into a model.
"""
function resonance_rows(cascade::CascadeDecay; labels = nothing, constant_lines::Bool = false)
    rows = [
        _resonance_row(chain, name, coupling, i, labels)
            for (; chain, coupling, name) in cascade for i in eachindex(chain.propagators)
    ]
    return constant_lines ? rows : filter(row -> !(row.lineshape isa ConstantLineshape), rows)
end

function _resonance_row(chain::DecayChain, chain_name, coupling, propagator_ind, labels)
    line_ind = propagating_line_inds(chain)[propagator_ind]
    production = chain.vertices[produced_by(chain.topology, line_ind)]
    decay = chain.vertices[consumed_by(chain.topology, line_ind)]
    return (;
        chain = chain_name,
        node = _line_ind_address(chain.topology, line_ind),
        system = _bracket_for_line_ind(chain.topology, line_ind, labels),
        j = _half(propagator_two_js(chain)[propagator_ind]),
        production = _recoupling_content(production.h),
        decay = _recoupling_content(decay.h),
        lineshape = chain.propagators[propagator_ind],
        production_ff = production.ff,
        decay_ff = decay.ff,
        coupling,
    )
end

_recoupling_content(h::RecouplingLS) = _half.(h.two_ls)
_recoupling_content(h) = h

_half(two_x::Integer) = iseven(two_x) ? two_x ÷ 2 : two_x // 2

"""
    chain_rows(cascade)

Complete content of a [`CascadeDecay`](@ref) as a vector of named tuples, one per chain:
`chain` (name), `coupling`, `topology`, and the bracket-addressed `propagators` and `vertices`
that [`DecayChain`](@ref) takes.

The rows can be filtered or edited, and `CascadeDecay(rows, reference_topology, spins)` builds
a model from them. Parities are not stored in a chain, so they are not part of the rows.
"""
function chain_rows(cascade::CascadeDecay)
    return [
        (; chain = name, coupling, _chain_content(chain)...)
            for (; chain, coupling, name) in cascade
    ]
end

function _chain_content(chain::DecayChain)
    topology = chain.topology
    return (;
        topology = _line_ind_address(topology, root_line_ind(topology)),
        propagators = Tuple(
            _line_ind_address(topology, line_ind) => Propagator(two_j, lineshape)
                for (line_ind, two_j, lineshape) in zip(
                    propagating_line_inds(chain), propagator_two_js(chain),
                    chain.propagators,
                )
        ),
        vertices = Tuple(
            vertex_address(topology, vertex_ind) => vertex
                for (vertex_ind, vertex) in pairs(chain.vertices)
        ),
    )
end

"""
    CascadeDecay(rows, reference_topology, spins)

Build a model from the rows of [`chain_rows`](@ref), or of a table with the same columns, e.g.
`eachrow(df)`. The reference topology and the external `spins` are common to all chains.
"""
function CascadeDecay(
        rows,
        reference_topology::DecayTopology,
        spins::SystemSpinsOrSpinParities,
    )
    return CascadeDecay(
        Tuple(_chain_from_row(row, spins) for row in rows),
        reference_topology,
        Tuple(row.coupling for row in rows),
        Tuple(row.chain for row in rows),
    )
end

_chain_from_row((; topology, propagators, vertices), spins) =
    DecayChain(DecayTopology(topology), spins; propagators, vertices)
