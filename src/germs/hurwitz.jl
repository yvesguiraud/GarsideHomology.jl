##################
# Hurwitz orbits #
##################

# Computation of the Hurwitz orbit of a tuple under the action of the braid group

"""
    hurwitz_orbit(start::NTuple{n, <:Integer}, conjugate; limit::Integer = 10^8) -> Vector

Returns the orbit of the tuple `start` under the Hurwitz action of the braid group on `n` strands. The generator ``σ_k`` of the braid group replaces the entries ``(x, y)`` at the positions `k` and `k + 1` by ``(xyx^{-1}, x)``, which preserves the product of the entries of the tuple.

The entries of the tuples are the indices of elements of a group, and the function `conjugate` must be such that `conjugate(i, j)` returns the index of ``x_i x_j x_i^{-1}``, where ``x_i`` and ``x_j`` are the elements of indices `i` and `j`.

The orbit is computed by a breadth-first search, that is, level by level from `start`, with the generators ``σ_k`` only (not their inverses): this suffices for a finite orbit, on which each ``σ_k`` acts as a permutation. The tuples of the orbit are returned in the order of their discovery, with `start` first. An `ArgumentError` is thrown if the orbit has more than `limit` tuples.

For example, if ``c`` is a Coxeter element of a well-generated complex reflection group ``W`` of rank ``n``, and if `start` is a reduced decomposition of ``c`` into reflections, then the orbit is the set of all the reduced decompositions of ``c`` into reflections; the size of the orbit is ``n!\\,h^n/|W|``, where ``h`` is the Coxeter number of ``W`` [Bessis, *Finite complex reflection arrangements are K(π, 1)* (2015)].
"""
function hurwitz_orbit(start::NTuple{n, T}, conjugate; limit::Integer = 10^8) where {n, T <: Integer}
    seen = Set{NTuple{n, T}}((start,))
    orbit = NTuple{n, T}[start]
    head = 1
    while head <= length(orbit)
        t = orbit[head]
        head += 1
        for k ∈ 1:(n - 1)
            u = Base.setindex(Base.setindex(t, T(conjugate(t[k], t[k + 1])), k), t[k], k + 1)
            u ∈ seen && continue
            push!(seen, u)
            push!(orbit, u)
            length(orbit) <= limit ||
                throw(ArgumentError("hurwitz_orbit: more than $limit tuples"))
        end
    end
    return orbit
end
