"""
    component_matrix(pdf_values)

Convert component-density inputs to an `n_events x n_components` matrix.
Rows are events and columns are mixture components. Values must be component
PDF densities without fitted yields.
"""
function component_matrix(pdf_values::AbstractMatrix)
    return Matrix{Float64}(pdf_values)
end

"""
    component_matrix(cache::AbstractVector{<:Tuple})

Convert a vector of tuples such as `[(P1, P2), ...]` to an event-by-component
matrix. This is convenient for migrating existing code that cached one tuple of
component densities per event.
"""
function component_matrix(cache::AbstractVector{<:Tuple})
    isempty(cache) && return Matrix{Float64}(undef, 0, 0)
    n_components = length(first(cache))
    values = Matrix{Float64}(undef, length(cache), n_components)
    @inbounds for i in eachindex(cache)
        length(cache[i]) == n_components || throw(ArgumentError("all component tuples must have the same length"))
        for j in 1:n_components
            values[i, j] = Float64(cache[i][j])
        end
    end
    return values
end

"""
    component_matrix(pdfs, x::AbstractVector)

Evaluate one-dimensional component density functions at each observation in
`x`. Each entry of `pdfs` must be callable as `pdf(xᵢ)`.
"""
function component_matrix(pdfs::Union{Tuple, AbstractVector}, x::AbstractVector)
    values = Matrix{Float64}(undef, length(x), length(pdfs))
    @inbounds for i in eachindex(x)
        xi = x[i]
        for j in eachindex(pdfs)
            values[i, j] = Float64(pdfs[j](xi))
        end
    end
    return values
end

"""
    component_matrix(pdfs, xs::Tuple)

Evaluate multi-dimensional component density functions using coordinate
vectors. For example, with `xs = (x, y, z)`, each PDF is called as
`pdf(x[i], y[i], z[i])`.
"""
function component_matrix(pdfs::Union{Tuple, AbstractVector}, xs::Tuple)
    isempty(xs) && throw(ArgumentError("xs must contain at least one coordinate vector"))
    n_events = length(first(xs))
    all(length(col) == n_events for col in xs) || throw(ArgumentError("all coordinate vectors must have the same length"))
    values = Matrix{Float64}(undef, n_events, length(pdfs))
    @inbounds for i in 1:n_events
        event = ntuple(d -> xs[d][i], length(xs))
        for j in eachindex(pdfs)
            values[i, j] = Float64(pdfs[j](event...))
        end
    end
    return values
end

"""
    component_matrix(pdfs, x::AbstractMatrix; event_axis=:rows)

Evaluate component density functions on a matrix of observations. With the
default `event_axis=:rows`, each row is one event and is passed to the component
function as a view. Use `event_axis=:cols` when columns are events.
"""
function component_matrix(pdfs::Union{Tuple, AbstractVector}, x::AbstractMatrix; event_axis::Symbol = :rows)
    event_axis in (:rows, :cols) || throw(ArgumentError("event_axis must be :rows or :cols"))
    n_events = event_axis === :rows ? size(x, 1) : size(x, 2)
    values = Matrix{Float64}(undef, n_events, length(pdfs))
    @inbounds for i in 1:n_events
        event = event_axis === :rows ? view(x, i, :) : view(x, :, i)
        for j in eachindex(pdfs)
            values[i, j] = Float64(pdfs[j](event))
        end
    end
    return values
end
