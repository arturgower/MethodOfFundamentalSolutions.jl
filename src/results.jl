"""
    FundamentalSolution{Dim,P<:PhysicalMedium{Dim},PS,T,C,M}

A type representing a fundamental solution. The fundamental solution is constructed by placing source points at specified positions outside the domain of interest and determining their coefficients to satisfy boundary conditions.

# Fields
- `medium::P`: Physical medium containing material properties
- `positions::Vector{SVector{Dim,T}}`: Vector of positions of the point sources in `Dim`-dimensional space
- `coefficients::Vector{C}`: Vector of coefficients for the point sources
- `coefficients_covariance::M`: the covariance of the coefficients (`0.0 * I` when they are
  deterministic). For real coefficients it is `K × K` with `K = length(coefficients)`; for
  complex coefficients it is the `2K × 2K` covariance of the stacked real degrees of
  freedom `[Re a; Im a]`, and `field_covariance` correspondingly returns the covariance of
  the stacked field `[Re f; Im f]`.
"""
struct FundamentalSolution{Dim,P<:PhysicalMedium{Dim}, PS <: AnyParticularSolution, T, C, M}
    medium::P
    particular_solution::PS
    positions::Vector{SVector{Dim,T}}
    coefficients::Vector{C}
    coefficients_covariance::M
    relative_boundary_error::T
end

function FundamentalSolution(medium::P;
        particular_solution::PS = NoParticularSolution(),
        positions::Vector{<:AbstractVector} = [zeros(Float64,spatial_dimension(medium))],
        coefficients::AbstractVector = [one(Float64)],
        coefficients_covariance::Union{AbstractMatrix, UniformScaling} = 0.0*I,
        relative_boundary_error = zero(Float64)
    ) where {P<:PhysicalMedium, PS <: AnyParticularSolution}

    # Extract dimension information
    Dim = spatial_dimension(medium)
    T = eltype(positions[1])
    C = eltype(coefficients)

    # Validate dimensions
    if !all(p -> length(p) == Dim, positions)
        throw(ArgumentError("All positions must have dimension $Dim"))
    end

    # Validate coefficients
    FD = field_dimension(medium)
    if length(coefficients) != length(positions) * FD
        throw(ArgumentError(
            "Expected $(length(positions) * FD) coefficients but got $(length(coefficients))"
        ))
    end

    # Validate the covariance: real coefficients carry a K × K covariance, complex ones the
    # 2K × 2K covariance of the stacked [Re a; Im a]
    if coefficients_covariance isa AbstractMatrix
        K = length(coefficients)
        expected = (C <: Complex) ? 2K : K
        if size(coefficients_covariance) != (expected, expected)
            throw(ArgumentError(
                "Expected a $expected × $expected coefficients_covariance but got one of size $(size(coefficients_covariance))"
            ))
        end
    end

    # Convert inputs to proper types
    pos_converted = convert(Vector{SVector{Dim,T}}, positions)
    coef_converted = convert(Vector{C}, coefficients)

    return FundamentalSolution{Dim,P,PS,T,C,typeof(coefficients_covariance)}(medium, particular_solution, pos_converted, coef_converted, coefficients_covariance, relative_boundary_error)
end

function field(field_type::F, medium::P, psol::NoParticularSolution, x::AbstractVector, outward_normal::AbstractVector) where {F <: FieldType, P <: PhysicalMedium}
    if medium isa Elastostatic
        return SVector(zero(x)...)
    else
        return  SVector(0.0) #SVector([zeros(1) for i in 1:length(x)]...)
    end

end

# a vector of particular solutions contributes the sum of their fields
function field(field_type::F, medium::P, psols::ParticularSolutions, x::AbstractVector, outward_normal::AbstractVector) where {F <: FieldType, P <: PhysicalMedium}
    isempty(psols) && return field(field_type, medium, NoParticularSolution(), x, outward_normal)
    return sum(psol -> field(field_type, medium, psol, x, outward_normal), psols)
end

function field(field_type::F, fsol::FundamentalSolution, x::AbstractVector, outward_normal::AbstractVector = ones(x |> length)) where F <: FieldType

    outward_normal = SVector(outward_normal...) ./ norm(outward_normal)
    x = SVector(x...)
    Gs = [
        greens(field_type, fsol.medium, x - p, outward_normal) 
    for p in fsol.positions]

    f = hcat(Gs...) * fsol.coefficients[:]
    fp = field(field_type, fsol.medium, fsol.particular_solution, x, outward_normal)
    return f + fp
end

function field(medium::P, bd::BoundaryData, psol::PS) where {P <: PhysicalMedium, PS <: AnyParticularSolution}

    pts = mean_points(bd)
    normals = mean_normals(bd)

    return map(eachindex(pts)) do i
        field(bd.fieldtype, medium, psol, pts[i], normals[i])
    end
end


function field(medium::P, bds::Tuple, psol::PS) where {P <: PhysicalMedium, PS <: AnyParticularSolution}

    fields = map(bds) do bd
        field(medium, bd, psol)
    end

    return reduce(vcat, fields)
end



"""
    field_covariance(field_type, fsol::FundamentalSolution, x, outward_normal = ones(length(x)))

The covariance of the field of `fsol` at `x`, propagated from the covariance of its
coefficients. For real coefficients this is the `FD × FD` covariance of the field
components. For complex coefficients the covariance is stored over the stacked real
degrees of freedom `[Re a; Im a]`, and the returned matrix is the `2FD × 2FD` covariance
of the stacked field `[Re f; Im f]`.
"""
function field_covariance(field_type::F, fsol::FundamentalSolution, x::AbstractVector, outward_normal::AbstractVector = ones(x |> length)) where F <: FieldType

    outward_normal = SVector(outward_normal...) ./ norm(outward_normal)
    x = SVector(x...)

    Gs = [
        greens(field_type, fsol.medium, x - p, outward_normal)
    for p in fsol.positions]

    Phi = hcat(Gs...)

    # Extract the covariance of the solved coefficients
    Sigma_post = fsol.coefficients_covariance

    if eltype(fsol.coefficients) <: Complex
        # f = Phi a with complex a: stack the real and imaginary parts so that
        # [Re f; Im f] = Phis [Re a; Im a], matching the stacking of the stored covariance
        Phis = [real.(Phi) -imag.(Phi); imag.(Phi) real.(Phi)]
        return Phis * Sigma_post * Phis'
    end

    return Phi * Sigma_post * Phi'
end

function field_std(
        field_type::F, 
        fsol::FundamentalSolution, 
        x::AbstractVector, 
        outward_normal::AbstractVector = ones(x |> length)
    ) where F <: FieldType
    
    # 1. Get the full covariance matrix at point x
    cov = field_covariance(field_type, fsol, x, outward_normal)
    
    # 2. Extract the variance (diagonal) and take the square root
    # The dot (.) broadcasts the sqrt across all diagonal elements
    std_dev = sqrt.(diag(cov))

    return std_dev
end

"""
    predict_field(fsol::FundamentalSolution, bd::BoundaryData;
        normal_vec = nothing, xres = 30, yres = 30, field_apply = identity)

Sample the field of `fsol` at every grid point inside the shape `bd`, returning a
[`FieldResult`](@ref). Points of the bounding-box grid that fall outside the shape are set
to `NaN`, so a heatmap leaves them transparent and the colour scale is set by the interior
field alone (rather than being dragged towards zero by the exterior).

# Keyword arguments
- `xres`, `yres`: grid resolution passed to `points_in_shape`.
- `normal_vec`: the outward normal handed to `field`. It matters only for traction/Neumann
  fields; for displacement/Dirichlet it is ignored. Defaults to `ones(Dim)`.
- `field_apply`: applied elementwise to each field value. Use `real` or `abs` for
  complex (Helmholtz) fields, whose complex values cannot be stored in the real
  `FieldResult`.
"""
function predict_field(fsol::FundamentalSolution, bd::BoundaryData{F, Dim};
        normal_vec = nothing, xres::Int = 30, yres::Int = 30, field_apply = real
    ) where {F, Dim}

    x_vec, inds = points_in_shape(bd; xres = xres, yres = yres)
    n = normal_vec === nothing ? ones(Dim) : normal_vec

    fs = [field_apply.(field(bd.fieldtype, fsol, x, n)) for x in x_vec[inds]]

    FD = isempty(fs) ? 1 : length(first(fs))
    field_mat = [fill(NaN, FD) for _ in x_vec]
    field_mat[inds] = fs
    return FieldResult(x_vec, field_mat)
end

"""
    FieldResult{T<:Real,Dim,FieldDim}

Struct to hold results of simulations evaluated over different spatial positions.

# Type Parameters
- `T`: The numeric type for spatial coordinates (e.g., Float64)
- `Dim`: Spatial dimension of the problem (typically 2 or 3)
- `FieldDim`: Dimension of the field values (e.g., 1 for scalar fields, Dim for vector fields)

# Fields
- `x::Vector{SVector{Dim,T}}`: Vector of spatial positions
- `field::Vector{SVector{FieldDim,Complex{T}}}`: Vector of field values at corresponding positions

# Examples
```julia
# Create field results for a 2D problem with complex scalar field
positions = [SVector(0.0, 0.0), SVector(1.0, 0.0)]
fields = [SVector(1.0 + 0.0im), SVector(0.0 + 1.0im)]
results = FieldResult(positions, fields)
```
"""
struct FieldResult{Dim,FieldDim,T<:Real}
    "Spatial positions where field is evaluated"
    x::Vector{SVector{Dim,T}}
    "Field values at corresponding positions"
    field::Vector{SVector{FieldDim,T}}

    function FieldResult(x::AbstractVector{<:AbstractVector}, field::AbstractVector{<:AbstractVector})
        T = eltype(x[1])
        Dim = length(x[1])
        FieldDim = length(field[1])

        # Input validation
        if length(field) != length(x)
            throw(ArgumentError("The field and spatial positions must have the same number of elements"))
        end
        if !all(p -> length(p) == Dim, x)
            throw(ArgumentError("All positions must have dimension $Dim"))
        end
        if !all(f -> length(f) == FieldDim, field)
            throw(ArgumentError("All field values must have dimension $FieldDim"))
        end

        new{Dim,FieldDim,T}(convert(Vector{SVector{Dim,T}}, x),
                           convert(Vector{SVector{FieldDim,T}}, field))
    end
end

field(fr::FieldResult) = fr.field

# Interface implementations
import Base.(+)
import Base.(-)
function +(fr1::FieldResult{D,F}, fr2::FieldResult{D,F}) where {D,F}
    # lengths must match
    if length(fr1.x) != length(fr2.x)
        throw(ArgumentError("FieldResult must have the same number of positions"))
    end

    # positions must match elementwise
    if !all(t -> t[1] == t[2], zip(fr1.x, fr2.x))
        throw(ArgumentError("Spatial positions `x` are not compatible between the two FieldResult"))
    end

    # subtract field values elementwise
    newfields = [fr1.field[i] + fr2.field[i] for i in eachindex(fr1.field)]

    return FieldResult(fr1.x, newfields)
end
-(fr1::FieldResult, fr2::FieldResult) = fr1 + FieldResult(fr2.x, - fr2.field)

Base.length(fr::FieldResult) = length(fr.x)
Base.getindex(fr::FieldResult, i::Int) = (fr.x[i], fr.field[i])
Base.iterate(fr::FieldResult) = length(fr) == 0 ? nothing : ((fr.x[1], fr.field[1]), 1)
Base.iterate(fr::FieldResult, state) = state >= length(fr) ? nothing : ((fr.x[state+1], fr.field[state+1]), state + 1)
