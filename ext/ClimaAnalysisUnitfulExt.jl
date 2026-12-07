module ClimaAnalysisUnitfulExt

# ClimaAnalysisUnitfulExt is implemented as extension in case we decide to turn Unitful into
# an extension in the future, but, right now, everything is included directly in
# ClimaAnalysis.

import Unitful

import ClimaAnalysis: Var

"""
    _maybe_convert_to_unitful(value)

Try converting `value` to a `Uniftul` object. If unsuccessful, just return it.
"""
function Var._maybe_convert_to_unitful(value)
    value isa Unitful.Units && return value
    # "" cannot be parsed but returns a wrong error (MethodError on lookup_units),
    # so we handle it manually
    value == "" && return value

    # This function in inherently type-unstable
    try
        return Unitful.uparse(value)
    catch exc
        # ParseError when it cannot be parsed
        # ArgumentError when symbols are not available
        if exc isa Base.Meta.ParseError || exc isa ArgumentError
            return value
        else
            rethrow(exc)
        end
    end
end

function _converted_data(data, conversion_function)
    return conversion_function.(data)
end

function _converted_data_unitful(data, old_units, new_units)
    # We add FT because sometimes convert changes the type and because
    # ustrip only reinterprets the given array
    FT = eltype(data)
    return FT.(Unitful.ustrip(Unitful.uconvert.(new_units, data * old_units)))
end

function _convert_function(var, new_units, conversion_function)
    maybe_unitful_units =
        Var.has_units(var) && (Var.units(var) |> Var._maybe_convert_to_unitful)
    has_unitful_units = maybe_unitful_units isa Unitful.Units
    new_units_maybe_unitful = Var._maybe_convert_to_unitful(new_units)
    new_units_are_unitful = new_units_maybe_unitful isa Unitful.Units

    if has_unitful_units && new_units_are_unitful
        isnothing(conversion_function) ||
            @warn "Ignoring conversion_function, units are parseable."
        return data -> _converted_data_unitful(
            data,
            maybe_unitful_units,
            new_units_maybe_unitful,
        )
    end

    isnothing(conversion_function) && error(
        "Conversion function required for var with non-parseable/absent units.",
    )
    return data -> _converted_data(data, conversion_function)
end

function Var.convert_units(
    var::Var.OutputVar,
    new_units::AbstractString;
    conversion_function = nothing,
)
    convert_function = _convert_function(var, new_units, conversion_function)
    new_data = convert_function(var.data)
    new_attribs = copy(var.attributes)
    # Units will be a string and not Unitful
    new_attribs["units"] = new_units

    return Var.OutputVar(new_attribs, var.dims, var.dim_attributes, new_data)
end

"""
    Var.convert_units!(var::OutputVar, new_units::AbstractString; conversion_function = nothing)

Convert the physical units of `var` to `new_units` in place, if possible.

This is the in-place version of [`Var.convert_units`](@ref): the converted values are
written into the existing `var.data` array and `var.attributes["units"]` is updated, so
no new `OutputVar` is allocated.

The same rules as for [`Var.convert_units`](@ref) apply: automatic conversion requires
both the current and the new units to be parseable by `Unitful.uparse`; otherwise a
`conversion_function` must be provided.

Returns `nothing`.

See also [`Var.convert_units`](@ref) and [`Var.set_units!`](@ref).
"""
function Var.convert_units!(
    var::Var.OutputVar,
    new_units::AbstractString;
    conversion_function = nothing,
)
    convert_function = _convert_function(var, new_units, conversion_function)
    var.data .= convert_function(var.data)
    var.attributes["units"] = new_units
    return nothing
end

end
