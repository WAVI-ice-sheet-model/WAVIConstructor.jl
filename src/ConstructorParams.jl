# WAVIConstructor.jl - Parameter Construction Helpers
# Helper functions to create parameter dictionaries for WAVI data construction

module ParamHelpers

using WAVIConstructor.DataSources
using Dates: Date

export ConstructorParams, default_constructor_params, minimal_constructor_params, to_dict

"""
    ConstructorParams

Struct defining all parameters needed for WAVI data construction.

Each geophysical dataset is specified as a [`SourceConfig`](@ref) that pairs a
*source type* singleton (e.g. `BISICLESTemps()`) with a file/directory path.
Use `NoData()` for optional categories you want to skip.

# Data-source fields

| Field          | Category              | Required? | Default: `Antarctica()` | Default: `Greenland()`  |
|:---------------|:----------------------|:----------|:------------------------|:------------------------|
| `bed`          | Bed topography        | yes       | `BedMachineV3()`        | `BedMachineGreenland()` |
| `surface_temp` | Surface temperature   | yes       | `ALBMAPv1()`            | `CARRA2SkinTemp()`      |
| `temperature`  | 3-D temperature       | yes       | `FrankTemps()`          | `SurfaceTempColumn()`   |
| `velocity`     | Ice velocity          | no        | `MEaSUREs()`            | `ITSLIVE()`             |
| `accumulation` | Snow accumulation     | no        | `ArthernAccumulation()` | `CISSEMBEL()`           |
| `dhdt`         | Elevation change rate | no        | `SmithDhdt()`           | `ESACCIDhdt()`          |
| `basins`       | Drainage basins       | no        | `ZwallyBasins()`        | `MouginotBasins()`      |

# Other fields

## Ice sheet
- `ice_sheet`: the ice sheet the run is for, `Greenland()` or `Antarctica()`. It sets the default sources (table above). Not given: Antarctica, with a warning.

## Grid Parameters
- `dx::Float64`: Grid spacing in metres
- `basin_ids`: Basin IDs (range or array), or region names for sources that have them (e.g. `["CE"]`). Not given: the whole ice sheet (`1:27` for Antarctica, all Mouginot regions for Greenland).

## Time
- `time`: month to take from datasets with a time dimension: `Date(2015, 7)` for one month, or `(Date(2000, 1), Date(2009, 12))` for a timeframe (first and last month included). `nothing` (default) only works for datasets without a time dimension or with a single time step.

## Output Parameters
- `output_path::String`: Output directory for data files
- `output_format::Symbol`: Output format — `:bin`, `:netcdf`, or `:both`
- `clip_edge_padding::Int`: Padding around clipped domain

## Physical Constants
- `density_ice::Float64`: Ice density in kg/m³
- `density_ocean::Float64`: Ocean density in kg/m³
- `min_thick::Float64`: Minimum ice thickness in m

## Processing Parameters
- `sub_samp::Int`: Velocity subsampling factor
"""
Base.@kwdef struct ConstructorParams
    # ── Ice sheet ────────────────────────────────────────────────────
    ice_sheet::IceSheet = resolve_ice_sheet(nothing)  # not given: Antarctica, with a warning

    # ── Data sources (SourceConfig per category) ─────────────────────
    # Not given: the ice sheet's source from default_sources
    bed::SourceConfig{<:Union{BedSource, NoData}} = SourceConfig(default_sources(ice_sheet).bed)
    surface_temp::SourceConfig{<:Union{SurfaceTempSource, NoData}} = SourceConfig(default_sources(ice_sheet).surface_temp)
    temperature::SourceConfig{<:Union{TemperatureSource, NoData}} = SourceConfig(default_sources(ice_sheet).temperature)
    velocity::SourceConfig{<:Union{VelocitySource, NoData}} = SourceConfig(default_sources(ice_sheet).velocity)
    accumulation::SourceConfig{<:Union{AccumulationSource, NoData}} = SourceConfig(default_sources(ice_sheet).accumulation)
    dhdt::SourceConfig{<:Union{DhDtSource, NoData}} = SourceConfig(default_sources(ice_sheet).dhdt)
    basins::SourceConfig{<:Union{BasinSource, NoData}} = SourceConfig(default_sources(ice_sheet).basins)

    # ── Grid parameters ──────────────────────────────────────────────
    dx::Float64 = 10000.0
    basin_ids::Union{AbstractVector{<:Integer}, AbstractVector{<:AbstractString}} = default_basin_ids(ice_sheet)  # not given: the whole ice sheet

    # ── Time ─────────────────────────────────────────────────────────
    time::Union{Nothing, Date, Tuple{Date, Date}} = nothing

    # ── Output parameters ────────────────────────────────────────────
    output_path::String = "wavi_input"
    output_format::Symbol = :netcdf       # :bin, :netcdf, or :both
    clip_edge_padding::Int = 3

    # ── Physical constants ───────────────────────────────────────────
    density_ice::Float64 = 918.0
    density_ocean::Float64 = 1028.0
    min_thick::Float64 = 50.0

    # ── Processing parameters ────────────────────────────────────────
    sub_samp::Int = 8
end

"""
    to_dict(params::ConstructorParams)

Convert a `ConstructorParams` struct to a `Dict{Symbol, Any}` for use with
`setup_wavi_data`.

Each `SourceConfig` field is unpacked into two keys:
  `:*_source` (the singleton) and `:*_file` (the path).
The `:basins` key maps to `basin_ids` (the ID vector/range),
while the basin *data source* becomes `:basins_source` / `:basins_file`.

# Example
```julia
params = ConstructorParams(dx = 5000.0)
d = to_dict(params)
Gh, Gu, Gv, Gc = setup_wavi_data(d)
```
"""
function to_dict(params::ConstructorParams)
    return Dict{Symbol, Any}(
        # Data sources (source singleton + path)
        :bed_source => params.bed.source,
        :bed_file => params.bed.path,
        :surface_temp_source => params.surface_temp.source,
        :surface_temp_file => params.surface_temp.path,
        :temperature_source => params.temperature.source,
        :temperature_file => params.temperature.path,
        :velocity_source => params.velocity.source,
        :velocity_file => params.velocity.path,
        :accumulation_source => params.accumulation.source,
        :accumulation_file => params.accumulation.path,
        :dhdt_source => params.dhdt.source,
        :dhdt_file => params.dhdt.path,
        :basins_source => params.basins.source,
        :basins_file => params.basins.path,

        # Scalar / non-source fields
        :ice_sheet => params.ice_sheet,
        :dx => params.dx,
        :basins => params.basin_ids,
        :time => params.time,
        :output_path => params.output_path,
        :output_format => params.output_format,
        :clip_edge_padding => params.clip_edge_padding,
        :density_ice => params.density_ice,
        :density_ocean => params.density_ocean,
        :min_thick => params.min_thick,
        :sub_samp => params.sub_samp,
    )
end

"""
    resolve_ice_sheet(ice_sheet)

The ice sheet a run is for: `ice_sheet` itself, or `Antarctica()` with a warning if it is
`nothing` (not given).
"""
resolve_ice_sheet(ice_sheet::IceSheet) = ice_sheet
function resolve_ice_sheet(::Nothing)
    @warn "No ice_sheet given: using Antarctica(). Set ice_sheet = Antarctica() or Greenland(); it may become required."
    return Antarctica()
end

"""
    default_sources(ice_sheet)

The source each data-source field of `ConstructorParams` gets when it is not given, as a
`NamedTuple` with one entry per field.
"""
default_sources(::Antarctica) = (
    bed = BedMachineV3(),
    surface_temp = ALBMAPv1(),
    temperature = FrankTemps(),
    velocity = MEaSUREs(),
    accumulation = ArthernAccumulation(),
    dhdt = SmithDhdt(),
    basins = ZwallyBasins(),
)
default_sources(::Greenland) = (
    bed = BedMachineGreenland(),
    surface_temp = CARRA2SkinTemp(),
    temperature = SurfaceTempColumn(),
    velocity = ITSLIVE(),
    accumulation = CISSEMBEL(),
    dhdt = ESACCIDhdt(),
    basins = MouginotBasins(),
)

"""
    default_basin_ids(ice_sheet)

The basins `ConstructorParams` uses when `basin_ids` is not given: the whole ice sheet.
"""
default_basin_ids(::Antarctica) = 1:27
default_basin_ids(::Greenland) = region_names(MouginotBasins())

"""
    check_sources(params, run_ice_sheet)

Error if a data source in `params` is for another ice sheet than `run_ice_sheet`, listing
every source that does not fit. Sources without a file (`ice_sheet(source)` is `nothing`)
fit either.
"""
function check_sources(params, run_ice_sheet::IceSheet)
    wrong = String[]
    for field in _SOURCE_FIELDS
        key = Symbol(field, :_source)
        haskey(params, key) || continue
        source = params[key]
        source_ice_sheet = ice_sheet(source)
        if source_ice_sheet !== nothing && source_ice_sheet != run_ice_sheet
            push!(wrong, "$(key) $(source) is for $(source_ice_sheet)")
        end
    end
    isempty(wrong) || error("Data sources do not fit ice_sheet = $(run_ice_sheet):\n  " * join(wrong, "\n  "))
    return nothing
end

"""
    fill_defaults(params, run_ice_sheet)

A copy of `params` as a `Dict`, with every data source, file and `basins` it does not give
taken from `run_ice_sheet`'s defaults (`default_sources`, `default_path` of the source,
`default_basin_ids`), and `ice_sheet` set to `run_ice_sheet`.
"""
function fill_defaults(params, run_ice_sheet::IceSheet)
    filled = Dict{Symbol, Any}(pairs(params))
    filled[:ice_sheet] = run_ice_sheet
    sources = default_sources(run_ice_sheet)
    for field in _SOURCE_FIELDS
        source_key = Symbol(field, :_source)
        file_key = Symbol(field, :_file)
        haskey(filled, source_key) || (filled[source_key] = sources[field])
        haskey(filled, file_key) || (filled[file_key] = default_path(filled[source_key]))
    end
    haskey(filled, :basins) || (filled[:basins] = default_basin_ids(run_ice_sheet))
    return filled
end

# ── Auto-wrapping helper ─────────────────────────────────────────────

# Source-config fields on ConstructorParams that accept auto-wrapping.
const _SOURCE_FIELDS = (:bed, :surface_temp, :temperature, :velocity, :accumulation, :dhdt, :basins)

"""
    _as_source_config(x)

Normalise any accepted shorthand into a `SourceConfig`:
- `SourceConfig(…)`            → pass-through
- bare singleton `BedMachineV3()`     → `SourceConfig(BedMachineV3())`
- tuple `(BedMachineV3(), "path")`    → `SourceConfig(BedMachineV3(), "path")`
"""
_as_source_config(sc::SourceConfig) = sc
_as_source_config(s::DataSource) = SourceConfig(s)
_as_source_config(t::Tuple{<:DataSource, <:AbstractString}) = SourceConfig(t[1], t[2])

function _wrap_source_kwargs(kwargs)
    processed = Dict{Symbol, Any}(pairs(kwargs))
    for f in _SOURCE_FIELDS
        if haskey(processed, f)
            processed[f] = _as_source_config(processed[f])
        end
    end
    return processed
end

"""
    default_constructor_params(; kwargs...)

Create default `ConstructorParams` for WAVI data construction.

Data-source fields accept any of the following shorthands:
- A bare singleton:  `bed = BedMachineV3()`  (uses its default path)
- A `(source, path)` tuple:  `temperature = (BISICLESTemps(), "my/temps.nc")`
- A full `SourceConfig`:  `bed = SourceConfig(BedMachineV3(), "path")`  (still works)

# Example
```julia
params = default_constructor_params(
    ice_sheet   = Antarctica(),
    temperature = BISICLESTemps(),          # bare singleton — default path
    velocity    = (MEaSUREs(), "my/vel.nc"), # tuple — custom path
    dx          = 5000.0,
    basin_ids   = [1, 2, 3],
)
```
"""
function default_constructor_params(; kwargs...)
    return ConstructorParams(; _wrap_source_kwargs(kwargs)...)
end

"""
    minimal_constructor_params(; kwargs...)

Create minimal `ConstructorParams` for fast testing.
Uses coarse resolution and skips expensive datasets (velocity, dh/dt).

# Default Settings
- Grid spacing: 32 km (very coarse for speed)
- Basins: 0:27 (include basin 0 for missing Zwally data)
- dh/dt: `NoData` (skipped)
- Velocity: `NoData` (skipped)
- Other sources: the ice sheet's defaults (see [`ConstructorParams`](@ref))
- Output: `wavi_input_test`

# Example
```julia
params = minimal_constructor_params()
Gh, Gu, Gv, Gc = setup_wavi_data(params)
```
"""
function minimal_constructor_params(; kwargs...)
    defaults = Dict{Symbol, Any}(
        :dx => 32000.0,
        :basin_ids => 0:27,
        :dhdt => NoData(),
        :velocity => NoData(),
        :output_path => "wavi_input_test",
    )
    merge!(defaults, Dict{Symbol, Any}(pairs(kwargs)))
    return ConstructorParams(; _wrap_source_kwargs(defaults)...)
end

end # module ParamHelpers
