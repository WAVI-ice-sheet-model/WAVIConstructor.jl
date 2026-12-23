# WAVIConstructor.jl - Data Source Type Hierarchy
# Singleton types for dispatch-based data source selection.
#
# To add a new data source:
#   1. Define `struct MySource <: CategorySource end`
#   2. Define `default_path(::MySource) = "path/to/default/file"` and
#      `ice_sheet(::MySource)` (`Greenland()` or `Antarctica()`)
#   3. Implement `load_data(::MySource, file::String)` in DataLoading.jl
#      returning the category's standard NamedTuple shape.
#   4. Bed sources: define `epsg(::MySource)`. Sources with a time dimension:
#      define `time_by(::MySource)` (`:month`, `:year` or `:annual`).
#   No if/else changes anywhere.

module DataSources

export DataSource, SourceConfig, default_path
export region_names, basin_numbers, epsg, time_by, years_around, ice_sheet
# Category abstract types
export BedSource, SurfaceTempSource, TemperatureSource, VelocitySource
export AccumulationSource, DhDtSource, BasinSource
# Concrete source singletons
export BedMachineV3, BedMachineGreenland, ALBMAPv1, CARRA2SkinTemp, FrankTemps, BISICLESTemps, SurfaceTempColumn
export MEaSUREs, MegathonGrIS, ITSLIVE, ArthernAccumulation, CISSEMBEL, SmithDhdt, ESACCIDhdt, ZwallyBasins, MouginotBasins
# Cross-cutting sentinel
export NoData
# Ice sheets
export IceSheet, Greenland, Antarctica

# ── Abstract hierarchy ────────────────────────────────────────────────

"""
    DataSource

Root abstract type for all data sources.
Each data *category* (bed topography, temperature, velocity, …) has its own
abstract subtype, and each concrete dataset is a singleton struct under that
subtype.
"""
abstract type DataSource end

"""Bed topography sources (e.g. BedMachine)."""
abstract type BedSource <: DataSource end

"""Mean annual surface temperature sources (e.g. ALBMAP)."""
abstract type SurfaceTempSource <: DataSource end

"""3-D temperature field sources."""
abstract type TemperatureSource <: DataSource end

"""Ice velocity sources."""
abstract type VelocitySource <: DataSource end

"""Snow/ice accumulation sources."""
abstract type AccumulationSource <: DataSource end

"""Ice elevation-change (dh/dt) sources."""
abstract type DhDtSource <: DataSource end

"""Drainage-basin delineation sources."""
abstract type BasinSource <: DataSource end

# ── Cross-cutting sentinel ────────────────────────────────────────────

"""
    NoData <: DataSource

Sentinel singleton indicating that no dataset should be loaded for an
optional data category.  `load_data(::NoData, …)` methods return zeros or
`nothing` as appropriate for the category.
"""
struct NoData <: DataSource end

"""
    default_path(::NoData)

NoData has no file path.
"""
default_path(::NoData) = ""
ice_sheet(::NoData) = nothing

"""
    time_by(source)

How a source matches the chosen `time`: `:month` (the chosen months), `:year` (whole
calendar years) or `:annual` (a year around the chosen time, see `annual_window` in
DataLoading.jl). `nothing` (the default) for static sources, which ignore `time`.
"""
time_by(::DataSource) = nothing

"""
    years_around(source)

How many whole years before and after its stamp's year each time step covers, for
`time_by = :year` sources whose steps are windows: 2 for ESA CCI (5-year windows). 0 (the
default) for steps that cover only their own year.
"""
years_around(::DataSource) = 0

# ── Ice sheets ────────────────────────────────────────────────────────

"""
    IceSheet

The ice sheet a run is for. `epsg` gives its projection.
"""
abstract type IceSheet end

"""Greenland, in NSIDC Sea Ice Polar Stereographic North (EPSG:3413)."""
struct Greenland <: IceSheet end
epsg(::Greenland) = 3413

"""Antarctica, in Antarctic Polar Stereographic (EPSG:3031)."""
struct Antarctica <: IceSheet end
epsg(::Antarctica) = 3031

"""
    ice_sheet(source)

The ice sheet a source's data covers: `Greenland()` or `Antarctica()`, or `nothing` for
sources without a file, which fit either. Every source defines it.
"""
function ice_sheet end

# ── Concrete singletons ──────────────────────────────────────────────

"""BedMachine Antarctica v3 bed topography."""
struct BedMachineV3 <: BedSource end
default_path(::BedMachineV3) = "Data/BedMachineAntarctica-v3.nc"
epsg(::BedMachineV3) = 3031
ice_sheet(::BedMachineV3) = Antarctica()

"""BedMachine Greenland v7 bed topography."""
struct BedMachineGreenland <: BedSource end
default_path(::BedMachineGreenland) = "Data/BedMachineGreenland-v7.nc"
epsg(::BedMachineGreenland) = 3413
ice_sheet(::BedMachineGreenland) = Greenland()

"""ALBMAP v1 Antarctic mean-annual surface temperature."""
struct ALBMAPv1 <: SurfaceTempSource end
default_path(::ALBMAPv1) = "Data/ALBMAPv1.nc"
ice_sheet(::ALBMAPv1) = Antarctica()

"""CARRA2 monthly skin temperature (Copernicus), as mean annual surface temperature."""
struct CARRA2SkinTemp <: SurfaceTempSource end
default_path(::CARRA2SkinTemp) = "Data/carra_skin_temp_1985_2025_monthly_greenland.nc"
time_by(::CARRA2SkinTemp) = :annual
ice_sheet(::CARRA2SkinTemp) = Greenland()

"""Frank 3-D temperature field (.mat)."""
struct FrankTemps <: TemperatureSource end
default_path(::FrankTemps) = "Data/FranksTemps.mat"
ice_sheet(::FrankTemps) = Antarctica()

"""BISICLES 3-D temperature field (NetCDF, 8 km)."""
struct BISICLESTemps <: TemperatureSource end
default_path(::BISICLESTemps) = "Data/antarctica-bisicles-xyzT-8km.nc"
ice_sheet(::BISICLESTemps) = Antarctica()

"""Placeholder 3-D temperature: the mean annual surface temperature at every sigma level (no file)."""
struct SurfaceTempColumn <: TemperatureSource end
default_path(::SurfaceTempColumn) = ""
ice_sheet(::SurfaceTempColumn) = nothing

"""MEaSUREs Antarctic ice velocity."""
struct MEaSUREs <: VelocitySource end
default_path(::MEaSUREs) = "Data/Antarctica_ice_velocity_2014_2015_1km_v01.nc"
ice_sheet(::MEaSUREs) = Antarctica()

"""Leeds monthly Greenland ice velocity (Megathon GrIS v1.0), plain Zarr store."""
struct MegathonGrIS <: VelocitySource end
default_path(::MegathonGrIS) = "Data/megathon_gris_velocity.zarr"
time_by(::MegathonGrIS) = :month
ice_sheet(::MegathonGrIS) = Greenland()

"""ITS_LIVE v2 annual Greenland ice velocity mosaics (120 m): folder of yearly files."""
struct ITSLIVE <: VelocitySource end
default_path(::ITSLIVE) = "Data/ITS_LIVE"
time_by(::ITSLIVE) = :year
ice_sheet(::ITSLIVE) = Greenland()

"""Arthern AMSR accumulation map."""
struct ArthernAccumulation <: AccumulationSource end
default_path(::ArthernAccumulation) = "Data/amsr_accumulation_map.txt"
ice_sheet(::ArthernAccumulation) = Antarctica()

"""CISSEMBEL surface mass balance (DMI, ERA5-HCLIM forcing): folder of yearly files."""
struct CISSEMBEL <: AccumulationSource end
default_path(::CISSEMBEL) = "Data/CISSEMBEL"
time_by(::CISSEMBEL) = :month
ice_sheet(::CISSEMBEL) = Greenland()

"""Smith et al. 2020 dh/dt elevation-change rates."""
struct SmithDhdt <: DhDtSource end
default_path(::SmithDhdt) = "Data/Smith_2020_dhdt"
ice_sheet(::SmithDhdt) = Antarctica()

"""ESA CCI Greenland surface elevation change (DTU), 5-year windows moving yearly."""
struct ESACCIDhdt <: DhDtSource end
default_path(::ESACCIDhdt) = "Data/CCI_GrIS_RA_SEC_5km_Vers3.0_20240531.nc"
time_by(::ESACCIDhdt) = :year
years_around(::ESACCIDhdt) = 2
ice_sheet(::ESACCIDhdt) = Greenland()

"""Zwally drainage basins."""
struct ZwallyBasins <: BasinSource end
default_path(::ZwallyBasins) = "Data/ZwallyBasins.mat"
ice_sheet(::ZwallyBasins) = Antarctica()

"""Mouginot & Rignot 2019 Greenland drainage basins (shapefile)."""
struct MouginotBasins <: BasinSource end
default_path(::MouginotBasins) = "Data/Greenland_Basins_PS_v1.4.2.shp"
ice_sheet(::MouginotBasins) = Greenland()

"""Region names in `SUBREGION1`; a region's basin ID is its position in this list."""
region_names(::MouginotBasins) = ["NO", "NE", "CE", "SE", "SW", "CW", "NW"]

"""
    basin_numbers(source, basins)

Basin IDs for the chosen basins: numbers pass through, region names become
their position in `region_names(source)`.
"""
basin_numbers(::Union{BasinSource, NoData}, ids::AbstractVector{<:Integer}) = ids

function basin_numbers(source::BasinSource, names::AbstractVector{<:AbstractString})
    regions = region_names(source)
    unknown = setdiff(names, regions)
    isempty(unknown) || error("Unknown regions $(unknown); choose from $(regions).")
    return [findfirst(==(name), regions) for name in names]
end

# ── SourceConfig wrapper ──────────────────────────────────────────────

"""
    SourceConfig{S<:DataSource}

Pairs a data-source singleton with the file/directory path to the dataset.

# Fields
- `source::S`  – singleton type identifying *which* dataset to load
- `path::String` – file or directory path to the data

# Examples
```julia
SourceConfig(BISICLESTemps())                                      # uses default_path
SourceConfig(BISICLESTemps(), "my/custom/path/temps.nc")           # custom path
SourceConfig(NoData())                                              # skip this category
```
"""
struct SourceConfig{S <: DataSource}
    source::S
    path::String
end

# Convenience: use the default path when only the source is given.
SourceConfig(s::S) where {S <: DataSource} = SourceConfig(s, default_path(s))

# ── Auto-conversion (bare singletons & tuples) ───────────────────────
# Allows writing `bed = BedMachineV3()` or `bed = (BedMachineV3(), "path")`
# instead of the verbose `bed = SourceConfig(BedMachineV3(), "path")`.

"""Auto-convert a bare `DataSource` singleton to a `SourceConfig` (uses `default_path`)."""
Base.convert(::Type{<:SourceConfig}, s::DataSource) = SourceConfig(s)

"""Auto-convert a `(source, path)` tuple to a `SourceConfig`."""
Base.convert(::Type{<:SourceConfig}, t::Tuple{<:DataSource, <:AbstractString}) = SourceConfig(t[1], t[2])

end # module DataSources
