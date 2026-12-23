module WAVIConstructor

include("DataSources.jl")
include("DataLoading.jl")
include("ConstructorParams.jl")
include("InitBedmachine.jl")
include("DomainSelection.jl")
include("OutputWriting.jl")
include("SetupData.jl")

# Re-export main functions from submodules
using .InitBedMachine: init_bedmachine
using .DomainSelection: select_domain_wavi
using .SetupData: setup_wavi_data
using .ParamHelpers: ConstructorParams, default_constructor_params, minimal_constructor_params, to_dict
using .DataSources: DataSource, SourceConfig, default_path, epsg, time_by, ice_sheet, NoData, IceSheet, Greenland, Antarctica,
    BedSource, SurfaceTempSource, TemperatureSource, VelocitySource,
    AccumulationSource, DhDtSource, BasinSource,
    BedMachineV3, BedMachineGreenland, ALBMAPv1, CARRA2SkinTemp, FrankTemps, BISICLESTemps, SurfaceTempColumn,
    MEaSUREs, MegathonGrIS, ITSLIVE, ArthernAccumulation, CISSEMBEL, SmithDhdt, ESACCIDhdt, ZwallyBasins, MouginotBasins
using .DataLoading: load_data, interpolate_to_grid, interpolate_temperature
using .OutputWriting: write_output, write_binary_files, write_netcdf_file

export init_bedmachine, select_domain_wavi, setup_wavi_data
export ConstructorParams, default_constructor_params, minimal_constructor_params, to_dict
export DataSource, SourceConfig, default_path, epsg, time_by, ice_sheet, NoData, IceSheet, Greenland, Antarctica
export BedSource, SurfaceTempSource, TemperatureSource, VelocitySource
export AccumulationSource, DhDtSource, BasinSource
export BedMachineV3, BedMachineGreenland, ALBMAPv1, CARRA2SkinTemp, FrankTemps, BISICLESTemps, SurfaceTempColumn
export MEaSUREs, MegathonGrIS, ITSLIVE, ArthernAccumulation, CISSEMBEL, SmithDhdt, ESACCIDhdt, ZwallyBasins, MouginotBasins
export load_data, interpolate_to_grid, interpolate_temperature
export write_output, write_binary_files, write_netcdf_file

end # module
