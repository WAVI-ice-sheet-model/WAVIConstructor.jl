# WAVIConstructor.jl - BedMachine data initialization
# Julia port of initBedmachineV3.m

module InitBedMachine

using NCDatasets
using ArchGDAL
using Interpolations
using WAVI

using WAVIConstructor.DataSources
using WAVIConstructor.DataLoading: load_data, interpolate_to_grid, interpolate_regular_grid_nearest, interpolate_temperature, basins_on_grid, dhdt_on_grid, region_extent

"""
    init_bedmachine(params)

Initialise computational grids and load all geophysical data using BedMachine.
Julia port of the MATLAB initBedmachineV3 function.

# Arguments
- `params`: NamedTuple with data loading parameters

# Returns
Tuple of grid structures (Gh, Gu, Gv, Gc) with loaded data
"""
function init_bedmachine(params)
    bed_source = get(params, :bed_source, BedMachineV3())
    bed_file = get(params, :bed_file, default_path(bed_source))

    # Coordinates of the full BedMachine grid. BedMachine stores y in descending order;
    # the grid uses ascending y (MATLAB's fliplr), so y is flipped here and the data below.
    x_full, y_file = NCDataset(bed_file) do ds
        ds["x"][:], ds["y"][:]
    end
    y_full = reverse(y_file)
    dx_full = x_full[2] - x_full[1]
    dy_full = y_full[2] - y_full[1]
    nx_full = length(x_full)
    ny_full = length(y_full)

    # Grid spacing: keep every `step`-th BedMachine point, with `step` chosen
    # so that step * dx_full is as close as possible to the requested dx.
    if dx_full != dy_full
        error("BedMachine grid is not square (dx = $dx_full m, dy = $dy_full m); only square cells are supported.")
    end

    dx = get(params, :dx, 10000.0)
    step = max(1, round(Int, dx / dx_full))
    if step * dx_full != dx
        @warn "Requested dx = $dx m is not a multiple of the BedMachine spacing ($dx_full m); using $(step * dx_full) m."
    end

    isub = 1:step:nx_full
    jsub = 1:step:ny_full

    # Keep only the grid points in the box around the chosen basins, padded by 10 cells
    # (the clipping later keeps 3 around the ice). Cutting the subsampled points keeps the
    # cell centres those of the full grid. No box (e.g. Zwally basins): the whole grid.
    basins_source = get(params, :basins_source, ZwallyBasins())
    basins_file = get(params, :basins_file, default_path(basins_source))
    box = region_extent(basins_source, basins_file, get(params, :basins, 1:27))
    if box !== nothing
        pad = 10 * step * dx_full
        isub = isub[findfirst(i -> x_full[i] >= box.xmin - pad, isub):findlast(i -> x_full[i] <= box.xmax + pad, isub)]
        jsub = jsub[findfirst(j -> y_full[j] >= box.ymin - pad, jsub):findlast(j -> y_full[j] <= box.ymax + pad, jsub)]
        @info "Grid cut to the chosen basins: x $(x_full[first(isub)]) to $(x_full[last(isub)]), y $(y_full[first(jsub)]) to $(y_full[last(jsub)]) ($(length(isub)) × $(length(jsub)) cells)"
    end

    # Read only these grid points. In the file, ascending-y index j is column ny_full + 1 - j.
    bm = load_data(bed_source, bed_file; rows = isub, cols = reverse(ny_full + 1 .- jsub))
    bed = bm.bed
    x = bm.x
    y = bm.y
    geoid = bm.geoid
    mask = bm.mask
    h = bm.thickness
    s = bm.surface

    # Flip arrays to match MATLAB's fliplr (reverse along dimension 2 = columns/y-axis).
    # BedMachine stores y in descending order; flip y too so the coordinate
    # vector stays consistent with the flipped data arrays (ascending y).
    bed = reverse(bed, dims = 2)
    geoid = reverse(geoid, dims = 2)
    mask = reverse(mask, dims = 2)
    s = reverse(s, dims = 2)
    h = reverse(h, dims = 2)
    y = reverse(y)

    # Create rock mask (mask=1 in BedMachine indicates rock)
    rockmask = zeros(size(mask))
    rockmask[mask .== 1] .= 1

    # Create H-grid structure
    Gh = create_h_grid(x, y, bed, h, s, geoid, rockmask, mask, params)
    Gh = load_additional_datasets(Gh, params)

    # Calculate height above floatation and grounded ice mask
    density_ice = get(params, :density_ice, 918.0)
    density_ocean = get(params, :density_ocean, 1028.0)
    min_thick = get(params, :min_thick, 50.0)

    # Calculate hAF first
    hAF = Gh.h .+ (density_ocean / density_ice) .* Gh.b
    aground = (hAF .>= 0) .& .!Gh.rockmask .& (mask .!= 4)

    Gh = merge(
        Gh, (
            hAF = hAF,
            aground = aground,
            surfType = zeros(size(mask)),
        )
    )

    # Set surfType based on aground mask
    surfType_calc = (Gh.aground .* 1) .+ ((.!Gh.aground .& (Gh.h .> 0.0)) .* 2) .+ (Gh.rockmask .* 3)
    Gh = merge(Gh, (surfType = surfType_calc,))

    # Recalculate ice and rock with updated surfType
    Gh = merge(
        Gh, (
            ice = (Gh.h .> min_thick) .& ((Gh.surfType .== 1) .| (Gh.surfType .== 2)),
            rock = (Gh.surfType .== 3) .| (Gh.aground .& (Gh.h .< min_thick)),
            ok = (Gh.h .> min_thick) .& ((Gh.surfType .== 1) .| (Gh.surfType .== 2)),
        )
    )

    # ── dh/dt ─────────────────────────────────────────────────────────
    dhdt_source = get(params, :dhdt_source, SmithDhdt())
    dhdt_file = get(params, :dhdt_file, default_path(dhdt_source))
    dhdt_data = load_data(dhdt_source, dhdt_file; time = get(params, :time, nothing))

    if dhdt_data !== nothing
        Gh = merge(Gh, (dhdt = dhdt_on_grid(dhdt_source, dhdt_data, Gh),))
    else
        # NoData or files not found — use zeros
        Gh = merge(Gh, (dhdt = zeros(size(Gh.surfType)),))
    end

    # Add aliases for compatibility with SelectDomainWAVI
    # Gh.rock must match MATLAB: (surfType==3) | (grounded & h < min_thick)
    # NOT just rockmask (BedMachine mask==1), which omits thin grounded ice cells.
    Gh = merge(
        Gh, (
            basinID = Gh.basin_id,
            a = Gh.a_Arthern,
            rock = Gh.rock,   # already set above as (surfType==3)|(aground & h<min_thick)
        )
    )

    # Create U/V/C grids
    Gu = create_u_grid(Gh)
    Gv = create_v_grid(Gh)
    Gc = create_c_grid(Gh)

    Gu, Gv = load_velocity_data(Gu, Gv, Gh, params)
    Gh = load_temperature_data(Gh, params)

    return Gh, Gu, Gv, Gc
end

"""
    create_h_grid(x, y, bed, h, s, geoid, rockmask, mask, params)

Create the H-grid (scalar fields) structure.
"""
function create_h_grid(x, y, bed, h, s, geoid, rockmask, mask, params)
    Gh = (
        dx = x[2] - x[1],
        dy = y[2] - y[1],
        nx = length(x),
        ny = length(y),
        x0 = x[1] - 0.5 * (x[2] - x[1]),
        y0 = y[1] - 0.5 * (y[2] - y[1]),
        xx = [x[i] for i in 1:length(x), j in 1:length(y)],
        yy = [y[j] for i in 1:length(x), j in 1:length(y)],
        geoid = geoid,
        b = bed,
        h = h,
        s = s,
        mask = mask .> 0,  # Convert to boolean
        rockmask = rockmask .> 0,
    )

    # Create coordinate grids
    Gh = merge(Gh, (xx = repeat(x, 1, length(y)), yy = repeat(y', length(x), 1)))

    return Gh
end

"""
    load_additional_datasets(Gh, params)

Load accumulation, basin, and surface temperature data via dispatch on source types.
"""
function load_additional_datasets(Gh, params)
    # ── Accumulation ──────────────────────────────────────────────────
    acc_source = get(params, :accumulation_source, ArthernAccumulation())
    acc_file = get(params, :accumulation_file, default_path(acc_source))
    acc_data = load_data(acc_source, acc_file; time = get(params, :time, nothing))

    if acc_data !== nothing
        Gh = merge(Gh, (a_Arthern = interpolate_to_grid(acc_data.x, acc_data.y, acc_data.acc, Gh.xx, Gh.yy),))
    else
        @warn "Accumulation data skipped (source: $(typeof(acc_source))). Using zeros."
        Gh = merge(Gh, (a_Arthern = zeros(size(Gh.xx)),))
    end

    # ── Drainage basins ───────────────────────────────────────────────
    basins_source = get(params, :basins_source, ZwallyBasins())
    basins_file = get(params, :basins_file, default_path(basins_source))
    basin_id = basins_on_grid(basins_source, basins_file, Gh)

    if basin_id !== nothing
        Gh = merge(Gh, (basin_id = basin_id,))
    else
        @warn "Basin data skipped (source: $(typeof(basins_source))). Using zeros."
        Gh = merge(Gh, (basin_id = zeros(size(Gh.xx)),))
    end

    # ── Surface temperature (mean annual) ─────────────────────────────
    geom_source = get(params, :surface_temp_source, ALBMAPv1())
    geom_file = get(params, :surface_temp_file, default_path(geom_source))

    if geom_source isa NoData
        error("Surface temperature source is required and cannot be NoData.")
    end

    geom_data = load_data(geom_source, geom_file; time = get(params, :time, nothing))
    Gh = merge(Gh, (Tma = interpolate_to_grid(geom_data.xx[:], geom_data.yy[:], geom_data.Tma[:], Gh.xx, Gh.yy),))

    return Gh
end

"""
    create_u_grid(Gh)

Create U-grid (u-velocity components) structure.
"""
function create_u_grid(Gh)
    Gu = (
        x0 = Gh.x0,
        y0 = Gh.y0,
        dx = Gh.dx,
        dy = Gh.dy,
        nx = Gh.nx + 1,
        ny = Gh.ny,
        xx = [Gh.x0 + (i - 1) * Gh.dx for i in 1:(Gh.nx + 1), j in 1:Gh.ny],
        yy = [Gh.y0 + (j - 0.5) * Gh.dy for i in 1:(Gh.nx + 1), j in 1:Gh.ny],
    )
    return Gu
end

"""
    create_v_grid(Gh)

Create V-grid (v-velocity components) structure.
"""
function create_v_grid(Gh)
    Gv = (
        x0 = Gh.x0,
        y0 = Gh.y0,
        dx = Gh.dx,
        dy = Gh.dy,
        nx = Gh.nx,
        ny = Gh.ny + 1,
        xx = [Gh.x0 + (i - 0.5) * Gh.dx for i in 1:Gh.nx, j in 1:(Gh.ny + 1)],
        yy = [Gh.y0 + (j - 1) * Gh.dy for i in 1:Gh.nx, j in 1:(Gh.ny + 1)],
    )
    return Gv
end

"""
    create_c_grid(Gh)

Create C-grid (corner points) structure.
"""
function create_c_grid(Gh)
    Gc = (
        x0 = Gh.x0,
        y0 = Gh.y0,
        dx = Gh.dx,
        dy = Gh.dy,
        nx = Gh.nx - 1,
        ny = Gh.ny - 1,
        xx = [Gh.x0 + i * Gh.dx for i in 1:(Gh.nx - 1), j in 1:(Gh.ny - 1)],
        yy = [Gh.y0 + j * Gh.dy for i in 1:(Gh.nx - 1), j in 1:(Gh.ny - 1)],
    )
    return Gc
end

"""
    load_velocity_data(Gu, Gv, Gh, params)

Load ice velocity data via dispatch on the velocity source type.
"""
function load_velocity_data(Gu, Gv, Gh, params)
    sub_samp = get(params, :sub_samp, 8)
    step = sub_samp < 1.0 ? 1 : sub_samp

    vel_source = get(params, :velocity_source, MEaSUREs())
    vel_file = get(params, :velocity_file, default_path(vel_source))

    # Box around the u and v points, 10 grid cells wider on each side: the loaders read only
    # the velocity pixels in it, every step-th one.
    pad = 10 * Gh.dx
    box = (
        xmin = min(minimum(Gu.xx), minimum(Gv.xx)) - pad,
        xmax = max(maximum(Gu.xx), maximum(Gv.xx)) + pad,
        ymin = min(minimum(Gu.yy), minimum(Gv.yy)) - pad,
        ymax = max(maximum(Gu.yy), maximum(Gv.yy)) + pad,
    )
    vel_data = load_data(vel_source, vel_file; time = get(params, :time, nothing), box = box, step = step)

    if vel_data !== nothing
        # Use regular-grid nearest-neighbour with MATLAB-style round-half-up
        # tie-breaking (floor(f+0.5)) to replicate TriScatteredInterp behaviour.
        u_data = interpolate_regular_grid_nearest(vel_data.x, vel_data.y, vel_data.vx, Gu.xx, Gu.yy)
        v_data = interpolate_regular_grid_nearest(vel_data.x, vel_data.y, vel_data.vy, Gv.xx, Gv.yy)
        # Points outside the MEaSUREs bounding box get NaN.  Leave them as NaN
        # here so that replace_nans_in_clipped_velocity can write -9999 for
        # those cells, matching MATLAB's output.  The mask excludes both NaN
        # and zero (MEaSUREs fill value).
    else
        @warn "Velocity data skipped (source: $(typeof(vel_source))). Using zeros."
        u_data = zeros(size(Gu.xx))
        v_data = zeros(size(Gv.xx))
    end

    Gu = merge(
        Gu, (
            uData = u_data,
            uDataMask = .!isnan.(u_data) .& (u_data .!= 0.0),
        )
    )

    Gv = merge(
        Gv, (
            vData = v_data,
            vDataMask = .!isnan.(v_data) .& (v_data .!= 0.0),
        )
    )

    return Gu, Gv
end

"""
    load_temperature_data(Gh, params)

Load and interpolate 3-D temperature data onto the H-grid.

The heavy lifting is fully dispatched:
- `load_data(source, file)`             → raw `(temps, xx, yy, sigma)` NamedTuple
- `interpolate_temperature(source, …)`  → `(temperature, sigmas)` on the H-grid

Adding a new temperature source requires only those two methods —
this orchestrator never needs to change.
"""
function load_temperature_data(Gh, params)
    temp_source = get(params, :temperature_source, FrankTemps())
    temp_file = get(params, :temperature_file, default_path(FrankTemps()))

    if temp_source isa NoData
        error("Temperature source is required and cannot be NoData.")
    end

    temp_data = load_data(temp_source, temp_file)

    # Source-specific interpolation is fully dispatched — adding a new
    # temperature source only requires a `load_data` and an
    # `interpolate_temperature` method; no changes here.
    temperature, sigmas = interpolate_temperature(temp_source, temp_data, Gh)

    Gh = merge(Gh, (levels = (temperature = temperature, sigmas = sigmas),))
    return Gh
end

end # module InitBedMachine
