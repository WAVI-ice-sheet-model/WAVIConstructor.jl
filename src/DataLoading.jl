module DataLoading

using ArchGDAL
using NCDatasets
using Zarr
using MAT
using NearestNeighbors
using Interpolations
import DelimitedFiles: readdlm
import Dates: Date, Day, Month, month, yearmonth, year, daysinmonth

using WAVIConstructor.DataSources

export load_data, interpolate_to_grid, interpolate_regular_grid_nearest, interpolate_temperature, geotiff_read_axis_only, basins_on_grid, dhdt_on_grid, region_extent

# ── Time selection ───────────────────────────────────────────────────

"""
    select_time(data, times, time, reduction; dim = ndims(data), by = yearmonth, weight = t -> 1, gaps = nothing)

Reduce `data` to one field for the chosen `time`, dropping the time dimension `dim`.

- `times`: the time of each step along `dim`, or `nothing` if `data` has no time dimension.
- `time`: `Date(2015, 7)` (one month), `(Date(2000, 1), Date(2009, 12))` (timeframe,
  both ends included) or `nothing`.
- `reduction`: `:mean` or `:sum` over all matching steps.
- `by`: what counts as a match: `yearmonth` (default) or `year`.
- `weight`: the weight of a step from its time (default: every step 1). `:mean` divides by
  the sum of the weights; with `:sum`, each step is multiplied by its weight.
- `gaps`: `nothing` (default): a cell without data (`missing` or `NaN`) in any step has
  none in the result. Or `(min_valid, seasons, min_valid_season)` to skip gaps, with
  `:mean` only: see `_mean_with_gaps`.

No time dimension, or a single step: `data` is used as is. Otherwise every step whose
`by(t)` lies within the chosen time is read, one step at a time, and reduced. `data` can
be an array or an NCDatasets variable; only the matching steps are read from disk.
"""
function select_time(data, times, time, reduction::Symbol; dim::Integer = ndims(data), by = yearmonth, weight = t -> 1, gaps = nothing)
    reduction in (:mean, :sum) || error("reduction must be :mean or :sum, got :$(reduction)")
    times === nothing && return Array(data)
    length(times) == 1 && return dropdims(Array(data); dims = dim)

    time === nothing && error("The data has $(length(times)) time steps ($(first(times)) to $(last(times))); choose one with `time`.")
    first_time, last_time = time isa Tuple ? time : (time, time)
    if by(first_time) < by(first(times)) || by(last_time) > by(last(times))
        error("Chosen time $(first_time) to $(last_time) is outside the data ($(first(times)) to $(last(times))).")
    end
    steps = findall(t -> by(first_time) <= by(t) <= by(last_time), times)
    isempty(steps) && error("No time steps between $(first_time) and $(last_time).")
    @info "Using $(length(steps)) time steps, $(times[first(steps)]) to $(times[last(steps)]) ($(reduction))"

    if gaps !== nothing
        reduction == :mean || error("gaps works only with :mean, got :$(reduction)")
        return _mean_with_gaps(data, times, steps, dim, weight, gaps)
    end

    total = nothing
    weight_sum = 0
    for i in steps
        step = data[ntuple(d -> d == dim ? i : Colon(), ndims(data))...]
        w = weight(times[i])
        if total === nothing
            total = Array{float(eltype(step))}(step)
            total .*= w
        else
            total .+= w .* step
        end
        weight_sum += w
    end
    return reduction == :mean ? total ./ weight_sum : total
end

"""
    _mean_with_gaps(data, times, steps, dim, weight, gaps)

The weighted mean over `steps` for `select_time` with `gaps`, skipping steps where a cell
has no data (`missing` or `NaN`). `gaps` is a NamedTuple:

- `min_valid`: the fraction of all steps a cell needs data in, e.g. `0.75`.
- `seasons`: months per season, e.g. `(summer = 6:8, winter = (12, 1, 2))`.
- `min_valid_season`: the fraction of each season's steps a cell needs data in, e.g.
  `0.5`. Only for seasons with steps in the chosen time.

A cell that meets both is the weighted mean of its steps with data (the weights of those
steps only); any other cell is `NaN`.
"""
function _mean_with_gaps(data, times, steps, dim, weight, gaps)
    field_size = Tuple(size(data, d) for d in 1:ndims(data) if d != dim)
    T = float(nonmissingtype(eltype(data)))
    total = zeros(T, field_size)
    weight_sum = zeros(T, field_size)
    n_valid = zeros(Int16, field_size)
    n_valid_season = [zeros(Int16, field_size) for _ in gaps.seasons]
    for i in steps
        step = data[ntuple(d -> d == dim ? i : Colon(), ndims(data))...]
        seasons_here = [s for (s, season) in enumerate(gaps.seasons) if month(times[i]) in season]
        _add_step!(total, weight_sum, n_valid, n_valid_season, step, weight(times[i]), seasons_here)
    end

    keep = n_valid .>= gaps.min_valid * length(steps)
    for (s, season) in enumerate(gaps.seasons)
        n = count(i -> month(times[i]) in season, steps)
        n > 0 && (keep .&= n_valid_season[s] .>= gaps.min_valid_season * n)
    end
    return ifelse.(keep, total ./ weight_sum, T(NaN))
end

"""
    _add_step!(total, weight_sum, n_valid, n_valid_season, step, w, seasons_here)

Add one step to the running sums of `_mean_with_gaps`, cell by cell, skipping cells
without data. In its own function so Julia compiles the loop for `step`'s actual type.
"""
function _add_step!(total, weight_sum, n_valid, n_valid_season, step, w, seasons_here)
    for c in eachindex(step)
        x = step[c]
        (ismissing(x) || isnan(x)) && continue
        total[c] += w * x
        weight_sum[c] += w
        n_valid[c] += 1
        for s in seasons_here
            n_valid_season[s][c] += 1
        end
    end
    return
end

"""
    annual_window(time)

The months and month weights for an annual mean around `time`, from monthly data:

- Under 12 months (a single month included): widened to one year centred on the chosen
  months. If the number of added months is odd, one more is added on each side and those
  two end months count half: 04/2025 → Oct 2024 – Oct 2025, the Octobers at half weight.
- 12 months or more: exactly the chosen months. Each calendar month counts once, so a
  month that appears in two years counts half in each: 03/2024–04/2025 → the mean of the
  12 monthly means, March and April each the mean of their two years.

Every month counts by its number of days.

# Returns
`((first_month, last_month), weight)`: the months to pass to `select_time` as `time`,
both included, and the weight function to pass as `weight`.
"""
function annual_window(time)
    first_time, last_time = time isa Tuple ? time : (time, time)
    first_month = Date(year(first_time), month(first_time))
    last_month = Date(year(last_time), month(last_time))
    n = 12 * (year(last_month) - year(first_month)) + month(last_month) - month(first_month) + 1
    if n < 12
        extra = 12 - n
        side = cld(extra, 2)
        first_month -= Month(side)
        last_month += Month(side)
        ends = isodd(extra) ? (yearmonth(first_month), yearmonth(last_month)) : ()
        weight = t -> yearmonth(t) in ends ? daysinmonth(t) / 2 : daysinmonth(t)
    else
        repeats = [count(m -> month(m) == c, first_month:Month(1):last_month) for c in 1:12]
        weight = t -> daysinmonth(t) / repeats[month(t)]
    end
    return (first_month, last_month), weight
end

# ── Projection ───────────────────────────────────────────────────────

"""
    project_lonlat(lon, lat, epsg)

Project longitude/latitude (degrees, WGS84) to the projected CRS `epsg` (e.g. 3413).
Returns `(x, y)` in metres, the same shape as `lon`.
"""
function project_lonlat(lon, lat, epsg::Integer)
    x = similar(lon, Float64)
    y = similar(lat, Float64)
    ArchGDAL.importEPSG(4326; order = :trad) do source
        ArchGDAL.importEPSG(epsg; order = :trad) do target
            ArchGDAL.createcoordtrans(source, target) do transform
                for i in eachindex(lon, lat)
                    point = ArchGDAL.createpoint(lon[i], lat[i])
                    ArchGDAL.transform!(point, transform)
                    x[i], y[i] = ArchGDAL.getx(point, 0), ArchGDAL.gety(point, 0)
                end
            end
        end
    end
    return x, y
end

# ── Loaders (one load_data method per source) ────────────────────────

"""
    load_data(::ALBMAPv1, filename::String; time = nothing)

Load and process the ALBMAP NetCDF file. `time` is not used: the map has no time
dimension.

# Returns
A `NamedTuple` with grid, surface, and temperature fields:
  `(dx, dy, nx, ny, x0, y0, xx, yy, h, s, b, firn, Tma, a_Arthern, a_vdBerg, surfType)`
"""
function load_data(::ALBMAPv1, filename::String; time = nothing)
    data = Dict()
    ds = NCDataset(filename)
    for var in keys(ds)
        data[var] = ds[var][:]
    end
    close(ds)

    x1, y1 = data["x1"], data["y1"]
    dx, dy = float(x1[2] - x1[1]), float(y1[2] - y1[1])
    nx, ny = length(x1), length(y1)
    x0, y0 = float(x1[1]) - 0.5 * dx, float(y1[1]) - 0.5 * dy
    xx = [x0 + (i - 0.5) * dx for i in 1:nx, j in 1:ny]
    yy = [y0 + (j - 0.5) * dy for i in 1:nx, j in 1:ny]

    usrf, lsrf, firn = data["usrf"], data["lsrf"], data["firn"]
    h = permutedims(usrf - lsrf - firn)
    s = permutedims(usrf - firn)
    b = permutedims(data["topg"])
    firn_out = permutedims(data["firn"])
    Tma = 273.16 .+ permutedims(data["temp"])
    a_Arthern = permutedims(data["acca"])
    a_vdBerg = permutedims(data["accr"])
    surfType = permutedims(data["mask_plus"])

    return (
        dx = dx,
        dy = dy,
        nx = nx,
        ny = ny,
        x0 = x0,
        y0 = y0,
        xx = xx,
        yy = yy,
        h = h,
        s = s,
        b = b,
        firn = firn_out,
        Tma = Tma,
        a_Arthern = a_Arthern,
        a_vdBerg = a_vdBerg,
        surfType = surfType,
    )
end

"""
    load_data(::CARRA2SkinTemp, filename::String; time = nothing)

Load CARRA2 monthly skin temperature `skt` (K) as mean annual surface temperature.

`time` is turned into an annual mean with `annual_window`: under 12 months it is widened
to one year centred on it (04/2025 → Oct 2024 – Oct 2025); 12 months or more use exactly
the chosen months, each calendar month counted once. So the result is always a mean
annual temperature; the months must be in the file.
The file has only 2D `latitude`/`longitude`, so the cells are projected to EPSG:3413 and
returned as scattered points. Cells without data are `NaN`.

# Returns
A `NamedTuple`: `(xx, yy, Tma)`, like ALBMAP.
"""
function load_data(::CARRA2SkinTemp, filename::String; time = nothing)
    window, weight = nothing, daysinmonth
    if time !== nothing
        window, weight = annual_window(time)
    end

    Tma, lon, lat = NCDataset(filename) do ds
        units = ds["skt"].attrib["units"]
        units == "K" || error("Expected skt in K, got $(units).")
        select_time(ds["skt"], ds["time"][:], window, :mean; weight = weight), ds["longitude"][:, :], ds["latitude"][:, :]
    end

    xx, yy = project_lonlat(lon, lat, 3413)
    return (xx = vec(xx), yy = vec(yy), Tma = vec(Float64.(coalesce.(Tma, NaN))))
end

"""
    load_data(::BedMachineV3, filename::String; rows = :, cols = :)

Load BedMachine v3 NetCDF variables. `rows` and `cols` are the indices to read along `x`
and `y` (in the file's order; default: all).

# Returns
A `NamedTuple`: `(bed, x, y, geoid, mask, thickness, surface)`
"""
function load_data(::BedMachineV3, filename::String; rows = :, cols = :)
    ds = NCDataset(filename)
    try
        bed = ds["bed"][rows, cols]
        x = ds["x"][rows]
        y = ds["y"][cols]
        geoid = ds["geoid"][rows, cols]
        mask = ds["mask"][rows, cols]
        surface = ds["surface"][rows, cols]
        thickness = ds["thickness"][rows, cols]
        return (
            bed = bed, x = x, y = y, geoid = geoid, mask = mask,
            thickness = thickness, surface = surface,
        )
    finally
        close(ds)
    end
end

"""
    load_data(::BedMachineGreenland, filename::String; rows = :, cols = :)

Load BedMachine Greenland NetCDF variables. `rows` and `cols` are the indices to read along `x`
and `y` (in the file's order; default: all).

Same variables and layout as BedMachine Antarctica. Coordinates are
converted from Int32 to Float64, and `bed` to a plain Float32 array
(the file's fill value makes it load as `Union{Missing, Float32}`;
`nomissing` errors if any value is actually missing).

# Returns
A `NamedTuple`: `(bed, x, y, geoid, mask, thickness, surface)`
"""
function load_data(::BedMachineGreenland, filename::String; rows = :, cols = :)
    ds = NCDataset(filename)
    try
        bed = nomissing(ds["bed"][rows, cols])
        x = Float64.(ds["x"][rows])
        y = Float64.(ds["y"][cols])
        geoid = ds["geoid"][rows, cols]
        mask = ds["mask"][rows, cols]
        surface = ds["surface"][rows, cols]
        thickness = ds["thickness"][rows, cols]
        return (
            bed = bed, x = x, y = y, geoid = geoid, mask = mask,
            thickness = thickness, surface = surface,
        )
    finally
        close(ds)
    end
end


"""
    load_data(::BISICLESTemps, filename::String; scale_xy::Real=1000)

Load temperature and coordinate data from a BISICLES NetCDF file.
The default `scale_xy=1000` converts the file's km coordinates to metres,
matching MATLAB's `bisicles_x = 1000 * ncread(fname_start, 'x')`.

# Returns
A `NamedTuple`: `(temps, xx, yy, sigma)` — same shape as `load_data(::FrankTemps, …)`.
"""
function load_data(::BISICLESTemps, filename::String; scale_xy::Real = 1000)
    ds = NCDataset(filename)
    try
        bisicles_sigma = vec(Array(ds["sigma"]))
        bisicles_temps = Array(ds["T"])
        bisicles_x = vec(scale_xy .* Array(ds["x"]))
        bisicles_y = vec(scale_xy .* Array(ds["y"]))

        return (temps = bisicles_temps, xx = bisicles_x, yy = bisicles_y, sigma = bisicles_sigma)
    finally
        close(ds)
    end
end

"""
    box_ranges(x, y, box, step)

Indices of every `step`-th point of the axes `x` and `y`, counted from the first point,
that lie inside `box` (`xmin`, `xmax`, `ymin`, `ymax`), as ranges. With `box = nothing`,
every `step`-th point of the whole axes. Works for ascending and descending axes.
"""
function box_ranges(x, y, box, step)
    box === nothing && return 1:step:length(x), 1:step:length(y)
    i = filter(i -> box.xmin <= x[i] <= box.xmax, 1:step:length(x))
    j = filter(j -> box.ymin <= y[j] <= box.ymax, 1:step:length(y))
    (isempty(i) || isempty(j)) && error("No data inside the box $(box).")
    return first(i):step:last(i), first(j):step:last(j)
end

"""
    load_data(::MEaSUREs, filename::String; time = nothing, box = nothing, step = 1)

Load ice-velocity data from a MEaSUREs NetCDF file. `time` is not used: the map has no
time dimension. With `box` and `step`, only every `step`-th pixel inside `box` is read,
counted from the first pixel of the file (see `box_ranges`).

# Returns
A `NamedTuple`: `(xx, yy, vx, vy)`
"""
function load_data(::MEaSUREs, filename::String; time = nothing, box = nothing, step = 1)
    ds = NCDataset(filename)
    try
        Measures_x = Array(ds["x"])
        Measures_y = Array(ds["y"])
        rows, cols = box_ranges(Measures_x, Measures_y, box, step)
        Measures_x = Measures_x[rows]
        Measures_y = Measures_y[cols]
        VX_raw = ds["VX"][rows, cols]
        VY_raw = ds["VY"][rows, cols]

        # MEaSUREs uses _FillValue = 0.f for no-data pixels.
        # NCDatasets converts those to `missing`; we convert to 0.0 to match
        # MATLAB's raw float read. The mask is later derived as (uData != 0),
        # which correctly excludes fill pixels regardless of their value.
        VX = Float64[ismissing(v) ? 0.0 : Float64(v) for v in VX_raw]
        VY = Float64[ismissing(v) ? 0.0 : Float64(v) for v in VY_raw]

        # Create coordinate grids (equivalent to MATLAB's ndgrid)
        xx_v = repeat(Measures_x, 1, length(Measures_y))
        yy_v = repeat(Measures_y', length(Measures_x), 1)

        return (
            xx = xx_v, yy = yy_v, vx = VX, vy = VY,
            x = Measures_x, y = Measures_y,
        )
    finally
        close(ds)
    end
end

"""
    load_data(::MegathonGrIS, path::String; time = nothing, box = nothing, step = 1, gaps = (...))

Load the Leeds monthly Greenland ice velocity (Megathon GrIS v1.0) from a plain Zarr
store: `vx_myr` and `vy_myr` (m/yr, 100 m), averaged over the chosen `time`, each
month by its number of days. With `box` and `step`, only the pixels inside `box` are
read and every `step`-th of them is returned, counted from the first pixel of the store
(see `box_ranges`).

The store names neither its CRS nor the velocity units: the coordinates fit EPSG:3413
and the variable names say m/yr. `y` runs north to south. Cells without data are `NaN`;
in a timeframe, a cell is the mean of its months with data if it has data in at least 75 %
of the months and in at least half of each season's months (summer Jun–Aug, winter
Dec–Feb), otherwise `NaN`. These are placeholders until the scientists decide; change
them with `gaps`.

# Returns
A `NamedTuple`: `(x, y, vx, vy)`, with 1D `x`/`y` of the regular grid.
"""
function load_data(
        ::MegathonGrIS, path::String; time = nothing, box = nothing, step = 1,
        gaps = (min_valid = 0.75, seasons = (summer = 6:8, winter = (12, 1, 2)), min_valid_season = 0.5)
    )
    store = zopen(path)
    units = store["time"].attrs["units"]
    startswith(units, "days since ") || error("Expected time in days since a date, got $(units).")
    times = Date(chopprefix(units, "days since ")) .+ Day.(store["time"][:])
    x = store["x"][:]
    y = store["y"][:]
    rows, cols = box_ranges(x, y, box, step)
    # Strided reads from the Zarr store are slow: read the block from the first to the last
    # picked pixel and keep every step-th pixel after averaging (the same pixels as rows/cols).
    block = (first(rows):last(rows), first(cols):last(cols))
    vx = select_time(view(store["vx_myr"], block..., :), times, time, :mean; weight = daysinmonth, gaps = gaps)[1:step:end, 1:step:end]
    vy = select_time(view(store["vy_myr"], block..., :), times, time, :mean; weight = daysinmonth, gaps = gaps)[1:step:end, 1:step:end]
    return (x = x[rows], y = y[cols], vx = vx, vy = vy)
end

"""
    load_data(::ITSLIVE, folder::String; time = nothing, box = nothing, step = 1, gaps = (...))

Load the ITS_LIVE v2 annual velocity mosaics for Greenland (region RGI05A, 120 m) from a
folder of yearly files, `ITS_LIVE_velocity_120m_RGI05A_<year>_v02.nc`: `vx` and `vy`
(m/yr) for the chosen year, or the mean over the years of a timeframe.

The files are read as one dataset with a new `year` dimension, and only the chosen years
are read. With `box` and `step`, only every `step`-th pixel inside `box` is read, counted
from the first pixel of the file (see `box_ranges`). `y` runs north to south. A cell
without data is `NaN`; in a timeframe, a cell is the mean of its years with data if it
has data in at least 75 % of the years, otherwise `NaN`. Change this with `gaps`.

# Returns
A `NamedTuple`: `(x, y, vx, vy)`, with 1D `x`/`y` of the regular grid.
"""
function load_data(
        ::ITSLIVE, folder::String; time = nothing, box = nothing, step = 1,
        gaps = (min_valid = 0.75, seasons = (), min_valid_season = 0)
    )
    pattern = r"^ITS_LIVE_velocity_120m_RGI05A_(\d{4})_v02\.nc$"
    files = filter(f -> occursin(pattern, basename(f)), readdir(folder; join = true))
    isempty(files) && error("No ITS_LIVE files (ITS_LIVE_velocity_120m_RGI05A_<year>_v02.nc) in $(folder).")
    times = [Date(parse(Int, match(pattern, basename(f))[1])) for f in files]

    return NCDataset(files, aggdim = "year"; isnewdim = true, constvars = ["x", "y", "mapping"]) do ds
        code = ds["mapping"].attrib["spatial_epsg"]
        code == 3413 || error("Expected EPSG:3413, got $(code).")
        for name in ("vx", "vy")
            units = ds[name].attrib["units"]
            units == "meter/year" || error("Expected $(name) in meter/year, got $(units).")
        end
        x = ds["x"][:]
        y = ds["y"][:]
        rows, cols = box_ranges(x, y, box, step)
        vx = select_time(view(ds["vx"], rows, cols, :), times, time, :mean; by = year, gaps = gaps)
        vy = select_time(view(ds["vy"], rows, cols, :), times, time, :mean; by = year, gaps = gaps)
        (x = x[rows], y = y[cols], vx = vx, vy = vy)
    end
end

"""
    geotiff_read_axis_only(filename::String; pixel_subset=nothing, map_subset=nothing)

Read GeoTIFF file and extract coordinate information without reading the full raster data.

# Arguments
- `filename::String`: Path to the GeoTIFF file
- `pixel_subset`: Optional array [minx, maxx, miny, maxy] for pixel-based subset
- `map_subset`: Optional array [minx, maxx, miny, maxy] for map coordinate-based subset

# Returns
A NamedTuple containing:
- `x`: X coordinates
- `y`: Y coordinates  
- `info`: Metadata information including map_info with dx, dy, mapx, mapy

# Example
```julia
result = geotiff_read_axis_only("myfile.tif")
x_coords = result.x
y_coords = result.y
```
"""
function geotiff_read_axis_only(filename::String; pixel_subset = nothing, map_subset = nothing)
    return ArchGDAL.read(filename) do dataset
        # Get basic image info
        width = ArchGDAL.width(dataset)
        height = ArchGDAL.height(dataset)
        bands = ArchGDAL.nraster(dataset)

        # Get geotransform information using GDAL standard
        gt = ArchGDAL.getgeotransform(dataset)

        geotransform = (
            x_origin = gt[1],
            pixel_width = gt[2],
            y_origin = gt[4],
            pixel_height = gt[6],
        )

        # Calculate pixel width and height (x-direction resolution)
        dx = geotransform.pixel_width    # pixel width (x-direction resolution)
        dy = -geotransform.pixel_height  # pixel height (make positive, GDAL uses negative for north-up)
        mapx = geotransform.x_origin     # x-coordinate of upper-left corner
        mapy = geotransform.y_origin     # y-coordinate of upper-left corner

        x_full = [mapx + (i - 1) * dx for i in 1:width]
        y_full = [mapy - (i - 1) * dy for i in 1:height]

        sub = [1, width, 1, height]  # default: full image

        if pixel_subset !== nothing
            sub = pixel_subset
        elseif map_subset !== nothing
            # Convert map coordinates to pixel coordinates
            subx1 = round(Int, (map_subset[1] - mapx) / dx + 1)
            subx2 = round(Int, (map_subset[2] - mapx) / dx + 1)
            suby1 = round(Int, (mapy - map_subset[4]) / dy + 1)
            suby2 = round(Int, (mapy - map_subset[3]) / dy + 1)

            # Clamp to valid ranges
            subx1 = clamp(subx1, 1, width)
            subx2 = clamp(subx2, 1, width)
            suby1 = clamp(suby1, 1, height)
            suby2 = clamp(suby2, 1, height)

            sub = [subx1, subx2, suby1, suby2]
        end

        # Extract subset coordinates
        x_coords = x_full[sub[1]:sub[2]]
        y_coords = y_full[sub[3]:sub[4]]

        # Create map_info structure
        map_info = (
            dx = dx,
            dy = dy,
            mapx = mapx,
            mapy = mapy,
        )

        # Create subset info (if subsetting was applied)
        sub_info = nothing
        if pixel_subset !== nothing || map_subset !== nothing
            sub_info = (
                samples = sub[2] - sub[1] + 1,
                lines = sub[4] - sub[3] + 1,
                mapx = [x_coords[1], x_coords[end]],
                mapy = [y_coords[1], y_coords[end]],
                pixx = [sub[1], sub[2]],
                pixy = [sub[3], sub[4]],
            )
        end

        # Create complete info structure matching MATLAB output
        info = (
            samples = width,
            lines = height,
            bands = bands,
            map_info = map_info,
            sub = sub_info,
        )

        return (x = x_coords, y = y_coords, info = info)
    end
end

"""
    load_data(::SmithDhdt, smith_dir::String; grnd_file=nothing, flt_file=nothing, time=nothing)

Load dh/dt (elevation/thickness change) data from Smith et al. 2020 GeoTIFF files.
`time` is not used: the maps have no time dimension.

# Returns
A `NamedTuple`: `(grnd_xx, grnd_yy, grnd_dhdt, flt_xx, flt_yy, flt_dhdt)`,
or `nothing` if the files cannot be found.
"""
function load_data(::SmithDhdt, smith_dir::String; grnd_file = nothing, flt_file = nothing, time = nothing)
    # Helper function to load a single file
    function load_single_file(filename)
        dhdt_raw = ArchGDAL.read(filename) do dataset
            ArchGDAL.read(dataset, 1)  # Read band 1
        end

        coord_info = geotiff_read_axis_only(filename)

        # Calculate pixel centre coordinates (PIXEL IS AREA, coordinate is North West corner)
        x = [coord_info.info.map_info.mapx + coord_info.info.map_info.dx * (i - 0.5) for i in 1:coord_info.info.samples]
        y = [coord_info.info.map_info.mapy - coord_info.info.map_info.dy * (i - 0.5) for i in 1:coord_info.info.lines]

        # Create coordinate grids equivalent to MATLAB's ndgrid(flip(y), x)
        yy = repeat(reverse(y), 1, length(x))
        xx = repeat(x', length(y), 1)

        # Transpose dhdt to match coordinate grid shape (height, width)
        # ArchGDAL reads data as (width, height), but we want (height, width) to match xx and yy
        if size(dhdt_raw) == (length(x), length(y))
            dhdt = permutedims(dhdt_raw, (2, 1))
        else
            dhdt = dhdt_raw
        end

        # Flip to match MATLAB behavior
        dhdt_flipped = reverse(dhdt, dims = 1)

        return xx, yy, dhdt_flipped
    end

    # Determine which files to load
    if grnd_file === nothing && flt_file === nothing
        # Load both from default directory. MATLAB (getSmith_dhdt.m) reads the
        # corrected floating product, so match that here for consistency.
        grnd_file = joinpath(smith_dir, "ais_grounded.tif")
        flt_file = joinpath(smith_dir, "ais_floating_corrected.tif")
    end

    # Load files
    if grnd_file !== nothing && flt_file !== nothing
        # Load both files
        if !isfile(grnd_file) || !isfile(flt_file)
            return nothing
        end

        grnd_xx, grnd_yy, grnd_dhdt = load_single_file(grnd_file)
        flt_xx, flt_yy, flt_dhdt = load_single_file(flt_file)

        return (
            grnd_xx = grnd_xx,
            grnd_yy = grnd_yy,
            grnd_dhdt = grnd_dhdt,
            flt_xx = flt_xx,
            flt_yy = flt_yy,
            flt_dhdt = flt_dhdt,
        )
    elseif grnd_file !== nothing
        # Load only grounded file — store in grnd fields, zeros for flt
        if !isfile(grnd_file)
            return nothing
        end
        gxx, gyy, gdhdt = load_single_file(grnd_file)
        return (
            grnd_xx = gxx, grnd_yy = gyy, grnd_dhdt = gdhdt,
            flt_xx = gxx, flt_yy = gyy, flt_dhdt = zeros(size(gdhdt)),
        )
    elseif flt_file !== nothing
        # Load only floating file — store in flt fields, zeros for grnd
        if !isfile(flt_file)
            return nothing
        end
        fxx, fyy, fdhdt = load_single_file(flt_file)
        return (
            grnd_xx = fxx, grnd_yy = fyy, grnd_dhdt = zeros(size(fdhdt)),
            flt_xx = fxx, flt_yy = fyy, flt_dhdt = fdhdt,
        )
    end
end

"""
    load_data(::ESACCIDhdt, filename::String; time = nothing)

Load ESA CCI surface elevation change `SEC` (m/yr), 5-year windows moving by one year.

Each window is placed at its midpoint and chosen by year (`Date(2015, 7)` → the window
with its midpoint in 2015, i.e. 2013–2017); the loader checks the windows against
`Start_time`/`End_time`, and the output's `time_coverage` gives the years the windows
span. The grid is EPSG:3413 (checked against the file's `crs`), with 1D `x`/`y` at
cell centres. Cells without data are `NaN`.

# Returns
A `NamedTuple`: `(x, y, dhdt)` as scattered points.
"""
function load_data(::ESACCIDhdt, filename::String; time = nothing)
    sec, x, y = NCDataset(filename) do ds
        units = ds["SEC"].attrib["units"]
        units == "m/year" || error("Expected SEC in m/year, got $(units).")
        epsg = ds["crs"].attrib["EPSG"]
        epsg == "3413" || error("Expected EPSG:3413, got EPSG:$(epsg).")
        k = years_around(ESACCIDhdt())
        mid, first_year, last_year = year.(ds["time"][:]), year.(ds["Start_time"][:]), year.(ds["End_time"][:])
        all(first_year .== mid .- k) && all(last_year .== mid .+ k) ||
            error("Expected each window to cover its midpoint year ± $(k) years (Start_time/End_time).")
        select_time(ds["SEC"], ds["time"][:], time, :mean; dim = 1, by = year), Float64.(ds["x"][:]), Float64.(ds["y"][:])
    end
    xx = [xi for xi in x, yj in y]
    yy = [yj for xi in x, yj in y]
    return (x = vec(xx), y = vec(yy), dhdt = vec(Float64.(coalesce.(sec, NaN))))
end

"""
    dhdt_on_grid(::SmithDhdt, smith_data, Gh)

Put Smith et al. 2020 dh/dt onto the H-grid. It comes as two products: floating cells
(`surfType == 2`) take the floating one, grounded cells (`surfType == 1` or `4`) the
grounded one, all other cells 0.
"""
function dhdt_on_grid(::SmithDhdt, smith_data, Gh)
    # Interpolate grounded data
    fdhdt_grnd = .!isnan.(smith_data.grnd_dhdt)
    dhdt_grnd = interpolate_to_grid(
        smith_data.grnd_xx[fdhdt_grnd][:],
        smith_data.grnd_yy[fdhdt_grnd][:],
        smith_data.grnd_dhdt[fdhdt_grnd][:],
        Gh.xx, Gh.yy
    )

    # Interpolate floating data
    fdhdt_flt = .!isnan.(smith_data.flt_dhdt)
    dhdt_flt = interpolate_to_grid(
        smith_data.flt_xx[fdhdt_flt][:],
        smith_data.flt_yy[fdhdt_flt][:],
        smith_data.flt_dhdt[fdhdt_flt][:],
        Gh.xx, Gh.yy
    )

    # Combine based on surfType: floating (2) uses flt, grounded (1 or 4) uses grnd
    dhdt = zeros(size(Gh.surfType))
    dhdt[Gh.surfType .== 2] .= dhdt_flt[Gh.surfType .== 2]
    dhdt[(Gh.surfType .== 1) .| (Gh.surfType .== 4)] .= dhdt_grnd[(Gh.surfType .== 1) .| (Gh.surfType .== 4)]
    return dhdt
end

"""
    dhdt_on_grid(::ESACCIDhdt, dhdt_data, Gh)

Put ESA CCI dh/dt onto the H-grid. One product for all ice: grounded and floating
cells (`surfType` 1 or 2) take the nearest value, all other cells 0.
"""
function dhdt_on_grid(::ESACCIDhdt, dhdt_data, Gh)
    on_grid = interpolate_to_grid(dhdt_data.x, dhdt_data.y, dhdt_data.dhdt, Gh.xx, Gh.yy)
    ice = (Gh.surfType .== 1) .| (Gh.surfType .== 2)
    return ifelse.(ice, on_grid, 0.0)
end

"""
    load_data(::ArthernAccumulation, filename::String; time = nothing)

Load Arthern accumulation data from a text file. `time` is not used: the map has
no time dimension.

# Returns
A `NamedTuple`: `(x, y, acc)` — only the fields used downstream.
"""
function load_data(::ArthernAccumulation, filename::String; time = nothing)
    # Read the file content, handling potential Windows line endings
    content = read(filename, String)
    content = replace(content, "\r\n" => "\n")  # Convert Windows to Unix line endings
    content = replace(content, "\r" => "\n")    # Handle old Mac line endings

    # Split into lines and skip header
    lines = split(content, '\n')
    data_lines = lines[22:end]  # Skip 21 header lines (1-indexed)

    # Parse data - handle multiple spaces by splitting on whitespace
    aa_lat = Float64[]
    aa_lon = Float64[]
    aa_x = Float64[]
    aa_y = Float64[]
    aa_acc_raw = Float64[]
    aa_err = Float64[]

    for line in data_lines
        stripped = strip(line)
        isempty(stripped) && continue

        # Split on whitespace (handles multiple spaces)
        parts = split(stripped)
        length(parts) < 6 && continue

        try
            push!(aa_lat, parse(Float64, parts[1]))
            push!(aa_lon, parse(Float64, parts[2]))
            push!(aa_x, parse(Float64, parts[3]))
            push!(aa_y, parse(Float64, parts[4]))
            push!(aa_acc_raw, parse(Float64, parts[5]))
            push!(aa_err, parse(Float64, parts[6]))
        catch e
            # Skip lines that can't be parsed (e.g., malformed data)
            continue
        end
    end

    # Filter out rows where accumulation is NaN
    valid_mask = .!isnan.(aa_acc_raw)

    # Apply mask to all arrays
    aa_lat = aa_lat[valid_mask]
    aa_lon = aa_lon[valid_mask]
    aa_x = aa_x[valid_mask]
    aa_y = aa_y[valid_mask]
    aa_err = aa_err[valid_mask]

    # Convert accumulation from water equivalent to ice equivalent (divide by 917 kg/m³)
    aa_acc = aa_acc_raw[valid_mask] ./ 917.0

    return (x = aa_x, y = aa_y, acc = aa_acc)
end

"""
    load_data(::CISSEMBEL, folder::String; time = nothing)

Load CISSEMBEL surface mass balance (DMI): the yearly files
`era5_hclim_cissembel_smb_<year>_6h_GrIS.nc` in `folder`, opened together along time.

`smb` (kg m⁻² s⁻¹, 6-hourly means) is averaged over the chosen `time` and converted to
m ice/yr. The files have only 2D `lat`/`lon`, so the cells are projected to EPSG:3413
and returned as scattered points. Cells outside the ice-sheet mask are `NaN`.

# Returns
A `NamedTuple`: `(x, y, acc)`, like the other accumulation sources.
"""
function load_data(::CISSEMBEL, folder::String; time = nothing)
    files = filter(f -> startswith(basename(f), "era5_hclim_cissembel_smb_") && endswith(f, ".nc"), readdir(folder; join = true))
    isempty(files) && error("No CISSEMBEL files (era5_hclim_cissembel_smb_<year>_6h_GrIS.nc) in $(folder).")

    smb, lon, lat = NCDataset(files, aggdim = "time") do ds
        units = ds["smb"].attrib["units"]
        units == "kg m-2 s-1" || error("Expected smb in kg m-2 s-1, got $(units).")
        select_time(ds["smb"], ds["time"][:], time, :mean), ds["lon"][:, :], ds["lat"][:, :]
    end

    # kg m⁻² s⁻¹ → m ice/yr (ice density as in ConstructorParams)
    seconds_per_year = 365.25 * 24 * 3600
    acc = coalesce.(smb, NaN) .* seconds_per_year ./ 918.0
    x, y = project_lonlat(lon, lat, 3413)
    return (x = vec(x), y = vec(y), acc = vec(acc))
end

"""
    load_data(::ZwallyBasins, filename::String)

Load Zwally drainage basins from a MATLAB .mat file.

# Returns
A `NamedTuple`: `(xx, yy, basins)` — filtered to points where basins > 0.
"""
function load_data(::ZwallyBasins, filename::String)
    return matopen(filename) do mat_file
        xx_zwally_full = read(mat_file, "xxZwallyBasins")
        yy_zwally_full = read(mat_file, "yyZwallyBasins")
        zwally_basins_full = read(mat_file, "ZwallyBasins")

        # Filter to only include points where ZwallyBasins > 0
        valid_mask = zwally_basins_full .> 0

        # Apply mask - works for both 1D and 2D arrays
        xx_zwally = xx_zwally_full[valid_mask]
        yy_zwally = yy_zwally_full[valid_mask]
        zwally_basins = zwally_basins_full[valid_mask]

        return (xx = xx_zwally, yy = yy_zwally, basins = zwally_basins)
    end
end

"""
    basins_on_grid(source, filename, Gh)

Drainage basin ID for every H-grid cell, or `nothing` if the source loads no data.

Point-based sources are loaded with `load_data` and put onto the grid by
nearest neighbour.
"""
function basins_on_grid(source::DataSource, filename::String, Gh)
    basins_data = load_data(source, filename)
    basins_data === nothing && return nothing
    return interpolate_to_grid(basins_data.xx, basins_data.yy, basins_data.basins, Gh.xx, Gh.yy)
end

"""
    basins_on_grid(::MouginotBasins, filename, Gh)

Rasterise the Mouginot & Rignot (2019) Greenland basins straight onto the H-grid.

Each cell gets the position in `region_names` of the region its centre lies in,
or 0 outside all regions. Peripheral ice caps (`NAME` starting with `ICE_CAPS`)
are left out.
"""
function basins_on_grid(source::MouginotBasins, filename::String, Gh)
    xmin, ymin = Gh.x0, Gh.y0
    xmax, ymax = Gh.x0 + Gh.nx * Gh.dx, Gh.y0 + Gh.ny * Gh.dy

    basins = zeros(Gh.nx, Gh.ny)
    ArchGDAL.read(filename) do dataset
        for (id, region) in enumerate(region_names(source))
            options = [
                "-burn", "1",
                "-where", "SUBREGION1 = '$region' AND NAME NOT LIKE 'ICE_CAPS%'",
                "-te", string(xmin), string(ymin), string(xmax), string(ymax),
                "-tr", string(Gh.dx), string(Gh.dy),
                "-ot", "Byte", "-of", "MEM",
            ]
            inside = ArchGDAL.gdalrasterize(dataset, options) do raster
                ArchGDAL.read(raster, 1)
            end
            # GDAL rows run north to south; the H-grid's y runs south to north
            basins[reverse(inside, dims = 2) .> 0] .= id
        end
    end
    return basins
end

"""
    region_extent(source, filename, basins)

The bounding box `(xmin, xmax, ymin, ymax)` of the chosen basins, in the basin source's
projection, or `nothing` for the whole domain.

For the Mouginot basins: the box around the chosen regions' polygons, without the
peripheral ice caps (as in `basins_on_grid`). `basins` are region names (`["CE"]`) or
their numbers. Other sources: `nothing`.
"""
region_extent(::DataSource, filename::String, basins) = nothing

function region_extent(source::MouginotBasins, filename::String, basins)
    names = region_names(source)[basin_numbers(source, basins)]
    regions = join(("'$(name)'" for name in names), ", ")
    xmin, xmax, ymin, ymax = Inf, -Inf, Inf, -Inf
    ArchGDAL.read(filename) do dataset
        layer = ArchGDAL.getlayer(dataset, 0)
        ArchGDAL.setattributefilter!(layer, "SUBREGION1 IN ($(regions)) AND NAME NOT LIKE 'ICE_CAPS%'")
        for feature in layer
            e = ArchGDAL.envelope(ArchGDAL.getgeom(feature))
            xmin, xmax = min(xmin, e.MinX), max(xmax, e.MaxX)
            ymin, ymax = min(ymin, e.MinY), max(ymax, e.MaxY)
        end
    end
    isfinite(xmin) || error("No basin polygons for $(names) in $(filename).")
    return (xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax)
end

"""
    load_data(::FrankTemps, filename::String)

Load Frank temperature data from a MATLAB .mat file.

# Returns
A `NamedTuple`: `(temps, xx, yy, sigma)` — same shape as `load_data(::BISICLESTemps, …)`.
"""
function load_data(::FrankTemps, filename::String)
    return matopen(filename) do mat_file
        FranksTemps = read(mat_file, "FranksTemps")
        xxTemp = read(mat_file, "xxTemp")
        yyTemp = read(mat_file, "yyTemp")
        sigmaTemp = read(mat_file, "sigmaTemp")

        return (
            temps = FranksTemps,
            xx = xxTemp,
            yy = yyTemp,
            sigma = vec(sigmaTemp),
        )
    end
end

# ── Interpolation ────────────────────────────────────────────────────

"""
    interpolate_regular_grid_nearest(xs, ys, values, xi, yi)

Nearest-neighbour interpolation from a **regular** source grid onto arbitrary
target points, using MATLAB-compatible round-half-up tie-breaking to match
`TriScatteredInterp(...,'nearest')` behaviour.

- `xs`, `ys`: 1-D uniformly-spaced source coordinate vectors (any order).
- `values`: 2-D array of size `(length(xs), length(ys))`.
- `xi`, `yi`: target coordinates (any shape).

Target points outside the source bounding box receive `NaN`,
matching MATLAB's convex-hull-extrapolation behaviour.
"""
function interpolate_regular_grid_nearest(
        xs::AbstractVector, ys::AbstractVector,
        values::AbstractMatrix, xi, yi
    )
    dx_s = xs[2] - xs[1]   # source spacing (signed)
    dy_s = ys[2] - ys[1]
    nx_s = length(xs)
    ny_s = length(ys)

    xi_flat = vec(xi)
    yi_flat = vec(yi)
    result_flat = Vector{Float64}(undef, length(xi_flat))

    @inbounds for k in eachindex(xi_flat)
        # Fractional 1-based index in source grid
        fi = (xi_flat[k] - xs[1]) / dx_s + 1.0
        fj = (yi_flat[k] - ys[1]) / dy_s + 1.0
        # Outside convex hull → NaN (mirrors MATLAB TriScatteredInterp)
        if fi < 0.5 || fi > nx_s + 0.5 || fj < 0.5 || fj > ny_s + 0.5
            result_flat[k] = NaN
        else
            # MATLAB-style round-half-up: floor(f + 0.5) rather than
            # Julia's banker's rounding which round-half-to-even.
            i = clamp(floor(Int, fi + 0.5), 1, nx_s)
            j = clamp(floor(Int, fj + 0.5), 1, ny_s)
            result_flat[k] = values[i, j]
        end
    end

    return reshape(result_flat, size(xi))
end

"""
    interpolate_to_grid(x, y, values, xi, yi; max_dist=Inf)

Interpolate scattered data to a grid using nearest-neighbour search (KDTree).
Equivalent to MATLAB's TriScatteredInterp / scatteredInterpolant with 'nearest'.

- `max_dist`: target points farther than this from any source point receive `NaN`.
"""
function interpolate_to_grid(x, y, values, xi, yi; max_dist = Inf)
    # Flatten target grid coordinates
    xi_flat = vec(xi)
    yi_flat = vec(yi)

    # Strip NaN source points — a NaN-valued source point must never be chosen
    # as the nearest neighbour for a target that has valid data nearby.
    valid = .!isnan.(values)
    if !any(valid)
        return fill(NaN, size(xi))
    end
    x_v = x[valid]
    y_v = y[valid]
    values_v = values[valid]

    # Build KDTree for efficient nearest neighbor search
    points = hcat(x_v, y_v)
    tree = KDTree(points')

    # Find nearest neighbors and distances for each target point
    indices, dists = knn(tree, hcat(xi_flat, yi_flat)', 1, true)

    # Extract values at nearest neighbors; mask out points beyond max_dist
    result_flat = [
        dists[i][1] <= max_dist ? values_v[indices[i][1]] : NaN
            for i in eachindex(indices)
    ]

    # Reshape to match target grid
    return reshape(result_flat, size(xi))
end

# ── Temperature interpolation (dispatch per source) ──────────────────

"""
    interpolate_temperature(source::TemperatureSource, temp_data, Gh)

Interpolate raw temperature data onto the H-grid.  Each concrete
`TemperatureSource` subtype implements its own method so that
source-specific pre-processing (masking, grid construction, etc.)
is handled through dispatch rather than if/else chains.

# Returns
`(temperature, sigmas)` where `temperature` is `(nσ, nx, ny)` and
`sigmas` is a 1-D vector of sigma levels.
"""
function interpolate_temperature end   # forward declaration for docstring

"""
    interpolate_temperature(::FrankTemps, temp_data, Gh)

FranksTemps stores `(sigma_levels, ny, nx)`.  `xx` / `yy` are 1-D
vectors that can be passed straight to `interpolate_to_grid`.
"""
function interpolate_temperature(::FrankTemps, temp_data, Gh)
    temps_raw = temp_data.temps
    sigmas = temp_data.sigma

    temperature = zeros(size(temps_raw, 1), Gh.nx, Gh.ny)
    for i in 1:size(temps_raw, 1)
        temperature[i, :, :] = interpolate_to_grid(
            temp_data.xx[:], temp_data.yy[:], temps_raw[i, :, :][:],
            Gh.xx, Gh.yy
        )
    end
    return temperature, sigmas
end

"""
    interpolate_temperature(::BISICLESTemps, temp_data, Gh)

BISICLES stores `(sigma_levels, ny, nx)` with 1-D coordinate vectors.
Values above 273.148 K are treated as invalid ocean fill and masked
before interpolation.

Matches MATLAB (`initBedmachineV3.m`): masking is applied **per sigma
level** (not cumulatively), then each level is interpolated with
`scatteredInterpolant(..., 'nearest', 'nearest')` — i.e. plain
nearest-neighbour interpolation with nearest-neighbour extrapolation
(no NaN outside the convex hull). `interpolate_to_grid` with the
default `max_dist = Inf` reproduces this exactly.
"""
function interpolate_temperature(::BISICLESTemps, temp_data, Gh)
    temps_raw = temp_data.temps
    sigmas = temp_data.sigma

    bisicles_x = temp_data.xx
    bisicles_y = temp_data.yy

    bisicles_yy = repeat(bisicles_y, 1, length(bisicles_x))
    bisicles_xx = repeat(bisicles_x', length(bisicles_y), 1)

    temperature = zeros(length(sigmas), Gh.nx, Gh.ny)

    for i in 1:length(sigmas)
        # Per-level ocean masking (matches MATLAB: this_temp(this_temp>273.148)=NaN)
        this_temp = temps_raw[i, :, :]
        this_temp[this_temp .> 273.148] .= NaN

        valid_mask = .!isnan.(this_temp)
        xx_valid = bisicles_xx[valid_mask]
        yy_valid = bisicles_yy[valid_mask]
        temp_valid = this_temp[valid_mask]

        if length(temp_valid) == 0
            @warn "No valid temperature data at sigma level $i"
            continue
        end

        # Plain nearest-neighbour over valid points, matching MATLAB's
        # scatteredInterpolant(..., 'nearest', 'nearest').
        temperature[i, :, :] = interpolate_to_grid(xx_valid, yy_valid, temp_valid, Gh.xx, Gh.yy)
    end
    return temperature, sigmas
end

"""
    load_data(::SurfaceTempColumn, ::String)

No file: the placeholder is built from the surface temperature in
`interpolate_temperature`.
"""
load_data(::SurfaceTempColumn, ::String) = nothing

"""
    interpolate_temperature(::SurfaceTempColumn, temp_data, Gh)

Placeholder 3-D temperature: the mean annual surface temperature `Gh.Tma` at every
sigma level (0, 0.1, …, 1), capped at 273.15 K because ice can't be warmer than its
melting point. Every level is the same, so the sigma direction doesn't matter.
"""
function interpolate_temperature(::SurfaceTempColumn, temp_data, Gh)
    sigmas = collect(0.0:0.1:1.0)
    column = min.(Gh.Tma, 273.15)
    temperature = repeat(reshape(column, 1, size(column)...), length(sigmas), 1, 1)
    return temperature, sigmas
end

# ── NoData fallback methods ───────────────────────────────────────────

"""
    load_data(::NoData, ::String; kwargs...)

Generic no-op: returns `nothing` when a category is disabled.
"""
load_data(::NoData, ::String; kwargs...) = nothing

end # module
