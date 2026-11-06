# Writing NEMO-like NetCDF files (mesh_mask and gridded fields).
#
# Layout (as shown by ncdump, slowest dimension first):
#   mesh_mask: glamX(t, y, x), gphiX(t, y, x), e1X, e2X (t, y, x) for X = t,u,v,f;
#              e3t_0, e3u_0, e3v_0, gdept_0, gdepw_0 (t, z, y, x);
#              gdept_1d, gdepw_1d, e3t_1d (t, z); tmask, umask, vmask, fmask (t, z, y, x).
#   fields:    var(time_counter, depthX, y, x), nav_lon/nav_lat(y, x), depthX(depthX),
#              time_counter(time_counter) in "seconds since <origin>".
# NCDatasets takes dimension names in Julia (column-major) order, i.e. reversed.
# This mimics NEMO/XIOS conventions; compatibility with real NEMO files must be
# checked when the NEMO reader is written (variable names vary between versions).

const DEPTH_DIMENSION = Dict(:t => "deptht", :u => "depthu", :v => "depthv", :w => "depthw")

function check_writable(path, overwrite)
    if isfile(path)
        overwrite || throw(ArgumentError("output file exists (set overwrite = true): $path"))
        rm(path)
    end
    return path
end

function write_global_attributes!(ds, attributes)
    for (name, value) in attributes
        ds.attrib[name] = value isa Bool ? string(value) : value
    end
end

"""
    write_nemo_mesh_mask(path, grid; attributes=Dict(), overwrite=false)

Write the grid description of `grid` in a NEMO-like `mesh_mask` file.
"""
function write_nemo_mesh_mask(path, g::RegularLonLatCGrid; attributes = Dict{String, Any}(),
                              overwrite = false)
    check_writable(path, overwrite)
    nx, ny, nz = g.nx, g.ny, g.nz
    NCDataset(path, "c") do ds
        defDim(ds, "x", nx)
        defDim(ds, "y", ny)
        defDim(ds, "z", nz)
        defDim(ds, "t", 1)
        write_global_attributes!(ds, attributes)

        for point in (:t, :u, :v, :f)
            p = string(point)
            defVar(ds, "glam$p", reshape(glam(g, point), nx, ny, 1), ("x", "y", "t");
                   attrib = ["units" => "degrees_east", "long_name" => "longitude of $(uppercase(p)) points"])
            defVar(ds, "gphi$p", reshape(gphi(g, point), nx, ny, 1), ("x", "y", "t");
                   attrib = ["units" => "degrees_north", "long_name" => "latitude of $(uppercase(p)) points"])
            defVar(ds, "e1$p", reshape(e1(g, point), nx, ny, 1), ("x", "y", "t");
                   attrib = ["units" => "m", "long_name" => "zonal scale factor at $(uppercase(p)) points"])
            defVar(ds, "e2$p", reshape(e2(g, point), nx, ny, 1), ("x", "y", "t");
                   attrib = ["units" => "m", "long_name" => "meridional scale factor at $(uppercase(p)) points"])
        end

        dz = layer_thicknesses(g)
        e3 = repeat(reshape(dz, 1, 1, nz, 1), nx, ny, 1, 1)
        for name in ("e3t_0", "e3u_0", "e3v_0")
            defVar(ds, name, e3, ("x", "y", "z", "t");
                   attrib = ["units" => "m", "long_name" => "vertical scale factor"])
        end
        dt3 = repeat(reshape(depth_t(g), 1, 1, nz, 1), nx, ny, 1, 1)
        dw3 = repeat(reshape(depth_w(g), 1, 1, nz, 1), nx, ny, 1, 1)
        defVar(ds, "gdept_0", dt3, ("x", "y", "z", "t");
               attrib = ["units" => "m", "positive" => "down", "long_name" => "depth of T points"])
        defVar(ds, "gdepw_0", dw3, ("x", "y", "z", "t");
               attrib = ["units" => "m", "positive" => "down", "long_name" => "depth of W points"])
        defVar(ds, "gdept_1d", reshape(depth_t(g), nz, 1), ("z", "t");
               attrib = ["units" => "m", "positive" => "down"])
        defVar(ds, "gdepw_1d", reshape(depth_w(g), nz, 1), ("z", "t");
               attrib = ["units" => "m", "positive" => "down"])
        defVar(ds, "e3t_1d", reshape(dz, nz, 1), ("z", "t"); attrib = ["units" => "m"])

        for point in (:t, :u, :v, :f)
            defVar(ds, "$(point)mask", reshape(point_mask(g, point), nx, ny, nz, 1),
                   ("x", "y", "z", "t"); attrib = ["long_name" => "land-sea mask (1 = ocean)"])
        end
    end
    return path
end

"""
    write_nemo_field(path, grid, point, name, field, times; units, long_name,
                     time_origin, attributes=Dict(), overwrite=false)

Write `field` (nx, ny, nz, nt), located at grid points `point` (`:t`, `:u`,
`:v` or `:w`), as variable `name` with time axis `times` [s since `time_origin`].
"""
function write_nemo_field(path, g::RegularLonLatCGrid, point::Symbol, name, field, times;
                          units, long_name, time_origin, attributes = Dict{String, Any}(),
                          overwrite = false)
    nt = length(times)
    size(field) == (g.nx, g.ny, g.nz, nt) ||
        throw(DimensionMismatch("field size $(size(field)) ≠ $((g.nx, g.ny, g.nz, nt))"))
    horizontal = point === :w ? :t : point       # W points lie above T points
    depth = point === :w ? depth_w(g) : depth_t(g)
    zdim = DEPTH_DIMENSION[point]

    check_writable(path, overwrite)
    NCDataset(path, "c") do ds
        defDim(ds, "x", g.nx)
        defDim(ds, "y", g.ny)
        defDim(ds, zdim, g.nz)
        defDim(ds, "time_counter", Inf)   # unlimited
        write_global_attributes!(ds, attributes)

        defVar(ds, "nav_lon", glam(g, horizontal), ("x", "y"); attrib = ["units" => "degrees_east"])
        defVar(ds, "nav_lat", gphi(g, horizontal), ("x", "y"); attrib = ["units" => "degrees_north"])
        defVar(ds, zdim, depth, (zdim,); attrib = ["units" => "m", "positive" => "down"])
        tc = defVar(ds, "time_counter", Float64, ("time_counter",);
                    attrib = ["units" => "seconds since $time_origin", "calendar" => "standard",
                              "axis" => "T"])
        tc.var[1:nt] = collect(Float64, times)   # raw values, no date conversion
        defVar(ds, name, field, ("x", "y", zdim, "time_counter");
               attrib = ["units" => units, "long_name" => long_name])
    end
    return path
end
