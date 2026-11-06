# Parameter schema of the axisymmetric vortex generator (`enoch vortex`).

const VORTEX_GRID_CHECKS = Function[
    p -> p["grid"]["lon_max_deg"] > p["grid"]["lon_min_deg"] ? nothing :
         "[grid] lon_max_deg must be larger than lon_min_deg",
    p -> p["grid"]["lat_max_deg"] > p["grid"]["lat_min_deg"] ? nothing :
         "[grid] lat_max_deg must be larger than lat_min_deg",
]

const VORTEX_SCHEMA = ParameterSchema(
    "vortex",
    "Generate an analytic axisymmetric vortex (grid + velocity + tracer, NEMO-like NetCDF files).",
    [
        "vortex" => [
            ParameterSpec("profile", String, "gaussian";
                          allowed = ["gaussian", "solid_body"],
                          description = "angular velocity profile ω(α)"),
            ParameterSpec("rotation", String, "counterclockwise";
                          allowed = ["counterclockwise", "clockwise"],
                          description = "sense of rotation seen from above the sea surface"),
            ParameterSpec("center_lon_deg", Float64, 0.0; units = "deg",
                          description = "longitude of the vortex centre"),
            ParameterSpec("center_lat_deg", Float64, 45.0; units = "deg", bounds = (-90, 90),
                          description = "latitude of the vortex centre"),
            ParameterSpec("period_s", Float64, 864000.0; units = "s", bounds = (1, 1e12),
                          description = "solid_body only: rotation period, identical for all particles"),
            ParameterSpec("max_speed_m_s", Float64, 1.0; units = "m s-1", bounds = (1e-12, 1e3),
                          description = "gaussian only: maximum speed Vmax"),
            ParameterSpec("radius_max_deg", Float64, 2.0; units = "deg", bounds = (1e-6, 89),
                          description = "gaussian only: angular distance αm of maximum speed"),
        ],
        "grid" => [
            ParameterSpec("type", String, "regular"; allowed = ["regular", "rotated"],
                          description = "regular lon-lat grid, or grid regular in rotated coordinates (curvilinear)"),
            ParameterSpec("rotation_center_lon_deg", Float64, 0.0; units = "deg",
                          description = "rotated only: geographic longitude of the rotated origin (0, 0)"),
            ParameterSpec("rotation_center_lat_deg", Float64, 0.0; units = "deg", bounds = (-90, 90),
                          description = "rotated only: geographic latitude of the rotated origin (0, 0)"),
            ParameterSpec("rotation_tilt_deg", Float64, 0.0; units = "deg",
                          description = "rotated only: tilt of the grid lines about the rotated origin"),
            ParameterSpec("lon_min_deg", Float64, -10.0; units = "deg",
                          description = "longitude of the westernmost T points (rotated coordinates if rotated)"),
            ParameterSpec("lon_max_deg", Float64, 10.0; units = "deg",
                          description = "longitude of the easternmost T points"),
            ParameterSpec("lat_min_deg", Float64, 35.0; units = "deg", bounds = (-90, 90),
                          description = "latitude of the southernmost T points"),
            ParameterSpec("lat_max_deg", Float64, 55.0; units = "deg", bounds = (-90, 90),
                          description = "latitude of the northernmost T points"),
            ParameterSpec("dlon_deg", Float64, 0.1; units = "deg", bounds = (1e-6, 90),
                          description = "longitude spacing"),
            ParameterSpec("dlat_deg", Float64, 0.1; units = "deg", bounds = (1e-6, 90),
                          description = "latitude spacing"),
            ParameterSpec("nz", Int, 3; bounds = (1, 10000),
                          description = "number of vertical levels"),
            ParameterSpec("depth_max_m", Float64, 300.0; units = "m", bounds = (1e-6, 1e5),
                          description = "depth of the bottom (uniform layers)"),
            ParameterSpec("land_border", Bool, true;
                          description = "outermost row of T cells is land (closed domain)"),
            ParameterSpec("earth_radius_m", Float64, DEFAULT_EARTH_RADIUS_M; units = "m",
                          bounds = (1, 1e8),
                          description = "radius of the sphere (default: NEMO value)"),
        ],
        "time" => [
            ParameterSpec("nt", Int, 11; bounds = (1, 10^8),
                          description = "number of time records (the field is steady)"),
            ParameterSpec("dt_s", Float64, 259200.0; units = "s", bounds = (1e-6, 1e12),
                          description = "interval between time records"),
            ParameterSpec("time_origin", String, "2000-01-01 00:00:00";
                          description = "origin of the time axis, written as 'seconds since <time_origin>'"),
        ],
        "output" => [
            ParameterSpec("directory", String, "vortex_output";
                          description = "output directory (relative paths: from the current working directory)"),
            ParameterSpec("prefix", String, "vortex";
                          description = "prefix of output file names"),
            ParameterSpec("records_per_file", Int, 0; bounds = (0, 10^8),
                          description = "time records per field file; 0 = all records in one file"),
            ParameterSpec("overwrite", Bool, false;
                          description = "overwrite existing output files"),
        ],
    ];
    checks = [
        VORTEX_GRID_CHECKS...,
        p -> occursin(r"^[A-Za-z0-9_.-]+$", p["output"]["prefix"]) ? nothing :
             "[output] prefix may only contain letters, digits, '_', '.', '-'",
    ],
)

register_schema!(VORTEX_SCHEMA)
