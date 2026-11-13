# Compares two trajectory files of the same particles (e.g. device "cpu" and
# "cuda"): per output time, separation of each particle between the two runs,
# and the statistics of each cloud.
#     julia --project=<enoch> compare_po.jl work/cpu/traj_po_m001.nc work/cuda/traj_po_m001.nc
using NCDatasets

const R_KM = 6371.229

# Great-circle distance (km) between two points in degrees.
function distance_km(lon1, lat1, lon2, lat2)
    φ1, φ2 = deg2rad(lat1), deg2rad(lat2)
    a = sin((φ2 - φ1) / 2)^2 + cos(φ1) * cos(φ2) * sin(deg2rad(lon2 - lon1) / 2)^2
    return 2R_KM * asin(min(1.0, sqrt(a)))
end

quant(x, q) = isempty(x) ? NaN : sort(x)[clamp(ceil(Int, q * length(x)), 1, length(x))]
mean(x) = isempty(x) ? NaN : sum(x) / length(x)
std(x) = length(x) < 2 ? NaN : sqrt(sum(abs2, x .- mean(x)) / (length(x) - 1))
fmt(x; d = 3) = isnan(x) ? "-" : string(round(x; sigdigits = d))

read_run(path) = NCDataset(path) do ds
    (lon = ds["lon"].var[:, :], lat = ds["lat"].var[:, :], depth = ds["depth"].var[:, :],
     status = ds["status"].var[:])
end

function main(path_a, path_b)
    a, b = read_run(path_a), read_run(path_b)
    size(a.lon) == size(b.lon) || error("the two files do not hold the same particles and outputs")
    nobs, n = size(a.lon)
    println("A = $path_a\nB = $path_b\n$n particles, $nobs outputs\n")
    names = ("not_released", "active", "lost_coast", "lost_bottom", "lost_open_boundary", "completed")
    for (s, name) in enumerate(names)
        na, nb = count(==(s - 1), a.status), count(==(s - 1), b.status)
        (na > 0 || nb > 0) && println("status $name: A $na, B $nb")
    end
    println("same final status: ", count(a.status .== b.status), " of $n\n")
    println("| output | both valid | identical (< 1 m, < 1 cm) | separation median (km) | 99 % (km) | max (km) | |Δdepth| 99 % (m) | mean depth A / B (m) | std lon A / B (°) | std lat A / B (°) |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    for t in 1:nobs
        ok = [isfinite(a.lon[t, p]) && isfinite(b.lon[t, p]) for p in 1:n]
        idx = findall(ok)
        sep = [distance_km(a.lon[t, p], a.lat[t, p], b.lon[t, p], b.lat[t, p]) for p in idx]
        dz = [abs(Float64(a.depth[t, p]) - b.depth[t, p]) for p in idx]
        same = count(i -> sep[i] < 1e-3 && dz[i] < 1e-2, eachindex(idx))
        va = filter(p -> isfinite(a.lon[t, p]), 1:n)
        vb = filter(p -> isfinite(b.lon[t, p]), 1:n)
        col(x, v) = Float64.(x[t, v])
        println("| $(t - 1) | $(length(idx)) | $(fmt(same / max(1, length(idx)))) | ",
                "$(fmt(quant(sep, 0.5))) | $(fmt(quant(sep, 0.99))) | $(fmt(isempty(sep) ? NaN : maximum(sep))) | ",
                "$(fmt(quant(dz, 0.99))) | $(fmt(mean(col(a.depth, va)))) / $(fmt(mean(col(b.depth, vb)))) | ",
                "$(fmt(std(col(a.lon, va)))) / $(fmt(std(col(b.lon, vb)))) | $(fmt(std(col(a.lat, va)))) / $(fmt(std(col(b.lat, vb)))) |")
    end
end

length(ARGS) == 2 || error("usage: julia compare_po.jl <trajectory file A> <trajectory file B>")
main(ARGS...)
