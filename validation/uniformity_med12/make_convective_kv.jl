# W file of member 001 with a synthetic convective Kv (INSTRUCT11, Part B):
# voavt = 10 m²/s at the W levels shallower than 800 m in the ocean columns of
# the South Adriatic Pit (17°E–19°E, 41.3°N–42.3°N), both records; elsewhere
# as in the file. The summer files have no convection; this tests the
# well-mixed treatment on the MED12 grid.
#
#   julia --project=../.. make_convective_kv.jl     (writes output/data_convective/)

using NCDatasets
src = "data/001ENS04_5d_19790627_19790706_gridW_.nc"
dir = mkpath("output/data_convective")
dst = joinpath(dir, basename(src))
cp(src, dst; force = true)
chmod(dst, 0o644)
mesh = NCDataset("data/mesh_mask_MED12_v75_full.nc")
lon, lat = mesh["glamt"].var[:, :, 1], mesh["gphit"].var[:, :, 1]
tmask = mesh["tmask"].var[:, :, :, 1]
gdepw = mesh["gdepw_1d"].var[:, 1]
close(mesh)
NCDataset(dst, "a") do ds
    kv = ds["voavt"].var[:, :, :, :]
    n = 0
    for j in axes(lon, 2), i in axes(lon, 1)
        (17 <= lon[i, j] <= 19 && 41.3 <= lat[i, j] <= 42.3 && tmask[i, j, 1] == 1) || continue
        for k in axes(kv, 3)
            gdepw[k] < 800 && tmask[i, j, k] == 1 && (kv[i, j, k, :] .= 10.0; n += 1)
        end
    end
    ds["voavt"].var[:, :, :, :] = kv
    println("voavt = 10 m²/s at $n W points (per record) -> $dst")
end
for g in ("U", "V")
    f = "001ENS04_5d_19790627_19790706_grid$(g)_.nc"
    ln = joinpath(dir, f)
    islink(ln) || symlink(abspath(joinpath("data", f)), ln)
end
