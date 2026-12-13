# Standalone seed ePSF from a kept roman_crowdphot job folder (see epsf_seed.jl):
#   julia --project=$(python -c "import juliapkg; print(juliapkg.project())") \
#       src/roman_crowdphot_jl/build_epsf.jl JOBDIR OUTDIR [key=value ...]
# Keys: fwhm n_psf psf_rad fit_rad oversampling iso_ratio bkg_mesh fit_bkg maxiters sigma.
# Writes OUTDIR/epsf.f32 (oversampled stamp, row = y), epsf.toml, stars.csv.

using TOML, Printf
include(joinpath(@__DIR__, "epsf_seed.jl"))

function read_raw(path, T, ny, nx)
    a = Array{T}(undef, nx, ny)
    open(io -> read!(io, a), path)
    return permutedims(a)
end

function main(jobdir, outdir, opts)
    mkpath(outdir)
    job = TOML.parsefile(joinpath(jobdir, "job.toml"))
    ny, nx = job["ny"], job["nx"]
    img = Float64.(read_raw(joinpath(jobdir, "data.f32"), Float32, ny, nx))
    bad = read_raw(joinpath(jobdir, "bad.u8"), UInt8, ny, nx) .!= 0
    kw = Dict{Symbol, Any}()
    for (k, T) in (("fwhm", Float64), ("n_psf", Int), ("psf_rad", Int), ("fit_rad", Int),
                   ("oversampling", Int), ("iso_ratio", Float64), ("bkg_mesh", Int),
                   ("maxiters", Int), ("sigma", Float64))
        haskey(opts, k) && (kw[Symbol(k)] = parse(T, opts[k]))
    end
    haskey(opts, "fit_bkg") && (kw[:fit_bkg] = opts["fit_bkg"] == "true")
    s = build_seed_epsf(img, bad, .!isfinite.(img); kw...)
    d = s.data
    open(io -> write(io, Float32.(permutedims(d))), joinpath(outdir, "epsf.f32"), "w")
    open(joinpath(outdir, "epsf.toml"), "w") do io
        TOML.print(io, Dict("ny" => size(d, 1), "nx" => size(d, 2), "origin_y" => s.origin_y,
            "origin_x" => s.origin_x, "oversampling" => s.oversampling, "n_stars" => s.n_stars,
            "n_used" => s.n_used, "iterations" => s.iterations, "n_peaks" => s.n_peaks,
            "crowdphot" => string(pkgversion(CrowdPhot))))
    end
    open(joinpath(outdir, "stars.csv"), "w") do io
        println(io, "y,x,flux,used")
        for k in eachindex(s.y)
            @printf(io, "%.4f,%.4f,%.6g,%d\n", s.y[k], s.x[k], s.flux[k], s.used[k])
        end
    end
end

jobdir, outdir = ARGS[1], ARGS[2]
main(jobdir, outdir, Dict(split(a, '=', limit = 2)[1] => split(a, '=', limit = 2)[2] for a in ARGS[3:end]))
