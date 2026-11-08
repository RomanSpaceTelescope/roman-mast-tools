# Build an ePSF from one very crowded SCA with CrowdPhot's own builder
# (Anderson & King 2000 residual stacking, CrowdPhot.PSF.fit_psf), with no
# starting PSF: matched-filter detection -> morphology -> pick_psf_stars -> keep
# only stars that dominate their own cutout -> fit_psf.
#
#   julia --project=julia/crowdphot julia/crowdphot/build_epsf.jl JOBDIR OUTDIR [key=value ...]
#
# JOBDIR = a roman_crowdphot job folder (data.f32, err.f32, bad.u8, job.toml;
# `roman-phot --crowdphot-keep` leaves one). Keys: fwhm (2.0 px), n_psf (3000),
# psf_rad (8), fit_rad (4), oversampling (4), iso_ratio (30: every catalogued
# neighbour within psf_rad+1.5 px must be this many times fainter), bkg_mesh
# (128), fit_bkg (true), maxiters (8), sigma (5).
# Writes OUTDIR/epsf.f32 (oversampled stamp, row = y), epsf.toml (shape, origin,
# oversampling, stars used) and stars.csv (y, x, flux, used; 1-based pixels).

using CrowdPhot, Statistics, TOML, Printf
using CrowdPhot.PSF

function read_raw(path, T, ny, nx)
    a = Array{T}(undef, nx, ny)
    open(io -> read!(io, a), path)
    return permutedims(a)
end

function main(jobdir, outdir, opts)
    mkpath(outdir)
    o(k, d) = haskey(opts, k) ? parse(typeof(d), opts[k]) : d
    fwhm = o("fwhm", 2.0); n_psf = o("n_psf", 3000); psf_rad = o("psf_rad", 8)
    fit_rad = o("fit_rad", 4); os = o("oversampling", 4); iso = o("iso_ratio", 30.0)
    mesh = o("bkg_mesh", 128); maxiters = o("maxiters", 8); sigma = o("sigma", 5.0)
    fit_bkg = haskey(opts, "fit_bkg") ? opts["fit_bkg"] == "true" : true

    job = TOML.parsefile(joinpath(jobdir, "job.toml"))
    ny, nx = job["ny"], job["nx"]
    t0 = time()
    img = Float64.(read_raw(joinpath(jobdir, "data.f32"), Float32, ny, nx))
    err = Float64.(read_raw(joinpath(jobdir, "err.f32"), Float32, ny, nx))
    bad = read_raw(joinpath(jobdir, "bad.u8"), UInt8, ny, nx) .!= 0
    coverage_mask = .!isfinite.(img)
    badmask = bad .| coverage_mask
    img[coverage_mask] .= NaN

    bkg = Background2D(img, mesh; coverage_mask, fill_value = NaN)
    sub = img .- bkg.background
    inv_var = zeros(Float64, ny, nx)
    ok = @. !isnan(bkg.background_rms) & (bkg.background_rms > 0) & !badmask
    @. inv_var[ok] = 1 / bkg.background_rms[ok]^2
    sub[badmask] .= 0
    println(stderr, "[epsf] background done ($(round(time() - t0; digits = 1)) s)")

    mf = matched_filter(sub, fwhm; inv_var, sigma)
    println(stderr, "[epsf] $(length(mf.peaks)) peaks >= $(sigma) sigma")
    results = measure_star_shapes(mf; half_width = 2)
    println(stderr, "[epsf] morphology for $(length(results)) peaks")

    # Candidates: the morphologically clean ones, brightest first.
    cand = CrowdPhot.PSF.pick_psf_stars(results, 20 * n_psf; mag_quantiles = (0.0, 0.95))
    println(stderr, "[epsf] pick_psf_stars: $(length(cand)) candidates")

    # Isolation: bin every detection (flux = matched-filter amplitude) on a coarse grid.
    cell = psf_rad + 2
    grid = Dict{Tuple{Int, Int}, Vector{Int}}()
    for (i, r) in enumerate(results)
        y, x = Tuple(r.pixel)
        push!(get!(grid, (y ÷ cell, x ÷ cell), Int[]), i)
    end
    rmax = psf_rad + 1.5
    function isolated(i)
        r = results[i]; y, x = Tuple(r.pixel); f = r.flux
        for dy in -1:1, dx in -1:1
            for j in get(grid, (y ÷ cell + dy, x ÷ cell + dx), Int[])
                j == i && continue
                yj, xj = Tuple(results[j].pixel)
                (yj - y)^2 + (xj - x)^2 <= rmax^2 || continue
                results[j].flux * iso > f && return false
            end
        end
        return true
    end
    keep = Int[]
    for i in cand
        r = results[i]; y, x = Tuple(r.pixel)
        (psf_rad + 1 < y <= ny - psf_rad - 1 && psf_rad + 1 < x <= nx - psf_rad - 1) || continue
        any(@view badmask[y-psf_rad:y+psf_rad, x-psf_rad:x+psf_rad]) && continue
        isolated(i) && push!(keep, i)
        length(keep) >= n_psf && break
    end
    println(stderr, "[epsf] $(length(keep)) isolated clean stars (iso_ratio $iso)")
    length(keep) >= 20 || error("only $(length(keep)) isolated stars; lower iso_ratio")

    py = [results[i].centroid.y for i in keep]
    px = [results[i].centroid.x for i in keep]
    t1 = time()
    psf, fit = CrowdPhot.PSF.fit_psf(CrowdPhot.PSF.ImagePSF, sub, py, px;
        psf_rad, fit_rad, oversampling = os, smooth = true, recenter = true,
        badmask, fit_bkg, maxiters)
    used = collect(fit.used)
    println(stderr, "[epsf] fit_psf: $(sum(used)) / $(length(keep)) stars, $(fit.iterations) iterations, $(round(time() - t1; digits = 1)) s")

    d = psf.data
    open(io -> write(io, Float32.(permutedims(d))), joinpath(outdir, "epsf.f32"), "w")
    open(joinpath(outdir, "epsf.toml"), "w") do io
        TOML.print(io, Dict("ny" => size(d, 1), "nx" => size(d, 2),
            "origin_y" => psf.origin.y, "origin_x" => psf.origin.x,
            "oversampling" => os, "n_stars" => length(keep), "n_used" => sum(used),
            "iterations" => fit.iterations, "psf_rad" => psf_rad, "fit_rad" => fit_rad,
            "iso_ratio" => iso, "fit_bkg" => fit_bkg, "n_peaks" => length(results),
            "crowdphot" => string(pkgversion(CrowdPhot))))
    end
    open(joinpath(outdir, "stars.csv"), "w") do io
        println(io, "y,x,flux,used")
        for (k, i) in enumerate(keep)
            @printf(io, "%.4f,%.4f,%.6g,%d\n", py[k], px[k], results[i].flux, used[k])
        end
    end
end

jobdir, outdir = ARGS[1], ARGS[2]
opts = Dict(split(a, '=', limit = 2)[1] => split(a, '=', limit = 2)[2] for a in ARGS[3:end])
main(jobdir, outdir, opts)
