# epsf_seed.jl -- a seed ePSF from one crowded SCA with CrowdPhot's own builder
# (Anderson & King 2000 residual stacking, CrowdPhot.PSF.fit_psf), with no
# starting PSF. Included by run_crowdphot.jl (job.toml epsf_seed = true) and
# build_epsf.jl (standalone). matched filter -> morphology -> pick_psf_stars ->
# keep only stars that dominate their own cutout (every catalogued neighbour
# within psf_rad + 1.5 px at least `iso_ratio` times fainter) -> fit_psf.
# The result is a seed: no neighbour subtraction here (roman_crowd_epsf.py
# rebuilds it from neighbour-subtracted stars).

using CrowdPhot
using CrowdPhot.PSF

"""
    build_seed_epsf(img, bad, coverage; fwhm, n_psf, psf_rad, fit_rad, oversampling,
                    iso_ratio, bkg_mesh, fit_bkg, maxiters, sigma, log)

`img` Float64 (y, x) science image (any units), `bad` = pixels to leave out,
`coverage` = pixels without data. Returns (data, origin_y, origin_x, oversampling,
n_peaks, n_stars, n_used, iterations, y, x, flux, used) as a NamedTuple;
y, x are 1-based Julia pixel centres of the stars handed to fit_psf.
"""
function build_seed_epsf(img::AbstractMatrix{Float64}, bad::AbstractMatrix{Bool},
                         coverage::AbstractMatrix{Bool};
                         fwhm = 2.0, n_psf = 3000, psf_rad = 8, fit_rad = 4,
                         oversampling = 4, iso_ratio = 30.0, bkg_mesh = 128,
                         fit_bkg = true, maxiters = 8, sigma = 5.0, log = true)
    ny, nx = size(img)
    msg(s) = log && println(stderr, "[epsf-seed] ", s)
    badmask = bad .| coverage
    im = copy(img)
    im[coverage] .= NaN
    bkg = Background2D(im, bkg_mesh; coverage_mask = coverage, fill_value = NaN)
    sub = im .- bkg.background
    inv_var = zeros(Float64, ny, nx)
    ok = @. !isnan(bkg.background_rms) & (bkg.background_rms > 0) & !badmask
    @. inv_var[ok] = 1 / bkg.background_rms[ok]^2
    sub[badmask] .= 0
    sub[.!isfinite.(sub)] .= 0
    mf = matched_filter(sub, fwhm; inv_var, sigma)
    results = measure_star_shapes(mf; half_width = 2)
    msg("$(length(results)) peaks >= $(sigma) sigma")
    cand = CrowdPhot.PSF.pick_psf_stars(results, 20 * n_psf; mag_quantiles = (0.0, 0.95))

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
                results[j].flux * iso_ratio > f && return false
            end
        end
        return true
    end
    keep = Int[]
    for i in cand
        y, x = Tuple(results[i].pixel)
        (psf_rad + 1 < y <= ny - psf_rad - 1 && psf_rad + 1 < x <= nx - psf_rad - 1) || continue
        any(@view badmask[y-psf_rad:y+psf_rad, x-psf_rad:x+psf_rad]) && continue
        isolated(i) && push!(keep, i)
        length(keep) >= n_psf && break
    end
    msg("$(length(keep)) isolated clean stars (iso_ratio $iso_ratio)")
    length(keep) >= 20 || error("only $(length(keep)) isolated clean stars for the seed ePSF")
    py = [results[i].centroid.y for i in keep]
    px = [results[i].centroid.x for i in keep]
    psf, fit = CrowdPhot.PSF.fit_psf(CrowdPhot.PSF.ImagePSF, sub, py, px;
        psf_rad, fit_rad, oversampling, smooth = true, recenter = true,
        badmask, fit_bkg, maxiters)
    used = collect(fit.used)
    msg("fit_psf: $(sum(used)) / $(length(keep)) stars, $(fit.iterations) iterations")
    return (data = psf.data, origin_y = psf.origin.y, origin_x = psf.origin.x,
            oversampling = oversampling, n_peaks = length(results), n_stars = length(keep),
            n_used = sum(used), iterations = fit.iterations, y = py, x = px,
            flux = [results[i].flux for i in keep], used = used)
end
