# run_crowdphot.jl
#
# CrowdPhot.jl PSF photometry on one Roman WFI SCA, driven by roman_crowdphot.py
# (roman-phot --crowdphot).  Python writes a job folder; this script reads it,
# runs CrowdPhot's multipass fitter and writes a CSV catalog back:
#
#     julia --project=$(python -c "import juliapkg; print(juliapkg.project())") \
#         src/roman_crowdphot_jl/run_crowdphot.jl JOBDIR [JOBDIR ...]
#
# JOBDIR/job.toml   ny, nx, epsf (CRDS ePSF path), psf_subtype (psf or
#                   psf_noipc), area (CRDS pixel area map path or ""), fit
#                   keywords (see FIT_KEYS), write_residual; optional psf_file
#                   (float32 stamp, psf_ny x psf_nx, psf_oversampling, pixel-
#                   integrated, replaces epsf) and sources_file (CSV y,x,flux,
#                   1-based: starting catalog; max_step = 0 holds positions)
#                   epsf_seed (bool): also build a seed ePSF from the image's own
#                   stars (epsf_seed.jl; seed_* keys = its keywords)
# JOBDIR/data.f32   science array, DN/s, C order (ny, nx), float32
# JOBDIR/err.f32    total error, same units/layout
# JOBDIR/bad.u8     1 = leave the pixel out (DQ-flagged), uint8
#
# Out: JOBDIR/catalog.csv (to_table columns; x, y 1-based Julia pixel centres,
# flux in DN/s after the pixel area map), JOBDIR/run.toml (counts, timings),
# JOBDIR/residual.f32 when write_residual.  Several job folders in one call
# share the compile time.

using CrowdPhot
using CrowdPhot: Roman
using CrowdPhot.PSF: ImagePSF
using LinearAlgebra: BLAS
using Printf: @sprintf
using Statistics: median
import TOML

include(joinpath(@__DIR__, "epsf_seed.jl"))

BLAS.set_num_threads(1)

# Keywords passed straight to the fitter (CrowdPhot's names and types).
const FIT_KEYS = Dict(
    "kernel_rad" => Int, "detect_sigma" => Float64, "bkg_box_size" => Int,
    "blend_threshold" => Float64, "blend_threshold_initial" => Float64,
    "blend_passes" => Int, "max_iter" => Int, "min_iter" => Int,
    "few_sources" => Int, "λ_init" => Float64, "max_step" => Float64,
    "prune" => Bool, "prune_snr_min" => Float64, "min_separation" => Float64,
    "linear_iterations" => Int, "linear_tol" => Float64,
    "freeze_positions_final" => Bool)

# Python writes C order (row = y), Julia reads column major: read (nx, ny) and
# transpose to CrowdPhot's (y, x).
function read_raw(path, T, ny, nx)
    a = Array{T}(undef, nx, ny)
    open(io -> read!(io, a), path)
    return permutedims(a)
end

function write_csv(path, tbl)
    names = collect(propertynames(tbl))
    cols = [getproperty(tbl, n) for n in names]
    open(path, "w") do io
        println(io, join(string.(names), ","))
        for i in eachindex(cols[1])
            println(io, join((_fmt(c[i]) for c in cols), ","))
        end
    end
end
# Starting catalog: CSV with header y,x,flux (1-based Julia pixel centres).
function read_sources(path)
    lines = readlines(path)
    cols = Dict(strip(n) => i for (i, n) in enumerate(split(lines[1], ',')))
    rows = [parse.(Float64, split(l, ',')) for l in lines[2:end] if !isempty(strip(l))]
    get_col(n) = [r[cols[n]] for r in rows]
    return (y = get_col("y"), x = get_col("x"), flux = get_col("flux"))
end

_fmt(v::Integer) = string(v)
_fmt(v::Real) = isfinite(v) ? @sprintf("%.7g", v) : "nan"
_fmt(v) = string(v)

function run_job(jobdir)
    t0 = time()
    job = TOML.parsefile(joinpath(jobdir, "job.toml"))
    ny, nx = job["ny"], job["nx"]
    data = read_raw(joinpath(jobdir, "data.f32"), Float32, ny, nx)
    err = read_raw(joinpath(jobdir, "err.f32"), Float32, ny, nx)
    bad = read_raw(joinpath(jobdir, "bad.u8"), UInt8, ny, nx) .!= 0
    t_load = time() - t0

    t1 = time()
    psf = if haskey(job, "psf_file")
        stamp = read_raw(joinpath(jobdir, job["psf_file"]), Float32, job["psf_ny"], job["psf_nx"])
        ImagePSF(Float64.(stamp); oversampling = Int(job["psf_oversampling"]))
    else
        Roman.crds_gridded_epsf(job["epsf"]; psf_subtype = get(job, "psf_subtype", "psf"),
                                defocus = get(job, "defocus", 0))
    end
    # Roman L2 is surface brightness: put the pixel area back before summing
    # flux (the CrowdPhot example does the same).
    if !isempty(get(job, "area", ""))
        pam = Roman.load_area(job["area"]).data
        size(pam) == size(data) || error("area map $(size(pam)) vs image $(size(data))")
        data .*= pam
        err .*= pam
    end
    t_refs = time() - t1

    coverage_mask = isnan.(data)
    inv_var = inv.(Float32.(err) .^ 2)
    inv_var[bad .| .!isfinite.(data) .| .!isfinite.(inv_var)] .= 0
    data[.!isfinite.(data)] .= 0

    kws = Dict{Symbol, Any}()
    for (k, T) in FIT_KEYS
        haskey(job, k) && (kws[Symbol(k)] = T(job[k]))
    end
    fit_rad = Float64(get(job, "fit_rad", 5))
    show_trace = Bool(get(job, "show_trace", false))
    fit_type = get(job, "fit_type", "simultaneous")
    fitter = fit_type == "sequential" ? fit_all_stars_multipass :
             fit_type == "simultaneous" ? fit_all_stars_simultaneous_multipass :
             error("fit_type must be simultaneous or sequential, got $fit_type")

    t2 = time()
    sources = haskey(job, "sources_file") ? read_sources(joinpath(jobdir, job["sources_file"])) : nothing
    mp = fitter(data, psf, sources, fit_rad; inv_var, coverage_mask, show_trace, kws...)
    t_fit = time() - t2
    n = length(mp.phot.y)
    println(stderr, "[crowdphot] $(basename(jobdir)): $n sources, fit $(round(t_fit; digits = 1)) s")

    if n > 0
        write_csv(joinpath(jobdir, "catalog.csv"), to_table(mp))
    else
        open(io -> println(io, "y,x,flux,flux_err"), joinpath(jobdir, "catalog.csv"), "w")
    end
    res = mp.phot.residual
    good = .!bad .& .!coverage_mask .& isfinite.(res)
    if get(job, "write_residual", false)
        open(io -> write(io, Float32.(permutedims(res))), joinpath(jobdir, "residual.f32"), "w")
    end
    seed_info = Dict{String, Any}()
    if get(job, "epsf_seed", false)
        try
            t3 = time()
            kw = Dict{Symbol, Any}()
            for (k, T) in (("fwhm", Float64), ("n_psf", Int), ("psf_rad", Int), ("iso_ratio", Float64))
                haskey(job, "seed_" * k) && (kw[Symbol(k)] = T(job["seed_" * k]))
            end
            # the fit's image has the pixel area map multiplied in: the shape is what counts
            s = build_seed_epsf(Float64.(data), bad, coverage_mask; kw...)
            d = s.data
            open(io -> write(io, Float32.(permutedims(d))), joinpath(jobdir, "epsf_seed.f32"), "w")
            merge!(seed_info, Dict("epsf_seed_ny" => size(d, 1), "epsf_seed_nx" => size(d, 2),
                "epsf_seed_origin_y" => s.origin_y, "epsf_seed_origin_x" => s.origin_x,
                "epsf_seed_oversampling" => s.oversampling, "epsf_seed_n_stars" => s.n_stars,
                "epsf_seed_n_used" => s.n_used, "epsf_seed_iterations" => s.iterations,
                "epsf_seed_t" => time() - t3))
        catch exc
            seed_info["epsf_seed_error"] = first(sprint(showerror, exc), 300)
            println(stderr, "[crowdphot] seed ePSF failed: ", seed_info["epsf_seed_error"])
        end
    end
    run = Dict(
        "n_sources" => n, "n_failed" => mp.phot.n_failed,
        "n_passes" => isempty(mp.pass_number) ? 0 : Int(maximum(mp.pass_number)),
        "residual_median" => any(good) ? Float64(median(res[good])) : NaN,
        "residual_mad" => any(good) ? Float64(median(abs.(res[good] .- median(res[good])))) : NaN,
        "t_load" => t_load, "t_refs" => t_refs, "t_fit" => t_fit,
        "t_total" => time() - t0, "julia" => string(VERSION),
        "crowdphot" => string(pkgversion(CrowdPhot)))
    merge!(run, seed_info)
    open(io -> TOML.print(io, run), joinpath(jobdir, "run.toml"), "w")
    return nothing
end

for jobdir in ARGS
    run_job(jobdir)
end
