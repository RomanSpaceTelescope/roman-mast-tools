# run_crowdphot.jl
#
# CrowdPhot.jl PSF photometry on one Roman WFI SCA, driven by roman_crowdphot.py
# (roman-phot --crowdphot).  Python writes a job folder; this script reads it,
# runs CrowdPhot's multipass fitter and writes a CSV catalog back:
#
#     julia --project=julia/crowdphot julia/crowdphot/run_crowdphot.jl JOBDIR [JOBDIR ...]
#
# JOBDIR/job.toml   ny, nx, epsf (CRDS ePSF path), psf_subtype (psf or
#                   psf_noipc), area (CRDS pixel area map path or ""), fit
#                   keywords (see FIT_KEYS), write_residual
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
using LinearAlgebra: BLAS
using Printf: @sprintf
using Statistics: median
import TOML

BLAS.set_num_threads(1)

# Keywords passed straight to the fitter (CrowdPhot's names and types).
const FIT_KEYS = Dict(
    "kernel_rad" => Int, "detect_sigma" => Float64, "bkg_box_size" => Int,
    "blend_threshold" => Float64, "blend_threshold_initial" => Float64,
    "blend_passes" => Int, "max_iter" => Int, "min_iter" => Int,
    "few_sources" => Int, "λ_init" => Float64, "max_step" => Float64)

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
    psf = Roman.crds_gridded_epsf(job["epsf"]; psf_subtype = get(job, "psf_subtype", "psf"),
                                   defocus = get(job, "defocus", 0))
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
    mp = fitter(data, psf, fit_rad; inv_var, coverage_mask, show_trace, kws...)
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
    run = Dict(
        "n_sources" => n, "n_failed" => mp.phot.n_failed,
        "n_passes" => isempty(mp.pass_number) ? 0 : Int(maximum(mp.pass_number)),
        "residual_median" => any(good) ? Float64(median(res[good])) : NaN,
        "residual_mad" => any(good) ? Float64(median(abs.(res[good] .- median(res[good])))) : NaN,
        "t_load" => t_load, "t_refs" => t_refs, "t_fit" => t_fit,
        "t_total" => time() - t0, "julia" => string(VERSION),
        "crowdphot" => string(pkgversion(CrowdPhot)))
    open(io -> TOML.print(io, run), joinpath(jobdir, "run.toml"), "w")
    return nothing
end

for jobdir in ARGS
    run_job(jobdir)
end
