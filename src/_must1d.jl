# ============================================================================
# The MUST 1D model format
# ============================================================================

struct MUST1DColumn
    key         ::Union{Symbol,Nothing}
    name        ::String
    unit        ::String
    description ::String
    log         ::Bool
    logaverage  ::Bool
end

MUST1DColumn(key, name, unit, description; log=false, logaverage=log) = MUST1DColumn(key, name, unit, description, log, logaverage)

# ============================================================================
# Constant MUST1D columns and name mapping
# ============================================================================

const must1d_fixed_columns = MUST1DColumn[
    MUST1DColumn(:z,      "z",                       "cm",       "geometrical depth, increasing downwards"),
    MUST1DColumn(:τ_ross, "tau_ross",                "1",        "Rosseland optical depth",              logaverage=true),
    MUST1DColumn(:τ500,   "tau_500",                 "1",        "optical depth at 500 nm",              logaverage=true),
    MUST1DColumn(:T,      "T",                       "K",        "gas temperature"),
    MUST1DColumn(:d,      "log10_density",           "g cm-3",   "mass density",                         log=true),
    MUST1DColumn(:Pg,     "log10_gas_pressure",      "dyn cm-2", "gas pressure",                         log=true),
    MUST1DColumn(:Ne,     "log10_electron_density",  "cm-3",     "electron number density",              log=true),
    MUST1DColumn(:kr,     "log10_rosseland_opacity", "cm2 g-1",  "Rosseland opacity per unit mass",      log=true),
    MUST1DColumn(:κ500,   "log10_opacity_at_500nm",  "cm2 g-1",  "opacity per unit mass at 500 nm",      log=true),
    MUST1DColumn(:ee,     "internal_energy",         "erg g-1",  "internal energy per unit mass"),
    MUST1DColumn(nothing, "vmic",                    "km s-1",   "microturbulence, 1/3*sqrt(<u2> - (<ux>^2+<uy>^2+<uz>^2))")
]

const must1d_name_map = Dict{Symbol,MUST1DColumn}(
    :ux             => MUST1DColumn(:ux,            "velocity_x",              "cm s-1",       "velocity, x component"),
    :uy             => MUST1DColumn(:uy,            "velocity_y",              "cm s-1",       "velocity, y component"),
    :uz             => MUST1DColumn(:uz,            "velocity_z",              "cm s-1",       "velocity, z component (vertical)"),
    :e              => MUST1DColumn(:e,             "internal_energy_density", "erg cm-3",     "internal energy per unit volume"),
    :gamma          => MUST1DColumn(:gamma,         "gamma",                   "1",            "adiabatic index"),
    :P_turb         => MUST1DColumn(:P_turb,        "turbulent_pressure",      "dyn cm-2",     "turbulent pressure"),
    :bx             => MUST1DColumn(:bx,            "magnetic_field_x",        "G",            "magnetic field, x component"),
    :by             => MUST1DColumn(:by,            "magnetic_field_y",        "G",            "magnetic field, y component"),
    :bz             => MUST1DColumn(:bz,            "magnetic_field_z",        "G",            "magnetic field, z component (vertical)"),
    :flux           => MUST1DColumn(:flux,          "radiative_flux",          "erg cm-2 s-1", "vertical radiative energy flux"),
    :F_rad          => MUST1DColumn(:F_rad,         "radiative_flux",          "erg cm-2 s-1", "vertical radiative energy flux"),
    :F_conv         => MUST1DColumn(:F_conv,        "convective_flux",         "erg cm-2 s-1", "vertical convective energy flux"),
    :F_err_rel      => MUST1DColumn(:F_err_rel,     "flux_error_relative",     "1",            "relative deviation of the total flux from sigma*Teff^4"),
    :qr             => MUST1DColumn(:qr,            "radiative_heating",       "erg g-1 s-1",  "radiative heating rate"),
    :Q_rad          => MUST1DColumn(:Q_rad,         "radiative_heating",       "erg g-1 s-1",  "radiative heating rate"),
    :J              => MUST1DColumn(:J,             "mean_intensity",          "erg cm-2 s-1 sr-1", "angle averaged mean intensity"),
    :P_rad          => MUST1DColumn(:P_rad,         "radiation_pressure",      "dyn cm-2",     "radiation pressure"),
    :g_rad          => MUST1DColumn(:g_rad,         "radiative_acceleration",  "cm s-2",       "radiative acceleration"),
    :sourcefunction => MUST1DColumn(:sourcefunction,"source_function",         "erg cm-2 s-1 sr-1", "radiative source function"),
    :kapparho       => MUST1DColumn(:kapparho,      "opacity_times_density",   "cm-1",         "absorption coefficient"),
    :chi_min        => MUST1DColumn(:chi_min,       "chi_min",                 "cm-1",         "minimum absorption coefficient over all opacity bins"),
    :chi_max        => MUST1DColumn(:chi_max,       "chi_max",                 "cm-1",         "maximum absorption coefficient over all opacity bins"),
    :dT             => MUST1DColumn(:dT,            "temperature_correction",  "K",            "temperature correction of the last 1D iteration"),
    :dFconv_dT      => MUST1DColumn(:dFconv_dT,     "dFconv_dT",               "erg cm-2 s-1 K-1", "derivative of the convective flux w.r.t. temperature"),
    :dt_rt          => MUST1DColumn(:dt_rt,         "dt_rt",                   "s",            "radiative time step")
)

const must1d_ignored_keys = Symbol[:x, :y, :i_patch, :u2, :newscale, :extrapolated]
const averagebox_suffixes = ("z", "tauross", "tau500")
const averagebox_scales   = (:z, :τ_ross, :τ500)
const must1d_suffixes = ("must1d_z", "must1d_tauross", "must1d_tau500")

const averagebox_name_lookup = begin
    d = Dict{String,MUST1DColumn}()
    for c in must1d_fixed_columns
        isnothing(c.key) && continue
        haskey(d, c.name) || (d[c.name] = c)
    end
    for k in sort(collect(keys(must1d_name_map)))
        c = must1d_name_map[k]
        haskey(d, c.name) || (d[c.name] = c)
    end
    d
end
const averagebox_logaverage = begin
    d = Dict{Symbol,Bool}()
    for c in must1d_fixed_columns
        isnothing(c.key) || (d[c.key] = c.log || c.logaverage)
    end
    for (k, c) in must1d_name_map
        haskey(d, k) || (d[k] = c.log || c.logaverage)
    end
    d
end

# ============================================================================
# Composition and sanitization
# ============================================================================

must1d_composition(c::AbstractString) = Dict{String,Float64}(
    String(first(split(a, "_", keepempty=false))) => parse(Float64, last(split(a, "_", keepempty=false)))
    for a in split(strip(c), ",", keepempty=false)
)
must1d_composition(c::AbstractDict) = Dict{String,Float64}(string(k) => Float64(v) for (k, v) in c)
must1d_composition(::Nothing) = Dict{String,Float64}()

must1d_sanitized_name(key) = begin
    s = String(key)
    for (from, to) in ("τ"=>"tau", "κ"=>"kappa", "ρ"=>"rho", "σ"=>"sigma", "λ"=>"lambda",
                       "μ"=>"mu", "ν"=>"nu", "α"=>"alpha", "β"=>"beta", "γ"=>"gamma",
                       "δ"=>"delta", "ε"=>"epsilon", "χ"=>"chi", "Δ"=>"delta")
        s = replace(s, from=>to)
    end
    replace(replace(s, r"\s+"=>"_"), r"[^A-Za-z0-9_]"=>"_")
end

# ============================================================================
# Data computation
# ============================================================================

must1d_column(key::Symbol) = get(
    must1d_name_map, key,
    MUST1DColumn(key, must1d_sanitized_name(key), "?", "quantity '$(key)' of the MUST.Box object")
)

function must1d_columns(b::Box; only_default=true)
    columns = copy(must1d_fixed_columns)
    only_default && return columns

    used_keys  = Set{Symbol}(c.key for c in columns if !isnothing(c.key))
    used_names = Set{String}(c.name for c in columns)

    rest = MUST1DColumn[]
    for key in keys(b.data)
        (key in used_keys) && continue
        (key in must1d_ignored_keys) && continue
        (typeof(b.data[key]) <: AbstractArray) || continue
        (size(b.data[key]) == size(b.z)) || continue

        c = must1d_column(key)
        if c.name in used_names
            c = MUST1DColumn(key, must1d_sanitized_name(key), c.unit, c.description, c.log, c.logaverage)
        end
        push!(used_names, c.name)
        push!(rest, c)
    end

    sort!(rest, by=c->c.name)
    append!(columns, rest)
end

_must1d_available(b::Box, key::Symbol) = haskey(b.data, key) || (key in (:x, :y, :z))

function must1d_profile(b::Box, c::MUST1DColumn)
    key = c.key
    (isnothing(key) || !_must1d_available(b, key)) && return fill(NaN, size(b.z, 3))

    logaverage = (c.log || c.logaverage) && all(x -> x > 0, b[key])
    _, y = if logaverage
        profile(mean, b, :z, Symbol("log10", key), filter_out=:extrapolated)
    else
        profile(mean, b, :z, key, filter_out=:extrapolated)
    end

    y = Base.convert(Vector{Float64}, y)

    if c.log && !logaverage
        y = [yi > 0 ? log10(yi) : NaN for yi in y]
    elseif !c.log && logaverage
        y = exp10.(y)
    end

    y
end

function must1d_vmic(b::Box)
    all(haskey(b.data, k) for k in (:ux, :uy, :uz)) || return fill(NaN, size(b.z, 3))

    had_u2 = haskey(b.data, :u2)
    had_u2 || (b.data[:u2] = b[:ux] .^2 .+ b[:uy] .^2 .+ b[:uz] .^2)

    _, vx = profile(mean, b, :z, :ux, filter_out=:extrapolated)
    _, vy = profile(mean, b, :z, :uy, filter_out=:extrapolated)
    _, vz = profile(mean, b, :z, :uz, filter_out=:extrapolated)
    _, v2 = profile(mean, b, :z, :u2, filter_out=:extrapolated)

    had_u2 || delete!(b.data, :u2)

    1/3 .* sqrt.(max.(v2 .- (vx .^2 .+ vy .^2 .+ vz .^2), 0)) ./ 1e5
end

_must1d_field_width(c::MUST1DColumn) = max(length(c.name) + 2, 22)

# ============================================================================
# Header
# ============================================================================

_must1d_sorting(data) = begin
    d = data["log10_density"]
    ref = all(isnan, d) ? data["T"] : d
    (first(ref) < last(ref)) ? collect(1:length(ref)) : collect(length(ref):-1:1)
end

_must1d_snapshot_list(snapshot) = (snapshot isa Union{AbstractArray,AbstractRange,Tuple}) ?
    sort(collect(snapshot)) : nothing

function _write_must1d_header(f, b::Box, columns, header, information, snapshot, feh, alpha, composition, abund,
                              scale=nothing, source=nothing)
    p = b.parameter
    version = try string(pkgversion(@__MODULE__)) catch; "unknown" end
    snaplist = _must1d_snapshot_list(snapshot)
    snapshots = isnothing(snaplist) ? (isnothing(snapshot) ? "none" : string(snapshot)) : join(snaplist, ",")
    abund_file = (isnothing(abund) || isempty(strip(string(abund)))) ? "none" : string(abund)

    _write_must1d_entry(f, "name", something(header, "unnamed"))
    _write_must1d_entry(f, "source", something(source, isnothing(snapshot) ? "1D" : "3D"))
    _write_must1d_entry(f, "scale", isnothing(scale) ? "none" : scale)
    _write_must1d_entry(f, "cube", "$(size(b, 1))x$(size(b, 2))x$(size(b, 3))")
    _write_must1d_entry(f, "teff", p.teff > 0 ? round(p.teff, digits=2) : NaN)
    _write_must1d_entry(f, "logg", p.logg > -90 ? round(p.logg, digits=3) : NaN)
    _write_must1d_entry(f, "time", p.time > -90 ? p.time : NaN)
    _write_must1d_entry(f, "snapshots", snapshots)
    _write_must1d_entry(f, "abund_file", abund_file)
    _write_must1d_entry(f, "written", "$(Libc.strftime("%Y-%m-%d %H:%M:%S", time())), MUST.jl $(version)")
    _write_must1d_composition(f, feh, alpha, must1d_composition(composition))
    _write_must1d_notes(f, information)

    _write_must1d_entry(f, "columns", length(columns))
    for (i, c) in enumerate(columns)
        write(f, @sprintf("# %3d  %-24s %-20s %-15s %s\n", i, c.name, c.unit,
                          isnothing(c.key) ? "(derived)" : String(c.key), c.description))
    end
end

_write_must1d_entry(f, key, value) = write(f, @sprintf("# %-10s = %s\n", key, value))

# two lines: the names [Fe/H], [alpha/Fe], [X/Fe]... and their values (NaN if unknown)
function _write_must1d_composition(f, feh, alpha, elements)
    names = ["[Fe/H]", "[alpha/Fe]"]
    values = [something(feh, NaN), something(alpha, NaN)]
    for (element, value) in sort(collect(elements), by=first)
        push!(names, "[$(element)/Fe]")
        push!(values, value)
    end
    texts = [string(Float64(v)) for v in values]
    widths = [max(length(n), length(t)) + 2 for (n, t) in zip(names, texts)]
    write(f, "# composition:" * join(lpad.(names, widths)) * "\n")
    write(f, "# composition:" * join(lpad.(texts, widths)) * "\n")
end

# `# notes = N`, then the N lines of free text (warnings, information)
function _write_must1d_notes(f, information)
    text = isnothing(information) ? "" : rstrip(string(information))
    lines = isempty(strip(text)) ? String[] : [replace(l, r"^\s*\*\s*" => "") for l in split(text, "\n")]
    _write_must1d_entry(f, "notes", length(lines))
    for l in lines
        write(f, "# $(l)\n")
    end
end

# ============================================================================
# Interface
# ============================================================================

"""
    save_must1d(b::Box, f_new; kwargs...)

Write the MUST 1D representation of the `Box` `b` to `f_new`. The averages are
taken at constant height scale of `b`, which follows from the cube you pass
(`box_sn*`, `box_tau_sn*`, `box_tau500_sn*`).

- `only_default`      : write only `must1d_fixed_columns`, `false` appends every
                        other quantity of the cube
- `header`            : name of the model
- `information`       : free form text added to the header
- `recompute_ne_func` : `(rho, T) -> ne`, recomputes the electron density from
                        the averaged rho and T instead of averaging it
- `vmic`              : microturbulence [km s-1] for models without a velocity field
- `feh`, `alpha`      : [Fe/H] and [alpha/Fe], for the header
- `composition`       : [X/Fe] of individual elements, `Dict` or `"Mn_-0.1,Co_0.1"`
- `snapshot`          : snapshot number, for the header
- `scale`             : what the averages were taken over ("z", "tauross" or "tau500"), for the header
- `source`            : "3D", "1D" or e.g. "emulator", for the header (default: 3D with `snapshot`, else 1D)
"""
function save_must1d(b::Box, f_new;
        only_default=true, header=nothing, information=nothing,
        recompute_ne_func=nothing, vmic=nothing, snapshot=nothing,
        feh=nothing, alpha=nothing, composition=nothing, abund=nothing, scale=nothing, source=nothing)
    columns = must1d_columns(b, only_default=only_default)

    data = Dict{String,Vector{Float64}}()
    for c in columns
        data[c.name] = (c.name == "vmic") ?
            Base.convert(Vector{Float64}, must1d_vmic(b)) :
            must1d_profile(b, c)
    end

    if !isnothing(vmic)
        data["vmic"] = Base.convert(Vector{Float64}, (vmic isa Number) ? fill(vmic, size(b.z, 3)) : vmic)
    end
    if !isnothing(recompute_ne_func) && haskey(data, "log10_electron_density")
        ne = recompute_ne_func(exp10.(data["log10_density"]), data["T"])
        data["log10_electron_density"] = [n > 0 ? log10(n) : NaN for n in ne]
    end

    order = _must1d_sorting(data)
    for k in keys(data)
        data[k] = data[k][order]
    end
    if !all(isnan, data["z"]) && (first(data["z"]) > last(data["z"]))
        data["z"] = -1 .* data["z"]
    end

    open(f_new, "w") do f
        _write_must1d_header(f, b, columns, header, information, snapshot, feh, alpha, composition, abund, scale, source)

        for c in columns
            Printf.format(f, Printf.Format("%$(_must1d_field_width(c))s"), c.name)
        end
        write(f, "\n")

        for i in 1:size(b.z, 3)
            for c in columns
                Printf.format(f, Printf.Format("%$(_must1d_field_width(c)).10E"), data[c.name][i])
            end
            write(f, "\n")
        end
    end

    f_new
end

"""
    save_must1d_all(b::Box, path; boxes=(b, b, b), suffixes=averagebox_suffixes, kwargs...)

Write `\$(path)_z.txt`, `\$(path)_tauross.txt` and `\$(path)_tau500.txt`.
`boxes` are the geometrical, Rosseland and 500 nm versions of the model, i.e.
normally `box_sn*`, `box_tau_sn*`, `box_tau500_sn*`.
"""
save_must1d_all(b::Box, path; boxes=(b, b, b), suffixes=averagebox_suffixes, kwargs...) = [
    save_must1d(bi, "$(path)_$(suffix).txt"; scale=suffix, kwargs...)
    for (bi, suffix) in zip(boxes, suffixes)
]

"""
    read_must1d(path)

Read a MUST 1D model file. Returns the columns as a `Dict{String,Vector{Float64}}`
and the commented header. The column names are the first line without `#` (or the
last `#` line, if the column names were commented out).
"""
function read_must1d(path)
    header = String[]
    names  = String[]
    rows   = Vector{Float64}[]

    open(path, "r") do f
        for l in eachline(f)
            sl = strip(l)
            isempty(sl) && continue
            if startswith(sl, "#")
                push!(header, l)
            elseif isempty(names) && isnothing(tryparse(Float64, first(split(sl))))
                names = String.(split(sl))
            else
                isempty(names) && !isempty(header) && (names = String.(split(lstrip(last(header), '#'))))
                push!(rows, parse.(Float64, split(sl)))
            end
        end
    end

    isempty(names) && error("$(path) does not contain a column name line.")

    Dict{String,Vector{Float64}}(n => [r[i] for r in rows] for (i, n) in enumerate(names)),
    join(header, "\n")
end

# ============================================================================
# averageBox — the written 1D averages, back as a Box
# ============================================================================

_averagebox_header_value(header::AbstractString, pattern::Regex) = begin
    m = Base.match(pattern, header)
    isnothing(m) ? nothing : tryparse(Float64, m[1])
end

function _averagebox_parameters(header)
    occursin(r"^#\s*name\s+=\s+"m, header) && return _averagebox_parameters_keys(header)

    p = AtmosphericParameters()
    teff = _averagebox_header_value(header, r"Teff \[K\] = ([-+0-9.eE]+)")
    logg = _averagebox_header_value(header, r"log\(g\) = ([-+0-9.eE]+)")
    time = _averagebox_header_value(header, r"time \[s\] = ([-+0-9.eE]+)")

    isnothing(teff) || (p.teff = teff)
    isnothing(logg) || (p.logg = logg)
    isnothing(time) || (p.time = time)
    for m in eachmatch(r"\[(\w+)/(Fe|H)\] = ([-+0-9.eE]+)", header)
        p.composition[Symbol("[$(m[1])/$(m[2])]")] = parse(Float64, m[3])
    end

    p
end

# the `# key = value` lines of the header
averagebox_header_entries(header) =
    Dict(String(m[1]) => String(strip(m[2])) for m in eachmatch(r"^#\s*(\w+)\s+=\s+(.*)$"m, header))

function _averagebox_parameters_keys(header)
    p = AtmosphericParameters()
    entries = averagebox_header_entries(header)
    for (field, key) in ((:teff, "teff"), (:logg, "logg"), (:time, "time"))
        value = tryparse(Float64, get(entries, key, "nan"))
        (isnothing(value) || isnan(value)) || setfield!(p, field, value)
    end

    rows = [split(m[1]) for m in eachmatch(r"^#\s*composition:(.*)$"m, header)]
    if length(rows) == 2
        for (name, text) in zip(rows...)
            value = tryparse(Float64, text)
            (isnothing(value) || isnan(value)) || (p.composition[Symbol(name)] = value)
        end
    end

    p
end

"""
    averageBox(path)

Read a 1D average written by [`save_must1d`](@ref) (`*_z.txt`, `*_tauross.txt`,
`*_tau500.txt`) back into a `Box` of size `(1, 1, nz)`. Columns are mapped back
onto the `Box` keys they were written from, i.e. `log10_density` becomes `:d`,
`tau_ross` becomes `:τ_ross` and so on, undoing the `log10` of the file. All-NaN
columns (quantities that were not available in the original cube) are dropped.
Teff, log(g) and the time are taken from the header if present, and `meta[:scale]` is what
the averages were taken over (z, tauross or tau500; from the header, for older files from the
file name).
"""
function averageBox(path::AbstractString)
    data, header = read_must1d(path)
    nz = length(first(values(data)))

    z = get(data, "z", fill(NaN, nz))
    all(isnan, z) && (z = Base.convert(Vector{Float64}, collect(1:nz)))

    d = Dict{Symbol,Any}()
    for (name, col) in data
        (name == "z") && continue
        all(isnan, col) && continue

        c = get(averagebox_name_lookup, name, nothing)
        key = isnothing(c) ? Symbol(name) : c.key
        val = (!isnothing(c) && c.log) ? exp10.(col) : col

        d[key] = reshape(Base.convert(Vector{Float64}, val), 1, 1, :)
    end

    m = something(Base.match(r"scale\s+=\s+(z|tau_?ross|tau_?500)\b", header), Base.match(r"_(z|tauross|tau500)\.txt$", path), Some(nothing))
    Box(
        zeros(Float64, 1, 1, nz),
        zeros(Float64, 1, 1, nz),
        reshape(Base.convert(Vector{Float64}, z), 1, 1, :),
        d,
        _averagebox_parameters(header),
        isnothing(m) ? Dict{Symbol,Any}() : Dict{Symbol,Any}(:scale => replace(m[1], "_" => ""))
    )
end

"""
    averageBox(paths; scale=:z)
    averageBox(boxes; scale=:z)

Average a set of 1D averages (as written by [`save_must1d`](@ref), or the `Box`
objects of `averageBox(path)`) into a single `Box` of size `(1, 1, nz)`.
"""
averageBox(paths::AbstractVector{<:AbstractString}; kwargs...) = averageBox(averageBox.(paths); kwargs...)

function averageBox(boxes::AbstractVector{<:Box}; scale=:z, npoints=nothing)
    isempty(boxes) && error("averageBox: no models to average.")
    (length(boxes) == 1) && return deepcopy(first(boxes))

    (scale === :z) || all(b -> haskey(b.data, scale), boxes) ||
        error("averageBox: not all models contain $(scale), so they can not be averaged on that scale.")

    axes_all = [Base.convert(Vector{Float64}, b[scale][1, 1, :]) for b in boxes]
    islog = (scale !== :z) && all(x -> all(>(0), x), axes_all)
    islog && (axes_all = [log10.(x) for x in axes_all])

    xc = if isnothing(npoints) && all(x -> x ≈ first(axes_all), axes_all)
        copy(first(axes_all))
    else
        n = isnothing(npoints) ? maximum(length, axes_all) : npoints
        lo, hi = maximum(minimum.(axes_all)), minimum(maximum.(axes_all))
        (lo < hi) || error("averageBox: the models do not overlap in $(scale).")
        collect(range(lo, hi, length=n))
    end
    n = length(xc)

    common = intersect([Set{Symbol}(keys(b.data)) for b in boxes]...)
    delete!(common, scale)

    data = Dict{Symbol,Any}()
    for key in sort(collect(common), by=String)
        cols = [Base.convert(Vector{Float64}, b[key][1, 1, :]) for b in boxes]
        data[key] = reshape(
            _averagebox_mean(axes_all, cols, xc, get(averagebox_logaverage, key, false)),
            1, 1, :
        )
    end

    zc = if scale === :z
        copy(xc)
    else
        data[scale] = reshape(islog ? exp10.(xc) : copy(xc), 1, 1, :)
        _averagebox_mean(axes_all, [Base.convert(Vector{Float64}, b.z[1, 1, :]) for b in boxes], xc, false)
    end

    Box(
        zeros(Float64, 1, 1, n),
        zeros(Float64, 1, 1, n),
        reshape(zc, 1, 1, :),
        data,
        _averagebox_mean_parameters(boxes)
    )
end

function _averagebox_mean(xs, ys, xc, logaverage)
    acc = zeros(Float64, length(xc))
    for (x, y) in zip(xs, ys)
        yl = logaverage ? [yi > 0 ? log10(yi) : NaN for yi in y] : y
        acc .+= _averagebox_interpolate(x, yl, xc)
    end
    acc ./= length(xs)

    logaverage ? exp10.(acc) : acc
end

function _averagebox_interpolate(x, y, xc)
    m = sortperm(x)
    xm, ym = x[m], y[m]

    keep = [i == 1 || xm[i] > xm[i-1] for i in eachindex(xm)]
    xm, ym = xm[keep], ym[keep]

    linear_interpolation(xm, ym, extrapolation_bc=Line()).(xc)
end

function _averagebox_mean_parameters(boxes)
    p = AtmosphericParameters()
    for (field, invalid) in ((:teff, 0.0), (:logg, -90.0), (:time, -90.0))
        vals = [getfield(b.parameter, field) for b in boxes]
        vals = [Float64(v) for v in vals if v > invalid]
        isempty(vals) || setfield!(p, field, mean(vals))
    end
    p
end
