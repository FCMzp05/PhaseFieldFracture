module GuiRuntimeOverride

import JSON

export load_runtime_override, runtime_params, runtime_output_dir, runtime_run_dir, runtime_run_id
export get_float, get_int, get_bool, get_string
export mesh_outline_xy, mesh_progress

function mesh_progress(stage, details="")
    println("MESH ", stage, isempty(string(details)) ? "" : " $details")
    flush(stdout)
end

# Each NaN-delimited polygon retains its cell index for Plots' per-shape fill colors.
function mesh_outline_xy(cells)
    xs, ys = Float64[], Float64[]
    sizehint!(xs, 5 * length(cells))
    sizehint!(ys, 5 * length(cells))
    for vertices in cells
        start = length(xs) + 1
        for point in vertices
            push!(xs, point[1])
            push!(ys, point[2])
        end
        push!(xs, xs[start], NaN)
        push!(ys, ys[start], NaN)
    end
    return xs, ys
end

function load_runtime_override(args, expected_case=nothing)::Dict{String,Any}
    isempty(args) && return Dict{String,Any}()
    length(args) == 1 || error("Expected one run configuration")
    path = only(args)
    isfile(path) || error("Run configuration does not exist: $path")
    payload = JSON.parsefile(path; dicttype=Dict{String,Any})
    payload isa Dict{String,Any} || error("Runtime override must be a JSON object")
    get(payload,"run_mode","compute") in ("mesh","compute") || error("Invalid run mode")
    if !isnothing(expected_case)
        get(payload,"case_id",expected_case) == expected_case || error("Case and script do not match")
    end
    rows = get(payload,"scan_cases",nothing)
    if !isnothing(rows)
        rows isa AbstractVector || error("Expected an array of scan rows")
        seen = Set{String}()
        for row in rows
            row isa AbstractDict || error("Invalid scan row")
            tag = strip(get(row,"tag",get(row,"label","")))
            occursin(r"^[\p{L}\p{N}][\p{L}\p{N}_.-]*$",tag) || error("Invalid scan label: $tag")
            lowercase(tag) in seen && error("Duplicate scan label: $tag")
            push!(seen,lowercase(tag))
        end
    end
    return payload
end

function runtime_params(payload)
    params = get(payload, "params", Dict{String,Any}())
    params isa Dict{String,Any} || error("Expected a params object")
    if !isempty(payload) && !haskey(payload,"params")
        error("Batch scripts require parameters under the params key")
    end
    return params
end

runtime_output_dir(payload,default::String) = get_string(payload,"output_dir",default)
runtime_run_dir(payload,default::String="") = get_string(payload,"run_dir",default)
runtime_run_id(payload,default::String="") = get_string(payload,"run_id",default)

function get_float(payload, key, default)
    value = get(payload,key,default)
    value isa AbstractString && (value = parse(Float64,value))
    value isa Real && !(value isa Bool) && isfinite(value) || error("Invalid number for $key")
    x = Float64(value)
    if key in ("nu","nu_mat")
        -1 < x < 0.5 || error("Invalid Poisson ratio")
    elseif key in ("R_load","R_RATIO","R_LOAD")
        0 <= x < 1 || error("Expected 0 ≤ R < 1")
    elseif key == "eta_plastic"
        0 <= x <= 1 || error("Expected 0 ≤ β ≤ 1")
    elseif key in ("n","Q_inf","C","b","gamma","H_hard","h_ratio","left_scale","BAND_MARGIN_Y")
        x >= 0 || error("$key cannot be negative")
    else
        x > 0 || error("$key must be positive")
    end
    return x
end

function get_int(payload,key,default::Int)
    value = get(payload,key,default)
    value isa AbstractString && (value = parse(Int,value))
    value isa Real && !(value isa Bool) && isinteger(value) && value > 0 ||
        error("$key must be a positive integer")
    key == "N_STEPS_PER_CYCLE" && isodd(Int(value)) && error("Steps per cycle must be even")
    return Int(value)
end

function get_bool(payload,key,default::Bool)
    value = lowercase(string(get(payload,key,default)))
    value in ("true","1","yes","on") && return true
    value in ("false","0","no","off") && return false
    error("Invalid boolean for $key")
end

get_string(payload,key,default::String) = string(get(payload,key,default))

end
