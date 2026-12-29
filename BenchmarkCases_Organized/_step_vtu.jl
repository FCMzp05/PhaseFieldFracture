# Multiple thresholds can be crossed in one step. Keep all requested names
# but interpolate and serialize a given set of fields only once per step.
# Each case and field layout gets its own writer.
function step_vtu(writer)
    last_step = nothing
    source = ""
    function save(step, base, args...)
        path = base * ".vtu"
        if step != last_step
            writer(base, args...)
            source = path
            last_step = step
        elseif path != source
            cp(source, path; force=isfile(path))
        end
        return nothing
    end
end
