#!/usr/bin/env julia
# Reproduce the computational results of the article and supplementary material.
# Usage:
#   julia -t 8 --project=. scripts/reproduce_paper.jl                      # everything
#   julia -t 8 --project=. scripts/reproduce_paper.jl --group main
#   julia -t 8 --project=. scripts/reproduce_paper.jl --group supplementary
#   julia -t 8 --project=. scripts/reproduce_paper.jl --group result_3
#   julia -t 8 --project=. scripts/reproduce_paper.jl --group time_to_reduction
#   julia -t 8 --project=. scripts/reproduce_paper.jl --list
# A group is all, main, supplementary, result_1..result_4 or the name of one script.
# The Julia thread count is passed to every script. Long campaigns save finished
# jobs progressively and resume when rerun (see README). PAPER_RE_LIMIT=n runs
# only the first n Reynolds numbers and writes to `re_limit_<n>` folders.
# A probe run (PAPER_PROBE=1) changes resolution and is never scientific output.

const ROOT = normpath(joinpath(@__DIR__, ".."))
const GROUPS = [
    "result_1" => ["scripts/result_1_nutrient_transfer.jl",
                   "scripts/result_1_asymptotic_profiles.jl"],
    "result_2" => ["scripts/result_2_transfer_regime_map.jl",
                   "scripts/supplementary/fig2_critical_contour.jl"],
    "result_3" => ["scripts/result_3_reynolds_threshold.jl"],
    "result_4" => ["scripts/result_4_stress_detachment.jl"],
    "supplementary" => [
        "scripts/supplementary/antibiotic_depletion.jl",
        "scripts/supplementary/detachment_parameter_sensitivity.jl",
        "scripts/supplementary/sensitivity_m_q.jl",
        "scripts/supplementary/sensitivity_p_dose.jl",
        "scripts/supplementary/transfer_detachment_map.jl",
        "scripts/supplementary/time_to_reduction.jl",
    ],
]
const MAIN = reduce(vcat, [last(g) for g in GROUPS if startswith(first(g), "result_")])
const ALL = vcat(MAIN, Dict(GROUPS)["supplementary"])
script_name(path) = splitext(basename(path))[1]

function option(name, default)
    idx = findfirst(==(name), ARGS)
    return idx === nothing ? default :
        (idx < length(ARGS) ? ARGS[idx+1] : error("Missing value for $name"))
end

if "--list" in ARGS
    for (g, scripts) in GROUPS
        println(g, ": ", join(script_name.(scripts), ", "))
    end
    exit()
end

group = option("--group", "all")
selected = if group == "all"
    ALL
elseif group == "main"
    MAIN
elseif haskey(Dict(GROUPS), group)
    Dict(GROUPS)[group]
else
    matches = filter(p -> script_name(p) == group, ALL)
    isempty(matches) && error("Unknown group $group (use --list)")
    matches
end

nthreads = Threads.nthreads()
println("Reproduction group: ", group, " | scripts: ", length(selected), " | threads: ", nthreads)
if get(ENV, "PAPER_PROBE", "0") == "1"
    println("PROBE MODE: altered resolution. Results must not be used for publication or CSV matching.")
end
for relative in selected
    path = joinpath(ROOT, relative)
    isfile(path) || error("Missing script: $path")
    println("\n=== ", relative, " ===")
    flush(stdout)
    run(`$(Base.julia_cmd()) --threads=$(nthreads) --project=$(ROOT) $(path)`)
end

# Export the figure and table CSVs from the completed campaigns.
python = get(ENV, "PYTHON", "python3")
exporter = joinpath(@__DIR__, "tools", "export_figure_data.py")
run(`$python $exporter`)
println("\nComputed data: ", joinpath(ROOT, "results"))
