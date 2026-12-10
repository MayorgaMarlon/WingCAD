# Check memory optimization replay and a separate symmetric zero-incidence case.
include(joinpath(@__DIR__,"solve_parent_panels.jl"))
root=normpath(joinpath(@__DIR__,"..","..",".."))
base=joinpath(root,"exports","flowpanel","weber")
out=joinpath(base,"parent_panel_validation")
ispath(out) && error("Existing validation preserved")
mkpath(out)
run_parent(joinpath(base,"uniform_span_cross","c36_s16"),joinpath(out,"replay"))
errors=Dict{String,Float64}()
for field in ("cp","gamma","velocity")
    old=readdlm(joinpath(base,"parent_panel_control","c36_s16",field*".csv"),',',Float64)
    new=readdlm(joinpath(out,"replay",field*".csv"),',',Float64)
    errors[field]=maximum(abs.(new-old))
    @assert errors[field]<1e-8 "Blocked assembly changed the solution"
end
run_parent(joinpath(base,"uniform_span_arc","medium"),joinpath(out,"zero_aoa");zero_aoa=true)
zero=TOML.parsefile(joinpath(out,"zero_aoa","audit.toml"))
@assert abs(zero["CL"])<1e-6 "Symmetric wing must have zero lift at zero incidence"
open(joinpath(out,"audit.toml"),"w") do io
    TOML.print(io,Dict("replay_max_errors"=>errors,"zero_aoa_CL"=>zero["CL"],
        "zero_aoa_CD"=>zero["CD"],"passed"=>true,
        "note"=>"Replay tolerance 1e-8; zero-lift symmetry tolerance 1e-6. Zero-incidence drag is reported, not fitted or subtracted. These checks alone do not prove aerodynamic accuracy."))
end
println("Parent replay and symmetry validation complete");flush(stdout)
iseven(length(ARGS)) || error("Optional arguments must be SOURCE OUTPUT pairs")
# Larger runs are authorized only after the replay and symmetry checks pass.
for k in 1:2:length(ARGS)
    run_parent(abspath(ARGS[k]),abspath(ARGS[k+1]));GC.gc()
end
