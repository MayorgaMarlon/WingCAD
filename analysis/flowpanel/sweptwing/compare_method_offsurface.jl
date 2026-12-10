# Includes the frozen same-mesh solves, retaining both bodies for evaluation.
include(joinpath(@__DIR__,"compare_same_mesh_methods.jl"))
normals=pnl.calc_normals(t)
# Deterministic subset spanning the entire wing; identical physical targets.
ids=unique(round.(Int,range(1,t.ncells;length=min(512,t.ncells))))
base=targets[:,ids]; normal=normals[:,ids]
chord=.49784
saved=copy(t.strength)
records=Dict{String,Any}[]
for distance in (0.,.001,.003,.01,.03,.1,.3)
    points=base.+distance*chord.*normal
    a=zeros(size(points));b=zeros(size(points))
    t.strength.=saved
    pnl.Uind!(t,points,a);pnl.Uind!(p,points,b)
    difference=a-b
    # On an identical mesh, prescribed equal strengths must produce equal U.
    t.strength.=p.strength
    equal=zeros(size(points));pnl.Uind!(t,points,equal)
    identity_error=maximum(abs.(equal-b))
    @assert identity_error<1e-8 "Equal-strength kernel/wake identity failed"
    push!(records,Dict("distance_over_chord"=>distance,
        "rms_component_difference_mps"=>sqrt(sum(abs2,difference)/length(difference)),
        "maximum_component_difference_mps"=>maximum(abs.(difference)),
        "equal_strength_maximum_difference_mps"=>identity_error))
    writedlm(joinpath(output,"offsurface_$(distance)_targets.csv"),transpose(points),',')
    writedlm(joinpath(output,"offsurface_$(distance)_triangular.csv"),transpose(a),',')
    writedlm(joinpath(output,"offsurface_$(distance)_parent.csv"),transpose(b),',')
end
t.strength.=saved
open(joinpath(output,"offsurface.toml"),"w") do io
    TOML.print(io,Dict("targets_per_distance"=>length(ids),"records"=>records,
        "note"=>"Same physical targets along triangle normals; principal induced field only, no pressure-gradient correction. A single mesh, not convergence. Positive offsets are not certified exterior near all concave regions."))
end
println(records)
