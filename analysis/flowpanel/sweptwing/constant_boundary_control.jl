# Fixed physical targets and exact edge cancellation for constant strengths.
using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
function main()
base=abspath(ARGS[1]);out=abspath(ARGS[2]);ispath(out) && error("Preserve previous result");mkpath(out)
loadcsv(folder,name)=readdlm(joinpath(folder,name*".csv"),',',Float64)
ref=joinpath(base,"c36_s24");rn=permutedims(loadcsv(ref,"nodes"));rc=Int.(loadcsv(ref,"cells"));ids=Int.(vec(loadcsv(ref,"ids")))
targets=hcat([vec(sum(rn[:,rc[i,:]];dims=2))/3 for i in ids]...)
writedlm(joinpath(out,"fixed_targets.csv"),permutedims(targets),',')
strength=30*.49784;direction=[cosd(4.2),0.,sind(4.2)];rows=Dict{String,Any}[];reference=nothing
for name in ("c36_s16","c36_s24","c36_s36")
    folder=joinpath(base,name);nodes=permutedims(loadcsv(folder,"nodes"));cells=Int.(loadcsv(folder,"cells"));shedding=Int.(loadcsv(folder,"shedding"))
    surface=zeros(size(targets));boundary=zeros(size(targets));wake=zeros(size(targets))
    edges=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int}}}()
    for cell in eachrow(cells)
        pnl.U_vortexring(nodes,cell,strength,targets,surface;offset=1e-8,cutoff=1e-14)
        for k in 1:3
            a=cell[k];b=cell[mod1(k+1,3)];push!(get!(edges,minmax(a,b),Tuple{Int,Int}[]),(a,b))
        end
    end
    boundary_count=0
    for pairs in values(edges)
        @assert length(pairs)<=2
        if length(pairs)==2
            @assert pairs[1]==reverse(pairs[2]) "Interior winding mismatch"
        else
            a,b=only(pairs);boundary_count+=1
            pnl.U_boundvortex(nodes[:,a]...,nodes[:,b]...,strength,targets,boundary;offset=1e-8,cutoff=1e-14)
        end
    end
    for (pi,ia,ib,pj,ja,jb) in eachrow(shedding)
        for (panel,a,b) in ((pi,ia,ib),(pj,ja,jb))
            pnl.U_semiinfinite_horseshoe(nodes,cells[panel,[a,b]],direction...,direction...,strength,targets,wake;offset=1e-8,cutoff=1e-14)
        end
    end
    error=maximum(abs.(surface-boundary));wake_max=maximum(abs.(wake))
    # Record failures rather than masking them: this experiment tests cancellation.
    total=surface+wake
    if isnothing(reference);reference=copy(total);end
    row=Dict{String,Any}("case"=>name,"panels"=>size(cells,1),"boundary_edges"=>boundary_count,
        "surface_boundary_max_difference_mps"=>error,"wake_max_mps"=>wake_max,
        "fixed_target_difference_from_first_RMS_mps"=>sqrt(sum(abs2,total-reference)/size(targets,2)),
        "cancellation_passed"=>(error<1e-7 && wake_max<1e-7))
    push!(rows,row);writedlm(joinpath(out,name*"_velocity.csv"),permutedims(total),',')
    println(row);flush(stdout)
end
open(joinpath(out,"audit.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows,"targets"=>size(targets,2),"note"=>"Same physical target coordinates for all meshes; constant strength and zero surface gradient. No aerodynamic solve."));end
end
main()
