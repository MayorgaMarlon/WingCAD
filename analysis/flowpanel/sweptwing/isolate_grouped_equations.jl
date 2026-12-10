# Same connected triangles and triangle LS postprocessing; vary unknown/equation spaces.
include(joinpath(@__DIR__,"compare_same_mesh_methods.jl"))
normal=pnl.calc_normals(t);n=t.ncells;nq=n÷2
wake=repeat(direction,1,t.nsheddings)
println("Assembling paired-average equations on the fixed triangle targets");flush(stdout)
G=zeros(n,n);pnl._G_U!(t,G,targets,normal,wake,wake)
columns=G[:,1:2:end]+G[:,2:2:end];G=nothing
A=(columns[1:2:end,:]+columns[2:2:end,:])/2;columns=nothing;GC.gc()
rhs_tri=-vec(transpose(v*direction)*normal)
rhs=(rhs_tri[1:2:end]+rhs_tri[2:2:end])/2
averaged=zeros(nq);solve_memory_bounded!(averaged,A,rhs);A=nothing;GC.gc()
original=copy(t.strength[:,1]);records=Dict{String,Any}[]
reference_principal=nothing
for (label,gamma) in (("triangular",original),("grouped_center",repeat(parent.gamma;inner=2)),
                      ("grouped_average_equations",repeat(averaged;inner=2)))
    t.strength[:,1].=gamma
    # Re-evaluate all components from the prescribed solved strengths, avoiding shared views.
    induced=zeros(size(targets));pnl.Uind!(t,targets,induced)
    principal=induced.+v*direction
    least_squares_gradient!(t)
    gradient=reduce(hcat,pnl.get_field(t,"Ugradmu")["field_data"])
    velocity=principal+gradient
    raw=vec(1 .-sum(abs2,velocity;dims=1)/v^2);cp=copy(raw)
    for e in eachcol(t.shedding);a,b=e[1],e[4];cp[a]=cp[b]=(raw[a]+raw[b])/2;end
    force=-.5*cfg["density_kg_m3"]*v^2 .*normal.*transpose(cp.*areas)
    residual=vec(sum(principal.*normal;dims=1))
    pair_residual=(residual[1:2:end]+residual[2:2:end])/2
    if label=="grouped_average_equations";@assert maximum(abs.(pair_residual))<1e-8*v;end
    cl=dot(vec(sum(force;dims=2)),lift)/qS;cd=dot(vec(sum(force;dims=2)),direction)/qS
    if label=="triangular"
        @assert abs(cl-coeff["CL"])<1e-9 && abs(cd-coeff["CD_inviscid"])<1e-9
        global reference_principal=copy(principal)
    end
    row=Dict("case"=>label,"unknowns"=>(label=="triangular" ? n : nq),"CL"=>cl,"CD"=>cd,
        "triangle_normal_rms_mps"=>sqrt(sum(abs2,residual)/n),
        "pair_mean_normal_max_mps"=>maximum(abs.(pair_residual)),
        "principal_difference_vector_rms_mps"=>sqrt(sum(abs2,principal-reference_principal)/n),
        "Cp_min"=>minimum(cp),"Cp_max"=>maximum(cp))
    push!(records,row)
    dest=joinpath(output,label*"_common_reconstruction");mkpath(dest)
    for (field,data) in (("gamma",gamma),("principal",transpose(principal)),("gradient",transpose(gradient)),("velocity",transpose(velocity)),("cp_raw",raw),("cp",cp),("force",transpose(force)))
        writedlm(joinpath(dest,field*".csv"),data,',')
    end
    println(row);flush(stdout)
end
open(joinpath(output,"grouped_equations.toml"),"w") do io
    TOML.print(io,Dict("complete"=>true,"cases"=>records,"triangles"=>n,
        "scope"=>"Same connected mesh, triangle target evaluation, two-ring triangle LS gradient, paired TE Cp and force integration. Grouping restricts strengths to equality per pair; averaged equations retain triangle locations but change test space. Parent-center grouping also changes collocation. Diagnostic common reconstruction, not production parent gradient."))
end
