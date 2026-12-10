# Controlled bridge: same parent unknowns, triangle control points, unweighted LS.
include(joinpath(@__DIR__,"compare_same_mesh_methods.jl"))
normal=pnl.calc_normals(t)
wake=repeat(direction,1,t.nsheddings)
nq=t.ncells÷2
println("Assembling grouped strengths at all triangle control points");flush(stdout)
G=zeros(t.ncells,t.ncells)
pnl._G_U!(t,G,targets,normal,wake,wake)
A=G[:,1:2:end]+G[:,2:2:end];G=nothing;GC.gc()
rhs=-vec(transpose(v*direction)*normal)
println("Solving unweighted rectangular least squares: ",size(A));flush(stdout)
gamma_ls=A\rhs
residual=A*gamma_ls-rhs
normal_equation=norm(transpose(A)*residual,Inf)/max(norm(A,1)*norm(residual,Inf),1.)
@assert normal_equation<1e-8 "Least-squares stationarity check failed"
A=nothing;GC.gc()
original=copy(t.strength)
t.strength[:,1].=repeat(gamma_ls;inner=2)
writedlm(joinpath(output,"grouped_triangle_gamma.csv"),gamma_ls,',')
ids=unique(round.(Int,range(1,t.ncells;length=512)))
records=Dict{String,Any}[]
for distance in (0.,.001,.01,.03,.1,.3)
    points=targets[:,ids]+distance*.49784*normal[:,ids]
    grouped=zeros(size(points));parent_u=zeros(size(points));triangle_u=zeros(size(points))
    pnl.Uind!(t,points,grouped);pnl.Uind!(p,points,parent_u)
    t.strength.=original;pnl.Uind!(t,points,triangle_u)
    t.strength[:,1].=repeat(gamma_ls;inner=2)
    rms(x)=sqrt(sum(abs2,x)/length(x))
    push!(records,Dict("distance_over_chord"=>distance,
        "grouped_triangle_vs_parent_rms_mps"=>rms(grouped-parent_u),
        "grouped_triangle_vs_triangular_rms_mps"=>rms(grouped-triangle_u),
        "parent_vs_triangular_rms_mps"=>rms(parent_u-triangle_u)))
end
t.strength.=original
audit=Dict("records"=>records,"triangles"=>t.ncells,"grouped_unknowns"=>nq,
    "normal_residual_max_mps"=>maximum(abs.(residual)),
    "normal_residual_rms_mps"=>sqrt(sum(abs2,residual)/length(residual)),
    "normalized_stationarity"=>normal_equation,
    "note"=>"Bridge diagnostic only: parent unknowns with all triangle collocation equations, solved by unweighted least squares. Changing collocation also changes square enforcement to overdetermined residual minimization. Not a production correction or convergence result.")
open(joinpath(output,"collocation_control.toml"),"w") do io;TOML.print(io,audit);end
println(audit)
