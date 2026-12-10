# Diagnostic comparison: identical surface, intentionally different discretizations.
include(joinpath(@__DIR__,"solve_parent_panels.jl"))
length(ARGS)==2 || error("Usage: compare_same_mesh_methods.jl SOURCE NEW_OUTPUT")
source, output=abspath.(ARGS)
ispath(output) && error("Existing output preserved")
mkpath(output)
tri_folder=joinpath(output,"triangular");mkpath(tri_folder)
for f in ("case.toml","nodes_C.csv","cells_C.csv")
    cp(joinpath(source,f),joinpath(tri_folder,f))
end
tri,coeff=run_ordered(tri_folder)
parent=run_parent(source,joinpath(output,"parent");return_diagnostics=true)
t=only(tri.bodies);p=parent.body
nodes(b)=hcat([pnl.gt.get_node(b.grid,i) for i in 1:b.nnodes]...)
cells(b)=hcat([collect(pnl.gt.get_cell(b.grid,i)) for i in 1:b.ncells]...)
@assert nodes(t)==nodes(p) && cells(t)==cells(p)
@assert pnl.calc_normals(t)==pnl.calc_normals(p)
# Wake segment ordering is immaterial; require identical oriented panel-edge tuples.
@assert Set(Tuple(c) for c in eachcol(t.shedding))==Set(Tuple(c) for c in eachcol(p.shedding))
cfg=TOML.parsefile(joinpath(source,"case.toml"));v=cfg["speed_mps"]
direction=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])];lift=cross(direction,[0.,1.,0.])
for name in ("Da","Db")
    @assert all(norm(x-direction)<1e-12 for x in pnl.get_field(t,name)["field_data"])
    @assert all(norm(x-direction)<1e-12 for x in pnl.get_field(p,name)["field_data"])
end
rows=Dict{String,Any}()
function metric(name,a,b)
    d=a-b
    rows[name]=Dict("max_abs"=>maximum(abs.(d)),"rms_components"=>sqrt(sum(abs2,d)/length(d)))
    writedlm(joinpath(output,name*"_triangular.csv"),a,',')
    writedlm(joinpath(output,name*"_parent.csv"),b,',')
end
metric("strength_per_triangle",t.strength,p.strength)
# Same physical targets for both kernels: no interpolation or smoothing.
targets=pnl.calc_controlpoints(t,pnl.calc_normals(t))
ut=zeros(size(targets));up=zeros(size(targets))
pnl.Uind!(t,targets,ut);pnl.Uind!(p,targets,up)
metric("induced_at_triangle_targets",ut,up)
utp=zeros(size(parent.centers));upp=zeros(size(parent.centers))
pnl.Uind!(t,parent.centers,utp);pnl.Uind!(p,parent.centers,upp)
metric("induced_at_parent_targets",utp,upp)
tf(name)=reduce(hcat,pnl.get_field(tri,name)["field_data"])
# Following fields are cellwise representations, NOT common-point velocities.
metric("gradient_cell_representation",tf("Ugradmu"),repeat(parent.grad;inner=(1,2)))
metric("Cp_cell_representation",vec(tf("Cp")),repeat(parent.cp;inner=2))
n=nodes(t);c=transpose(cells(t))
areas=[norm(cross(n[:,r[2]]-n[:,r[1]],n[:,r[3]]-n[:,r[1]]))/2 for r in eachrow(c)]
fp=-.5*cfg["density_kg_m3"]*v^2 .*pnl.calc_normals(t).*transpose(areas.*repeat(parent.cp;inner=2))
metric("forces_per_triangle",tf("F"),fp)
qS=.5*cfg["density_kg_m3"]*v^2*cfg["sref_m2"]
parent_coeff=[dot(vec(sum(fp;dims=2)),axis)/qS for axis in (lift,direction)]
metric("CL_CD",[coeff["CL"],coeff["CD_inviscid"]],parent_coeff)
audit=Dict("same_nodes_cells_normals_wake"=>true,"metrics"=>rows,
    "triangular_CL"=>coeff["CL"],"triangular_CD"=>coeff["CD_inviscid"],
    "parent_CL"=>parent_coeff[1],"parent_CD"=>parent_coeff[2],
    "triangles"=>t.ncells,"source"=>source,
    "interpretation"=>"Different unknowns and collocation points. Common-target induced velocities isolate solved strengths; cellwise pressure/gradient differences also include reconstruction and sampling. This is not a convergence test.",
    "source_hashes"=>Dict(f=>bytes2hex(sha256(read(joinpath(source,f)))) for f in ("case.toml","nodes_C.csv","cells_C.csv")))
open(joinpath(output,"comparison.toml"),"w") do io;TOML.print(io,audit);end
println(audit)
