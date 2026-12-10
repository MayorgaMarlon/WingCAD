using LinearAlgebra, DelimitedFiles, TOML
import FLOWPanel as pnl
import Meshes
function evaluate(folder)
folder=abspath(folder);out=joinpath(folder,"audit.toml")
ispath(out) && error("Existing results preserved")
read(name)=readdlm(joinpath(folder,name*".csv"),',',Float64)
nodes=permutedims(read("nodes"));cells=Int.(read("cells"));ids=Int.(vec(read("ids")))
shedding=permutedims(Int.(read("shedding")))
mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(p)) for p in eachcol(nodes)],
    [Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;CPoffset=1e-14,kerneloffset=1e-8,kernelcutoff=1e-14)
direction=[cosd(4.2),0.,sind(4.2)]
pnl._solvedflag(body,true)
for field in ("Da","Db")
    pnl.add_field(body,field,"vector",collect(eachcol(repeat(direction,1,body.nsheddings))),"system")
end
targets=pnl.calc_controlpoints(body,pnl.calc_normals(body))[:,ids]
velocities=Dict{String,Matrix{Float64}}()
for mode in ("gamma","shared","difference")
    body.strength[:,1].=vec(read(mode));u=zeros(3,length(ids));pnl.Uind!(body,targets,u)
    velocities[mode]=u
end
expected=permutedims(read("expected"));full=velocities["gamma"].+30*direction
replay=maximum(abs.(full-expected));@assert replay<1e-7
linear=maximum(abs.(velocities["shared"]+velocities["difference"]-velocities["gamma"]))
@assert linear<1e-7
gs=permutedims(read("grad_shared"));gd=permutedims(read("grad_difference"))
us=velocities["shared"]+gs;ud=velocities["difference"]+gd
rmsvector(u)=sqrt(sum(abs2,u)/size(u,2))
result=Dict("principal_replay_max_mps"=>replay,"linearity_max_mps"=>linear,"targets"=>length(ids),
    "shared_induced_RMS_mps"=>rmsvector(velocities["shared"]),"shared_gradient_RMS_mps"=>rmsvector(gs),
    "shared_total_RMS_mps"=>rmsvector(us),"difference_total_RMS_mps"=>rmsvector(ud),
    "note"=>"Exact fixed-mesh linear velocity decomposition including original wake. Neither mode is independently a solved flow; no pressure/force superposition or convergence claim.")
writedlm(joinpath(folder,"shared_total_velocity.csv"),permutedims(us),',')
writedlm(joinpath(folder,"difference_total_velocity.csv"),permutedims(ud),',')
open(out,"w") do io;TOML.print(io,result);end
println(result)
end
for folder in ARGS; evaluate(folder); GC.gc(); end
