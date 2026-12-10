using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
import Meshes
base=abspath(ARGS[1]);out=abspath(ARGS[2]);ispath(joinpath(out,"audit.toml")) && error("Preserve results")
loadcsv(folder,name)=readdlm(joinpath(folder,name*".csv"),',',Float64)
nodes=permutedims(loadcsv(base,"nodes"));cells=Int.(loadcsv(base,"cells"));ids=Int.(vec(loadcsv(base,"ids")))
shedding=permutedims(Int.(loadcsv(base,"shedding")))
mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(p)) for p in eachcol(nodes)],[Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;CPoffset=1e-14,kerneloffset=1e-8,kernelcutoff=1e-14)
pnl._solvedflag(body,true);direction=[cosd(4.2),0.,sind(4.2)]
for field in ("Da","Db");pnl.add_field(body,field,"vector",collect(eachcol(repeat(direction,1,body.nsheddings))),"system");end
targets=pnl.calc_controlpoints(body,pnl.calc_normals(body))[:,ids]
body.strength[:,1].=vec(loadcsv(base,"shared"));check=zeros(3,length(ids));pnl.Uind!(body,targets,check)
check+=permutedims(loadcsv(base,"grad_shared"));error=maximum(abs.(check-permutedims(loadcsv(base,"shared_total_velocity"))))
@assert error<1e-7
for count in (8,16)
    body.strength[:,1].=vec(loadcsv(out,"gamma_$count"));velocity=zeros(3,length(ids));pnl.Uind!(body,targets,velocity)
    velocity+=permutedims(loadcsv(out,"gradient_$count"))
    writedlm(joinpath(out,"velocity_$count.csv"),permutedims(velocity),',')
end
open(joinpath(out,"audit.toml"),"w") do io;TOML.print(io,Dict("baseline_replay_max_mps"=>error,"targets"=>length(ids)));end
println("Baseline reproduced: ",error)
