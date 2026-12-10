using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
import Meshes
function evaluate(base,out)
    ispath(joinpath(out,"audit.toml")) && error("Preserve completed results")
    loadcsv(folder,name)=readdlm(joinpath(folder,name*".csv"),',',Float64)
    nodes=permutedims(loadcsv(base,"nodes"));cells=Int.(loadcsv(base,"cells"));ids=Int.(vec(loadcsv(base,"ids")))
    shedding=permutedims(Int.(loadcsv(base,"shedding")))
    mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(p)) for p in eachcol(nodes)],[Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;CPoffset=1e-14,kerneloffset=1e-8,kernelcutoff=1e-14)
    pnl._solvedflag(body,true);direction=[cosd(4.2),0.,sind(4.2)]
    for field in ("Da","Db");pnl.add_field(body,field,"vector",collect(eachcol(repeat(direction,1,body.nsheddings))),"system");end
    targets=pnl.calc_controlpoints(body,pnl.calc_normals(body))[:,ids]
    body.strength[:,1].=vec(loadcsv(base,"shared"));u=zeros(3,length(ids));pnl.Uind!(body,targets,u)
    replay=maximum(abs.(u+permutedims(loadcsv(base,"grad_shared"))-permutedims(loadcsv(base,"shared_total_velocity"))))
    @assert replay<1e-7
    for mode in ("constant","smooth")
        body.strength[:,1].=vec(loadcsv(out,mode*"_gamma"));u=zeros(3,length(ids));pnl.Uind!(body,targets,u)
        writedlm(joinpath(out,mode*"_induced.csv"),permutedims(u),',')
    end
    open(joinpath(out,"audit.toml"),"w") do io;TOML.print(io,Dict("replay_max_mps"=>replay,"targets"=>length(ids)));end
    println(out," complete; replay=",replay);flush(stdout)
end
base=abspath(ARGS[1]);out=abspath(ARGS[2])
for name in ("c36_s16","c36_s24","c36_s36");evaluate(joinpath(base,name),joinpath(out,name));GC.gc();end
