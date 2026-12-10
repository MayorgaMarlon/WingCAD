using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
import Meshes
function evaluate(base,out,targets)
    ispath(joinpath(out,"audit.toml")) && error("Preserve results")
    loadcsv(folder,name)=readdlm(joinpath(folder,name*".csv"),',',Float64)
    nodes=permutedims(loadcsv(base,"nodes"));cells=Int.(loadcsv(base,"cells"));shedding=permutedims(Int.(loadcsv(base,"shedding")))
    mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(p)) for p in eachcol(nodes)],[Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;CPoffset=1e-14,kerneloffset=1e-8,kernelcutoff=1e-14)
    pnl._solvedflag(body,true);direction=[cosd(4.2),0.,sind(4.2)]
    for field in ("Da","Db");pnl.add_field(body,field,"vector",collect(eachcol(repeat(direction,1,body.nsheddings))),"system");end
    for mode in ("smooth","actual")
        body.strength[:,1].=vec(loadcsv(out,mode*"_gamma"));u=zeros(size(targets));pnl.Uind!(body,targets,u)
        writedlm(joinpath(out,mode*"_induced.csv"),permutedims(u),',')
    end
    open(joinpath(out,"audit.toml"),"w") do io;TOML.print(io,Dict("complete"=>true,"targets"=>size(targets,2)));end
    println(out," complete");flush(stdout)
end
base=abspath(ARGS[1]);out=abspath(ARGS[2]);targets=permutedims(readdlm(joinpath(out,"targets.csv"),',',Float64))
for name in ("c36_s16","c36_s24","c36_s36");evaluate(joinpath(base,name),joinpath(out,name),targets);GC.gc();end
