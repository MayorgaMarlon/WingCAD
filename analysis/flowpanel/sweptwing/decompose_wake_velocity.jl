# Independently sum surface rings and wake horseshoes at saved section targets.
using LinearAlgebra, DelimitedFiles, TOML
import FLOWPanel as pnl
folder=abspath(only(ARGS));out=joinpath(folder,"wake_decomposition")
ispath(out) && error("Existing result preserved")
nodes=permutedims(readdlm(joinpath(folder,"nodes.csv"),',',Float64))
cells=readdlm(joinpath(folder,"cells.csv"),',',Int)
gamma=vec(readdlm(joinpath(folder,"gamma.csv"),',',Float64))
ids=vec(readdlm(joinpath(folder,"ids.csv"),',',Int))
shedding=readdlm(joinpath(folder,"shedding.csv"),',',Int)
expected=permutedims(readdlm(joinpath(folder,"expected.csv"),',',Float64))
# At 1e-14 normal offset, centroid evaluation must reproduce saved values.
targets=hcat([vec(sum(nodes[:,cells[i,:]];dims=2))/3 for i in ids]...)
surface=zeros(size(targets));wake=zeros(size(targets));direction=[cosd(4.2),0.,sind(4.2)]
for (i,cell) in enumerate(eachrow(cells))
    pnl.U_vortexring(nodes,cell,gamma[i],targets,surface;offset=1e-8,cutoff=1e-14)
end
for (pi,ia,ib,pj,ja,jb) in eachrow(shedding)
    for (panel,a,b) in ((pi,ia,ib),(pj,ja,jb))
        edge=cells[panel,[a,b]]
        pnl.U_semiinfinite_horseshoe(nodes,edge,direction...,direction...,gamma[panel],targets,wake;
            offset=1e-8,cutoff=1e-14)
    end
end
error=maximum(abs.(surface+wake.+30*direction-expected))
@assert error<1e-7 "Surface + wake + freestream must reproduce saved principal velocity"
mkpath(out)
writedlm(joinpath(out,"surface.csv"),permutedims(surface),',')
writedlm(joinpath(out,"wake.csv"),permutedims(wake),',')
open(joinpath(out,"audit.toml"),"w") do io
    TOML.print(io,Dict("principal_reproduction_max_mps"=>error,"targets"=>length(ids),
        "note"=>"Frozen solved strengths, actual wake pairing, no field modifications."))
end
println("Principal reproduction max error: ",error);flush(stdout)
