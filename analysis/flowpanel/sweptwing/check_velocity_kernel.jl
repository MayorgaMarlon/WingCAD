# Saved Gamma, same wake and surface targets; no new solve and no Cp smoothing.
using LinearAlgebra, DelimitedFiles, TOML
import FLOWPanel as pnl
import Meshes
folder=abspath(only(ARGS));output=joinpath(folder,"audit.toml")
ispath(output) && error("Existing audit preserved")
nodes=permutedims(readdlm(joinpath(folder,"nodes.csv"),',',Float64))
cells=readdlm(joinpath(folder,"cells.csv"),',',Int)
gamma=vec(readdlm(joinpath(folder,"gamma.csv"),',',Float64))
ids=vec(readdlm(joinpath(folder,"ids.csv"),',',Int))
shedding=permutedims(readdlm(joinpath(folder,"shedding.csv"),',',Int))
expected=permutedims(readdlm(joinpath(folder,"expected.csv"),',',Float64))
gradient=permutedims(readdlm(joinpath(folder,"gradient.csv"),',',Float64))
mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(p)) for p in eachcol(nodes)],
    [Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
direction=[cosd(4.2),0.,sind(4.2)];rows=Dict{String,Any}[]
for kernel in (1e-8,1e-10,1e-6)
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;
        CPoffset=1e-14,kerneloffset=kernel,kernelcutoff=1e-14)
    body.strength[:,1].=gamma;pnl._solvedflag(body,true)
    for field in ("Da","Db")
        pnl.add_field(body,field,"vector",collect(eachcol(repeat(direction,1,body.nsheddings))),"system")
    end
    targets=pnl.calc_controlpoints(body,pnl.calc_normals(body))[:,ids]
    velocity=repeat(30*direction,1,length(ids))
    pnl.Uind!(body,targets,velocity)
    difference=maximum(abs.(velocity-expected))
    kernel==1e-8 && @assert difference<1e-7 "Saved velocity reproduction failed"
    cp=vec(1 .-sum(abs2,velocity+gradient;dims=1)./900)
    baseline=vec(1 .-sum(abs2,expected+gradient;dims=1)./900)
    row=Dict{String,Any}("kernel_offset"=>kernel,"velocity_max_difference_mps"=>difference,
        "raw_Cp_max_difference"=>maximum(abs.(cp-baseline)))
    push!(rows,row);println(row);flush(stdout)
end
open(output,"w") do io;TOML.print(io,Dict("cases"=>rows,"targets"=>length(ids),
    "note"=>"Frozen strengths and gradient; same surface control points. Sensitivity check only, not a re-solved convergence study."));end
