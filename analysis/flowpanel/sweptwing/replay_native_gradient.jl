# Reconstruct native FLOWPanel gradients from saved, already solved potentials.
# No influence system solve and no modification to the input solutions.
using LinearAlgebra, DelimitedFiles, TOML
import FLOWPanel as pnl
import Meshes
include(joinpath(@__DIR__, "..", "topology_gradient.jl"))

for folder in ARGS
    nodes=permutedims(readdlm(joinpath(folder,"nodes.csv"),',',Float64))
    cells=readdlm(joinpath(folder,"cells.csv"),',',Int)
    gamma=vec(readdlm(joinpath(folder,"gamma.csv"),',',Float64))
    cfg=TOML.parsefile(joinpath(folder,"case.toml"))
    nc=cfg["contour_intervals"]; ns=2*cfg["span_intervals"]
    points=[Meshes.Point(Tuple(p)) for p in eachcol(nodes)]
    connectivity=[Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)]
    grid=pnl.gt.GridTriangleSurface(Meshes.SimpleMesh(points,connectivity))
    edges=Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
    for (ci,cell) in enumerate(eachrow(cells)), ia in 1:3
        ib=ia%3+1; a,b=cell[ia],cell[ib]
        if (a-1)%nc==0 && (b-1)%nc==0
            push!(get!(edges,minmax(a,b),NTuple{3,Int}[]),(ci,ia,ib))
        end
    end
    shedding=zeros(Int,6,ns)
    for j in 1:ns
        pair=edges[(1+(j-1)*nc,1+j*nc)]
        @assert length(pair)==2
        upper,lower=sort(pair;by=p->sum(nodes[3,n] for n in cells[p[1],:]),rev=true)
        shedding[:,j].=(upper[1],upper[3],upper[2],lower[1],lower[3],lower[2])
    end
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(grid,shedding;CPoffset=1e-14)
    body.strength[:,1].=gamma
    pnl._solvedflag(body,true)
    least_squares_gradient!(body)
    old=hcat(pnl.get_field(body,"Ugradmu")["field_data"]...)
    expected=permutedims(readdlm(joinpath(folder,"baseline_gradient.csv"),',',Float64))
    discrepancy=maximum(abs.(old-expected))
    @assert discrepancy<1e-7 "Saved potential/mesh reconstruction does not match baseline"
    selected=topology_gradient!(body)
    native=hcat(pnl.get_field(body,"Ugradmu")["field_data"]...)
    target=joinpath(folder,"native_gradient.csv")
    ispath(target) && error("Existing native output preserved: $target")
    writedlm(target,permutedims(native),',')
    println(basename(folder),": native gradient saved; baseline max discrepancy=",discrepancy,"; TE cells=",selected)
    flush(stdout)
end
