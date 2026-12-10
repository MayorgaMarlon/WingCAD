# Independent planar manufactured fields: rotation, offsets, linearity, refinement.
using LinearAlgebra,Test
import FLOWPanel as pnl
include(joinpath(@__DIR__,"consistent_structured_gradient.jl"))
@testset "Tangent consistency on a rotated planar patch" begin
    e1=normalize([1.,.3,.2]);e2=normalize(cross([-.2,.4,1.],e1))
    normal=cross(e1,e2);errors=Float64[]
    for n in (8,16,32)
        grid=pnl.gt.Grid([0.,0.,0.],[1.,1.,0.],[n,n,0])
        grid.nodes .= e1*permutedims(grid.nodes[1,:])+e2*permutedims(grid.nodes[2,:])
        body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(grid,1),zeros(Int,6,0);CPoffset=1e-14)
        pnl._solvedflag(body,true)
        normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
        u=vec(e1'*centers);v=vec(e2'*centers)
        body.strength[:,1].=2 .+ 3u .- .7v
        linear,_=tangent_consistent_gradient(body)
        expected=repeat(-.5*(3 .* e1 .- .7 .* e2),1,body.ncells)
        @test maximum(abs.(linear-expected))<1e-8
        body.strength[:,1].+=5.
        shifted,_=tangent_consistent_gradient(body)
        @test maximum(abs.(shifted-linear))<1e-8
        body.strength[:,1] .= u.^2 .+ v.^2
        quadratic,_=tangent_consistent_gradient(body)
        exact=-(e1*permutedims(u)+e2*permutedims(v))
        push!(errors,sqrt(sum(abs2,quadratic-exact)/body.ncells))
    end
    @test all(diff(errors).<0)
    @test errors[end]<errors[1]/2
    println("Independent quadratic RMS, n=8,16,32: ",errors)
end
