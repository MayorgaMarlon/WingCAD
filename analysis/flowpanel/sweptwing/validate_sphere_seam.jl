# Same sphere triangles, Gamma and principal velocity; only neighbour topology changes.
include(joinpath(@__DIR__,"validate_sphere.jl"))
length(ARGS)==1 || error("Usage: validate_sphere_seam.jl NEW_OUTPUT.toml")
output=abspath(ARGS[1]);ispath(output) && error("Existing audit preserved")
rows=Dict{String,Any}[]
for level in 2:4
    grid=sphere(level)
    body=pnl.RigidWakeBody{pnl.VortexRing,2}(grid,zeros(Int,6,0);CPoffset=1e-14)
    normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
    pnl.solve(body,repeat([1.,0.,0.],1,body.ncells),zeros(3,0),zeros(3,0);solver=solve_memory_bounded!)
    principal=pnl.calcfield_U(body,body);gamma=copy(body.strength[:,1])
    radial=centers./sqrt.(sum(abs2,centers;dims=1));exactcp=vec(1 .-2.25.*(1 .-radial[1,:].^2))
    native=pnl.calcfield_Ugradmu(body;addfield=false)
    least_squares_gradient!(body);ls=hcat(pnl.get_field(body,"Ugradmu")["field_data"]...)
    splitnative=zeros(size(native));splitls=zeros(size(ls));seen=zeros(Int,body.ncells)
    for positive in (true,false)
        indices=findall(vec(centers[2,:].>=0).==positive)
        cells=[collect(pnl.gt.get_cell(grid,i)) for i in indices]
        used=sort(unique(vcat(cells...)));mapping=Dict(old=>i for (i,old) in enumerate(used))
        mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(pnl.gt.get_node(grid,i))) for i in used],
            [Meshes.connect(Tuple(mapping[j] for j in cell),Meshes.Triangle) for cell in cells])
        half=pnl.RigidWakeBody{pnl.VortexRing,2}(pnl.gt.GridTriangleSurface(mesh),zeros(Int,6,0);CPoffset=1e-14)
        half.strength[:,1].=gamma[indices];pnl._solvedflag(half,true)
        @assert maximum(abs.(pnl.calc_normals(half)-normals[:,indices]))<1e-12
        @assert maximum(abs.(pnl.calc_controlpoints(half,pnl.calc_normals(half))-centers[:,indices]))<1e-12
        splitnative[:,indices].=pnl.calcfield_Ugradmu(half;addfield=false)
        least_squares_gradient!(half);splitls[:,indices].=hcat(pnl.get_field(half,"Ugradmu")["field_data"]...)
        seen[indices].+=1
    end
    @assert all(seen.==1)
    for (method,joined,split) in (("native",native,splitnative),("least_squares",ls,splitls))
        cpjoined=vec(1 .-sum(abs2,principal+joined;dims=1));cpsplit=vec(1 .-sum(abs2,principal+split;dims=1))
        seam=abs.(radial[2,:]).<.15
        row=Dict{String,Any}("panels"=>body.ncells,"method"=>method,
            "joined_Cp_RMS"=>sqrt(sum(abs2,cpjoined-exactcp)/body.ncells),
            "split_Cp_RMS"=>sqrt(sum(abs2,cpsplit-exactcp)/body.ncells),
            "topology_change_Cp_RMS"=>sqrt(sum(abs2,cpsplit-cpjoined)/body.ncells),
            "seam_joined_Cp_RMS"=>sqrt(sum(abs2,(cpjoined-exactcp)[seam])/sum(seam)),
            "seam_split_Cp_RMS"=>sqrt(sum(abs2,(cpsplit-exactcp)[seam])/sum(seam)))
        push!(rows,row);println(row);flush(stdout)
    end
    GC.gc()
end
mkpath(dirname(output))
open(output,"w") do io;TOML.print(io,Dict("cases"=>rows,"same_geometry"=>true,"same_potential"=>true,
    "same_principal_velocity"=>true,"note"=>"Artificial partition of a smooth closed sphere; no split-body re-solve. This does not reproduce the wing root crease or its trailing edge."));end
