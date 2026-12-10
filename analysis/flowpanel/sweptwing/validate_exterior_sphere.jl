# Exact exterior field: unit sphere, unit freestream along x.
# Fixed physical targets across all meshes. No surface gradient outside.
include(joinpath(@__DIR__, "validate_sphere.jl"))
length(ARGS)==1 || error("Usage: validate_exterior_sphere.jl NEW_DIRECTORY")
output=abspath(ARGS[1]);ispath(output) && error("Existing results preserved");mkpath(output)
rows=Dict{String,Any}[]
# Deterministic equal-area directions, independent of triangulation.
n=256
directions=hcat([[sqrt(1-z*z)*cos(i*pi*(3-sqrt(5.))),sqrt(1-z*z)*sin(i*pi*(3-sqrt(5.))),z]
                for (i,z) in enumerate(range(-1+1/n,1-1/n;length=n))]...)
for level in 1:4
    body=pnl.RigidWakeBody{pnl.VortexRing,2}(sphere(level),zeros(Int,6,0);CPoffset=1e-14)
    normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
    @assert all(vec(sum(normals.*centers;dims=1)).>0)
    pnl.solve(body,repeat([1.,0.,0.],1,body.ncells),zeros(3,0),zeros(3,0);solver=solve_memory_bounded!)
    for distance in (.3,.1,.03,.01,.003,.001)
        radius=1+distance;targets=radius.*directions
        induced=zeros(size(targets));pnl.Uind!(body,targets,induced)
        exact=( [1.,0.,0.] .- 3 .*directions.*permutedims(directions[1,:]) )./(2*radius^3)
        delta=induced-exact
        push!(rows,Dict("panels"=>body.ncells,"distance_over_radius"=>distance,
             "velocity_RMS_error"=>sqrt(sum(abs2,delta)/n),
             "velocity_max_error"=>maximum(sqrt.(sum(abs2,delta;dims=1)))))
        writedlm(joinpath(output,"u_$(body.ncells)_$(distance).csv"),permutedims(induced),',')
    end
    open(joinpath(output,"audit.toml"),"w") do io
        TOML.print(io,Dict("cases"=>rows,"complete"=>level==4,
          "exact_induced"=>"(e_x - 3 rhat_x rhat)/(2 r^3)","targets"=>n,
          "note"=>"Unit sphere and freestream. Physical targets identical; solved strengths; no gradient outside."))
    end
    println("Exterior sphere ",body.ncells," complete");flush(stdout);GC.gc()
end
