# Full velocity and pressure validation, fixed solved Gamma per mesh.
include(joinpath(@__DIR__,"validate_sphere.jl"))
include(joinpath(@__DIR__,"consistent_structured_gradient.jl"))
length(ARGS)==1 || error("Usage: validate_coupled_sphere.jl NEW_DIRECTORY")
output=abspath(ARGS[1]);ispath(output) && error("Existing results preserved");mkpath(output)
rows=Dict{String,Any}[]
for level in 1:4
    body=pnl.RigidWakeBody{pnl.VortexRing,2}(sphere(level),zeros(Int,6,0);CPoffset=1e-14)
    normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
    @assert all(vec(sum(normals.*centers;dims=1)).>0)
    pnl.solve(body,repeat([1.,0.,0.],1,body.ncells),zeros(3,0),zeros(3,0);solver=solve_memory_bounded!)
    principal=pnl.calcfield_U(body,body)
    gamma=copy(body.strength[:,1])
    radial=centers./sqrt.(sum(abs2,centers;dims=1))
    exact=1.5.*([1.,0.,0.].-radial.*permutedims(radial[1,:]))
    exactcp=vec(1 .-sum(abs2,exact;dims=1))
    native=pnl.calcfield_Ugradmu(body;addfield=false)
    body.strength[:,1].=1.
    unit=pnl.calcfield_Ugradmu(body;addfield=false)
    body.strength[:,1].=gamma
    least_squares_gradient!(body)
    ls=hcat(pnl.get_field(body,"Ugradmu")["field_data"]...)
    tangent,diag=tangent_consistent_gradient(body)
    for (method,grad) in (("native",native),("least_squares",ls),("constant_consistent",native-unit.*permutedims(gamma)),("tangent_consistent",tangent))
        velocity=principal+grad
        cp=vec(1 .-sum(abs2,velocity;dims=1))
        # Reference legacy sphere report uses unweighted per-panel Cp RMS.
        row=Dict{String,Any}("panels"=>body.ncells,"method"=>method,
            "Cp_RMS_error"=>sqrt(sum(abs2,cp-exactcp)/body.ncells),
            "Cp_max_error"=>maximum(abs.(cp-exactcp)),
            "velocity_vector_RMS_error"=>sqrt(sum(abs2,velocity-exact)/body.ncells),
            "velocity_normal_RMS"=>sqrt(sum(abs2,sum(velocity.*normals;dims=1))/body.ncells),
            "principal_normal_RMS"=>sqrt(sum(abs2,sum(principal.*normals;dims=1))/body.ncells),
            "Cp_min"=>minimum(cp),"Cp_max"=>maximum(cp),
            "constant_response_max"=>maximum(abs.(unit)))
        method=="tangent_consistent" && merge!(row,diag)
        push!(rows,row)
        println(body.ncells," ",method," velocity RMS=",row["velocity_vector_RMS_error"]," Cp RMS=",row["Cp_RMS_error"]);flush(stdout)
    end
    open(joinpath(output,"audit.toml"),"w") do io
        TOML.print(io,Dict("cases"=>rows,"complete"=>level==4,"Cp_RMS_limit"=>.05,
           "analytic_velocity"=>"1.5 (e_x - rhat_x rhat), unit sphere, Uinf=1",
           "note"=>"Same solved Gamma and principal velocity per mesh. Closed smooth sphere does not validate open wing edges."))
    end
    GC.gc()
end
