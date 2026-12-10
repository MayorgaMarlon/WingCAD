# Validate the actual triangular LS surface-velocity path before Bernoulli.
include(joinpath(@__DIR__,"validate_sphere.jl"))
length(ARGS)==1 || error("Usage: validate_surface_velocity.jl NEW_OUTPUT")
output=abspath(ARGS[1]);ispath(output) && error("Existing output preserved");mkpath(output)
rows=Dict{String,Any}[]
vrms(a)=sqrt(sum(abs2,a)/size(a,2))
for level in 1:4
    body=pnl.RigidWakeBody{pnl.VortexRing,2}(sphere(level),zeros(Int,6,0);CPoffset=1e-14)
    normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
    pnl.solve(body,repeat([1.,0.,0.],1,body.ncells),zeros(3,0),zeros(3,0);solver=solve_memory_bounded!)
    principal=copy(pnl.calcfield_U(body,body))
    least_squares_gradient!(body)
    gradient=reduce(hcat,pnl.get_field(body,"Ugradmu")["field_data"])
    pnl.addfields(body,"Ugradmu","U")
    velocity=reduce(hcat,pnl.get_field(body,"U")["field_data"])
    @assert maximum(abs.(velocity-principal-gradient))<1e-12
    radial=centers./sqrt.(sum(abs2,centers;dims=1))
    exact=1.5.*([1.,0.,0.].-radial.*radial[1:1,:])
    cp=topology_pressure!(body,1.)
    cp_formula=vec(1 .-sum(abs2,velocity;dims=1))
    @assert maximum(abs.(cp-cp_formula))<1e-12
    cp_exact=vec(1 .-sum(abs2,exact;dims=1))
    delta=velocity-exact
    tangent_delta=delta-radial.*sum(delta.*radial;dims=1)
    row=Dict("panels"=>body.ncells,"principal_velocity_error_rms"=>vrms(principal-exact),
        "surface_velocity_error_rms"=>vrms(delta),"tangential_error_rms"=>vrms(tangent_delta),
        "normal_radial_rms"=>sqrt(sum(abs2,sum(velocity.*radial;dims=1))/body.ncells),
        "normal_facet_rms"=>sqrt(sum(abs2,sum(velocity.*normals;dims=1))/body.ncells),
        "gradient_normal_max"=>maximum(abs.(sum(gradient.*normals;dims=1))),
        "Cp_error_rms"=>sqrt(sum(abs2,cp-cp_exact)/length(cp)),
        "Cp_formula_max_difference"=>maximum(abs.(cp-cp_formula)))
    push!(rows,row)
    writedlm(joinpath(output,"fields_$(body.ncells).csv"),
        hcat(transpose(radial),transpose(principal),transpose(gradient),transpose(velocity),transpose(exact),cp,cp_exact),',')
    open(joinpath(output,"audit.toml"),"w") do io
        TOML.print(io,Dict("complete"=>level==4,"cases"=>rows,
            "scope"=>"Closed triangular sphere, same LS routine as triangular WingCAD path. Does not validate parent-panel reconstruction or wing wake.",
            "exact_surface_velocity"=>"1.5*(e_x-rhat_x*rhat), Uinf=1",
            "comparison"=>"Facet-center numerical values compared with analytic sphere at radial projection; includes geometric discretization error."))
    end
    println(row);flush(stdout);GC.gc()
end
