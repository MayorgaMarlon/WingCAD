# Native tutorial versus CSV/ordered adapter: identical mesh, not convergence.
include(joinpath(@__DIR__, "verify_official_adapter.jl"))
checks = Dict{String,Any}()
function compare_stage(name, a, c, tolerance)
    same = size(a) == size(c)
    delta = same ? maximum(abs.(a .- c)) : Inf
    checks[name] = Dict("maximum_absolute_difference"=>delta,
        "tolerance"=>tolerance, "same_shape"=>same,
        "passed"=>same && delta <= tolerance)
    for (route, values) in (("native",a),("adapter",c))
        writedlm(joinpath(output, name*"_"*route*".csv"),values,',')
    end
end
fieldmatrix(b, name) = reduce(hcat,pnl.get_field(b,name)["field_data"])
for (index,(a,c)) in enumerate(zip(official.bodies, adapted.bodies))
    prefix="half$(index)_"
    nodes(b)=hcat([pnl.gt.get_node(b.grid,i) for i in 1:b.grid.nnodes]...)
    cells(b)=hcat([pnl.gt.get_cell(b.grid,i) for i in 1:b.ncells]...)
    compare_stage(prefix*"coordinates",nodes(a),nodes(c),0.)
    compare_stage(prefix*"connectivity",cells(a),cells(c),0.)
    compare_stage(prefix*"wake_connectivity",a.shedding,c.shedding,0.)
    compare_stage(prefix*"strength",a.strength,c.strength,1e-8)
    compare_stage(prefix*"numerical_offsets",[a.CPoffset,a.kerneloffset],
        [c.CPoffset,c.kerneloffset],0.)
end
compare_stage("normals",pnl.calc_normals(official),pnl.calc_normals(adapted),1e-12)
compare_stage("controlpoints",pnl.calc_controlpoints(official,pnl.calc_normals(official)),
    pnl.calc_controlpoints(adapted,pnl.calc_normals(adapted)),1e-12)
for name in ("Da","Db","Ugradmu","U","Cp","F")
    compare_stage(name,fieldmatrix(official,name),fieldmatrix(adapted,name),1e-8)
end
# Re-evaluate the principal velocity independently of stored postprocessed U.
compare_stage("principal_velocity",pnl.calcfield_U(official,official;addfield=false),
    pnl.calcfield_U(adapted,adapted;addfield=false),1e-8)
adapter_qS=.5*config["density_kg_m3"]*config["speed_mps"]^2*config["sref_m2"]
compare_stage("normalization",[qS;direction;lift],[adapter_qS;direction;lift],1e-12)
compare_stage("coefficients",[official_cl,official_cd],[result["CL"],result["CD_inviscid"]],1e-10)
passed=all(row["passed"] for row in values(checks))
report=Dict("checks"=>checks,"passed"=>passed,"panels"=>official.ncells,
    "scope"=>"Native tutorial versus ordered CSV adapter with legacy_flowpanel pressure; excludes experimental parent-panel method and convergence.",
    "solver_note"=>"Native default LU versus adapter in-place LU; same mathematical system, different storage.",
    "adapter_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"solve_ordered.jl")))))
open(joinpath(output,"stage_identity.toml"),"w") do io; TOML.print(io,report); end
println("STAGED IDENTITY PASSED: ",passed)
@assert passed "Inspect stage_identity.toml for the first differing stage"
