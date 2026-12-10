# Identity control: official nodes through the existing ordered adapter.
# This is NOT an independent WingCAD geometry or a convergence study.
include(joinpath(@__DIR__, "solve_ordered.jl"))
using SHA
length(ARGS)==1 || error("Usage: verify_official_adapter.jl NEW_OUTPUT_DIRECTORY")
output=abspath(ARGS[1])
ispath(output) && error("Existing output preserved: $output")
mkpath(output)
source=joinpath(pnl.examples_path,"sweptwing.jl")
code=first(split(read(source,String),"# ----------------- VISUALIZATION"))
code=replace(code,"import PythonPlot as plt"=>"")
function headless(expr)
    if expr isa Expr && expr.head==:call && expr.args[1]==:(pnl.simplewing)
        parameters=only(a for a in expr.args if a isa Expr && a.head==:parameters)
        push!(parameters.args,Expr(:kw,:verify_spline,false),Expr(:kw,:verify_rflspline,false))
    end
    return expr isa Expr ? Expr(expr.head,map(headless,expr.args)...) : expr
end
Base.include_string(headless,Main,code,source)
official=body
direction=Vinf/magVinf; lift=cross(direction,[0.,1.,0.])
forces=pnl.calcfield_LDS(official,lift,direction)
qS=.5*rho*magVinf^2*b^2/ar
official_cl=dot(forces[:,1],lift)/qS
official_cd=dot(forces[:,2],direction)/qS
nc=2*3*n_rfl
for (side,half) in zip(("L","R"),(wing_left,wing_right))
    nodes=hcat([pnl.gt.get_node(half.grid,i) for i in 1:half.grid.nnodes]...)
    writedlm(joinpath(output,"nodes_$(side).csv"),permutedims(nodes),',')
end
config=Dict("contour_intervals"=>nc,"span_intervals"=>n_span,
    "panels"=>official.ncells,"connected_root"=>false,"closed_tips"=>false,
    "pressure_reconstruction"=>"legacy_flowpanel","speed_mps"=>magVinf,
    "aoa_deg"=>AOA,"density_kg_m3"=>rho,"sref_m2"=>b^2/ar,
    "reference_nodes_used"=>true,"identity_control_only"=>true)
open(joinpath(output,"case.toml"),"w") do io; TOML.print(io,config); end
adapted,result=run_ordered(output)
errors=Dict{String,Any}()
for field in ("U","Ugradmu","Cp","F")
    a=pnl.get_field(official,field)["field_data"]
    c=pnl.get_field(adapted,field)["field_data"]
    errors[field*"_maximum_absolute_difference"]=maximum(norm.(a.-c))
end
errors["normal_maximum_absolute_difference"]=maximum(abs.(pnl.calc_normals(official)-pnl.calc_normals(adapted)))
errors["CL_absolute_difference"]=abs(official_cl-result["CL"])
errors["CD_absolute_difference"]=abs(official_cd-result["CD_inviscid"])
errors["official_CL"]=official_cl; errors["official_CD"]=official_cd
errors["adapter_CL"]=result["CL"]; errors["adapter_CD"]=result["CD_inviscid"]
errors["official_source_sha256"]=bytes2hex(sha256(read(source)))
errors["passed"]=errors["Cp_maximum_absolute_difference"]<1e-8 &&
    errors["F_maximum_absolute_difference"]<1e-8 &&
    errors["normal_maximum_absolute_difference"]<1e-12 &&
    errors["CL_absolute_difference"]<1e-10 && errors["CD_absolute_difference"]<1e-10
open(joinpath(output,"identity.toml"),"w") do io; TOML.print(io,errors); end
println(errors)
@assert errors["passed"] "Official mesh adapter identity failed; inspect saved differences"
