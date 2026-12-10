# Installed Weber tutorial with explicit chord/span refinement and in-place LU.
# No plotting or GUI. Physical conditions and native postprocessing preserved.
ENV["MPLBACKEND"]="Agg"
import FLOWPanel as pnl
using TOML, SHA, LinearAlgebra
length(ARGS)==3 || error("Usage: run_reference_refinement.jl NEW_OUTPUT N_RFL N_SPAN")
nr=parse(Int,ARGS[2]);ns=parse(Int,ARGS[3]);
@assert nr>=2 && ns>=2
include(joinpath(@__DIR__,"solve_ordered.jl"))
output=abspath(ARGS[1]);ispath(output) && error("Existing results preserved")
mkpath(output)
source=joinpath(pnl.examples_path,"sweptwing.jl")
code=replace(first(split(read(source,String),"# ----------------- VISUALIZATION")),"import PythonPlot as plt"=>"")
code=replace(code, r"n_rfl\s*= 8"=>"n_rfl = $nr", r"n_span\s*= 15"=>"n_span = $ns", "pnl.solve(body, Uinfs, Das, Dbs)"=>"pnl.solve(body, Uinfs, Das, Dbs; solver=solve_memory_bounded!)")
function disable_previews(expr)
    if expr isa Expr && expr.head==:call && expr.args[1]==:(pnl.simplewing)
        parameters=only(a for a in expr.args if a isa Expr && a.head==:parameters)
        push!(parameters.args,Expr(:kw,:verify_spline,false),Expr(:kw,:verify_rflspline,false))
    end
    return expr isa Expr ? Expr(expr.head,map(disable_previews,expr.args)...) : expr
end
Base.include_string(disable_previews,Main,code,source)
direction=Vinf/magVinf;lift=cross(direction,[0.,1.,0.])
forces=pnl.calcfield_LDS(body,lift,direction);qS=.5*rho*magVinf^2*b^2/ar
pnl.save(body,"wing";path=output)
cfg=Dict("CL"=>dot(forces[:,1],lift)/qS,"CD_inviscid"=>dot(forces[:,2],direction)/qS,
    "panels"=>body.ncells,"speed_mps"=>magVinf,"aoa_deg"=>AOA,"density_kg_m3"=>rho,
    "bref_m"=>b,"sref_m2"=>b^2/ar,"span_intervals"=>n_span,"contour_intervals"=>6*n_rfl,
    "flowpanel_version"=>string(pkgversion(pnl)),"official_source_sha256"=>bytes2hex(sha256(read(source))),
    "execution_route"=>"FLOWPanel original tutorial","pressure_reconstruction"=>"Native FLOWPanel tutorial",
    "execution_override"=>"Resolution overridden; in-place LU; previews and visualization omitted")
open(joinpath(output,"coefficients.toml"),"w") do io;TOML.print(io,cfg);end
println("REFERENCE SOLVE COMPLETE ",output);flush(stdout)
