# Refine the official geometry with its unchanged distribution and pressure method.
include(joinpath(@__DIR__,"solve_ordered.jl"))
using SHA
length(ARGS)==1 || error("Usage: refine_official.jl NEW_DIRECTORY")
output=abspath(ARGS[1]); ispath(output) && error("Existing study preserved")
mkpath(output)
source=joinpath(pnl.examples_path,"sweptwing.jl")
code=replace(first(split(read(source,String),"# ----------------- VISUALIZATION")),"import PythonPlot as plt"=>"")
for (level, nr, ns) in (("coarse",8,15),("medium",12,24),("fine",18,36))
    function headless_resolution(expr)
        if expr isa Expr && expr.head==:(=)
            expr.args[1]==:n_rfl && return :(n_rfl=$nr)
            expr.args[1]==:n_span && return :(n_span=$ns)
        end
        if expr isa Expr && expr.head==:call && expr.args[1]==:(pnl.simplewing)
            parameters=only(a for a in expr.args if a isa Expr && a.head==:parameters)
            push!(parameters.args,Expr(:kw,:verify_spline,false),Expr(:kw,:verify_rflspline,false))
        elseif expr isa Expr && expr.head==:call && expr.args[1]==:(pnl.solve)
            insert!(expr.args,2,Expr(:parameters,Expr(:kw,:solver,:solve_memory_bounded!)))
        end
        return expr isa Expr ? Expr(expr.head,map(headless_resolution,expr.args)...) : expr
    end
    Base.include_string(headless_resolution,Main,code,source)
    direction=Vinf/magVinf; lift=cross(direction,[0.,1.,0.])
    forces=pnl.calcfield_LDS(body,lift,direction); qS=.5*rho*magVinf^2*b^2/ar
    folder=joinpath(output,level); mkpath(folder); pnl.save(body,"wing";path=folder)
    cp=pnl.get_field(body,"Cp")["field_data"]
    cfg=Dict("CL"=>dot(forces[:,1],lift)/qS,"CD_inviscid"=>dot(forces[:,2],direction)/qS,
        "Cp_min"=>minimum(cp),"Cp_max"=>maximum(cp),"panels"=>body.ncells,
        "contour_intervals"=>6*nr,"span_intervals"=>ns,"speed_mps"=>magVinf,
        "aoa_deg"=>AOA,"density_kg_m3"=>rho,"source_sha256"=>bytes2hex(sha256(read(source))),
        "flowpanel_version"=>string(pkgversion(pnl)),"pressure_reconstruction"=>"legacy_flowpanel",
        "reference_nodes_used"=>true,"note"=>"Official geometry and pressure; only resolution changes. In-place LU validated by identity control.")
    open(joinpath(folder,"coefficients.toml"),"w") do io; TOML.print(io,cfg); end
    println(level," CL=",cfg["CL"]," CD=",cfg["CD_inviscid"]); flush(stdout)
    GC.gc()
end
