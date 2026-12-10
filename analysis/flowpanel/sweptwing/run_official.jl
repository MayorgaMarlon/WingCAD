# Execute the installed official tutorial; disable only automatic ParaView launch.
ENV["MPLBACKEND"] = "Agg"
import FLOWPanel as pnl
using TOML, SHA

length(ARGS) == 1 || error("Usage: run_official.jl NEW_OUTPUT_DIRECTORY")
output = abspath(ARGS[1])
ispath(output) && error("Existing output preserved: $output")
mkpath(output)
# The tutorial imports plotting/data packages directly, while the application
# project lists them only transitively. Expose the already pinned dependencies
# in an isolated environment; do not resolve or upgrade the solver environment.
project = Base.active_project()
manifest_path = joinpath(dirname(project), "Manifest.toml")
manifest = TOML.parsefile(manifest_path)
environment = joinpath(output, "tutorial_environment")
mkpath(environment)
deps = copy(TOML.parsefile(project)["deps"])
for package in ("PythonPlot", "CSV", "DataFrames", "OrderedCollections")
    deps[package] = only(manifest["deps"][package])["uuid"]
end
open(joinpath(environment, "Project.toml"), "w") do io
    TOML.print(io, Dict("deps"=>deps))
end
cp(manifest_path, joinpath(environment, "Manifest.toml"))
pushfirst!(LOAD_PATH, environment)
source = joinpath(pnl.examples_path, "sweptwing.jl")
function without_paraview(expr)
    if expr isa Expr && expr.head == :(=) && expr.args[1] == :paraview
        return :(paraview = false)
    end
    if expr isa Expr && expr.head == :call && expr.args[1] == :(pnl.simplewing)
        # GeometricTools' optional spline-preview plot has an incompatible
        # PythonPlot axis index. Skip previews; loft interpolation is unchanged.
        parameters = only(a for a in expr.args if a isa Expr && a.head == :parameters)
        push!(parameters.args, Expr(:kw, :verify_spline, false), Expr(:kw, :verify_rflspline, false))
    end
    if expr isa Expr
        expr = Expr(expr.head, map(without_paraview, expr.args)...)
    end
    return expr
end
cd(output) do
    Base.include(without_paraview, Main, source)
end
for (figure, name) in ((fig1,"chordpressure"), (fig2,"deltapressure"), (fig3,"loading"))
    figure.savefig(joinpath(output, name*".png"); dpi=200, facecolor="white")
end
pnl.save(body, "wing"; path=output)
metadata = Dict("CL"=>CL, "CD_inviscid"=>CD, "CL_experimental"=>CLexp,
    "CD_experimental"=>CDexp, "panels"=>body.ncells, "speed_mps"=>magVinf,
    "aoa_deg"=>AOA, "density_kg_m3"=>rho, "span_m"=>b, "aspect_ratio"=>ar,
    "flowpanel_version"=>string(pkgversion(pnl)), "official_source"=>source,
    "official_source_sha256"=>bytes2hex(sha256(read(source))),
    "execution_override"=>"paraview=false; spline diagnostic previews disabled for PythonPlot compatibility; no geometry, mesh or numerical changes")
open(joinpath(output,"coefficients.toml"),"w") do io
    TOML.print(io, metadata)
end
println("Official tutorial results saved to ", output)
