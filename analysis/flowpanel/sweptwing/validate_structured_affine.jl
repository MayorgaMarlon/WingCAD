# Analytic scalar fields on the actual triangle surfaces, not aerodynamic tuning.
using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
include(joinpath(@__DIR__,"structured_replay_body.jl"))
include(joinpath(@__DIR__,"consistent_structured_gradient.jl"))
length(ARGS) in (2,3) || error("Usage: validate_structured_affine.jl REPLAY_DIRECTORY NEW_OUTPUT [quadratic]")
quadratic=length(ARGS)==3
quadratic && @assert ARGS[3]=="quadratic"
base=abspath(ARGS[1]);output=abspath(ARGS[2]);ispath(output) && error("Existing audit preserved");mkpath(output)
rows=Dict{String,Any}[]
for folder in filter(isdir,readdir(base;join=true))
    isfile(joinpath(folder,"case.toml")) || continue
    cfg=TOML.parsefile(joinpath(folder,"case.toml"))
    for (side,offset) in (("L",1e-14),("R",-1e-14))
        body=structured_replay_body(folder,side,cfg["contour_intervals"],cfg["span_intervals"],offset)
        normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
        areas=pnl.calc_areas(body)
        body.strength[:,1].=1.
        unit=pnl.calcfield_Ugradmu(body;addfield=false)
        corners=vec(sqrt.(sum(abs2,unit;dims=1))).>1e-7
        for axis in (quadratic ? (4,) : (1,2,3))
            gamma=axis==4 ? vec(sum(abs2,centers;dims=1))./(2*2.4892) : copy(centers[axis,:])
            body.strength[:,1].=gamma
            native=pnl.calcfield_Ugradmu(body;addfield=false)
            corrected=native-unit.*permutedims(gamma)
            tangent_corrected,diagnostics=tangent_consistent_gradient(body)
            # Surface derivative of the ambient coordinate, projected on each facet.
            direction=zeros(3,body.ncells)
            if axis==4;direction.=centers./2.4892;else;direction[axis,:].=1.;end
            exact=-.5*sign(offset).*(direction.-normals.*sum(direction.*normals;dims=1))
            for (method,gradient) in (("native",native),("constant_consistent",corrected),("tangent_consistent",tangent_corrected))
                error=vec(sqrt.(sum(abs2,gradient-exact;dims=1)))
                for (region,mask) in (("all",trues(body.ncells)),("changed_corners",corners),("other",.!corners))
                    @assert any(mask)
                    push!(rows,Dict("case"=>basename(folder),"side"=>side,"axis"=>axis,"method"=>method,"region"=>region,
                        "cells"=>sum(mask),"area_weighted_RMS"=>sqrt(sum(areas[mask].*error[mask].^2)/sum(areas[mask])),
                        "maximum_error"=>maximum(error[mask]),"constant_response_max"=>maximum(abs.(unit))))
                end
            end
        end
    end
    println(basename(folder)," analytic affine fields evaluated");flush(stdout)
end
open(joinpath(output,"affine.toml"),"w") do io
    TOML.print(io,Dict("cases"=>rows,"expected"=>"-.5 sign(CPoffset) times facet-tangential gradient; x,y,z or quadratic |r|^2/(2b)",
        "note"=>"Local derivative consistency, not physical open-sheet gauge invariance or an aerodynamic convergence claim."))
end
