# Same solved Gamma, mesh, principal velocity and official Cp/F corrections.
using LinearAlgebra, DelimitedFiles, TOML
import FLOWPanel as pnl
include(joinpath(@__DIR__,"structured_replay_body.jl"))
include(joinpath(@__DIR__,"consistent_structured_gradient.jl"))
length(ARGS)>=1 || error("Usage: replay_structured_gradient.jl INPUT_DIRECTORY [VARIANT ...]")
base=abspath(ARGS[1])
variants=length(ARGS)>1 ? ARGS[2:end] : ["native_replay","no_forced_cellTE","sharpTE","cell_only"]
@assert all(v in ("native_replay","no_forced_cellTE","sharpTE","cell_only","constant_consistent","tangent_consistent") for v in variants)
for folder in filter(isdir,readdir(base;join=true))
    isfile(joinpath(folder,"case.toml")) || continue
    cfg=TOML.parsefile(joinpath(folder,"case.toml"))
    nc=cfg["contour_intervals"]; ns=cfg["span_intervals"]
    speed=cfg["speed_mps"];rho=cfg["density_kg_m3"]
    alpha=deg2rad(cfg["aoa_deg"]);direction=[cos(alpha),0.,sin(alpha)];lift=cross(direction,[0.,1.,0.])
    for variant in variants
        output=joinpath(folder,variant);ispath(output) && error("Existing output preserved: $output");mkpath(output)
        totalforce=zeros(3); cpmin=Inf; cpmax=-Inf; discrepancy=0.; constant_response=0.; gauge_error=0.
        fallback_cells=0
        for (side,offset) in (("L",1e-14),("R",-1e-14))
            body=structured_replay_body(folder,side,nc,ns,offset)
            native=pnl.calcfield_Ugradmu(body;addfield=false)
            expected=permutedims(readdlm(joinpath(folder,"gradient_$(side).csv"),',',Float64))
            discrepancy=max(discrepancy,maximum(abs.(native-expected)))
            @assert discrepancy<1e-7 "Native replay fails; do not interpret variants"
            grad=variant=="native_replay" ? native : variant=="no_forced_cellTE" ?
                 pnl.calcfield_Ugradmu(body;force_cellTE=false,addfield=false) : variant=="sharpTE" ?
                 pnl.calcfield_Ugradmu(body;sharpTE=true,addfield=false) : pnl.calcfield_Ugradmu_cell(body;addfield=false)
            if variant=="constant_consistent"
                gamma=copy(body.strength[:,1])
                body.strength[:,1].=1.
                unit=pnl.calcfield_Ugradmu(body;addfield=false)
                constant_response=max(constant_response,maximum(abs.(unit)))
                grad=native-unit.*permutedims(gamma)
                body.strength[:,1].=gamma.+1.
                shifted=pnl.calcfield_Ugradmu(body;addfield=false)-unit.*permutedims(gamma.+1.)
                gauge_error=max(gauge_error,maximum(abs.(shifted-grad)))
                @assert gauge_error<1e-7
                body.strength[:,1].=gamma
            end
            if variant=="tangent_consistent"
                grad,diagnostics=tangent_consistent_gradient(body)
                fallback_cells+=diagnostics["fallback_cells"]
            end
            principal=permutedims(readdlm(joinpath(folder,"principal_$(side).csv"),',',Float64))
            pnl.add_field(body,"U","vector",eachcol(principal+grad),"cell")
            pnl.add_field(body,"Ugradmu","vector",eachcol(grad),"cell")
            cp=pnl.calcfield_Cp(body,speed)
            forces=pnl.calcfield_F(body,speed,rho)
            totalforce.+=vec(sum(forces;dims=2));cpmin=min(cpmin,minimum(cp));cpmax=max(cpmax,maximum(cp))
            pnl.save(body,"wing_$(side)";path=output,out_wake=false)
        end
        result=merge(cfg,Dict("variant"=>variant,"CL"=>dot(totalforce,lift)/(.5*rho*speed^2*2.4892*.49784),
            "CD_inviscid"=>dot(totalforce,direction)/(.5*rho*speed^2*2.4892*.49784),"Cp_min"=>cpmin,"Cp_max"=>cpmax,
            "native_gradient_replay_error_mps"=>discrepancy,"fixed_solved_potential"=>true,
            "constant_potential_response_max"=>constant_response,"corrected_gauge_shift_error"=>gauge_error,
            "tangent_fallback_cells"=>fallback_cells))
        open(joinpath(output,"coefficients.toml"),"w") do io;TOML.print(io,result);end
        println(basename(folder)," ",variant," CL=",result["CL"]," CD=",result["CD_inviscid"]," Cpmin=",cpmin);flush(stdout)
    end
end
