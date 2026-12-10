# One equation per parent unknown; only the collocation positions change.
include(joinpath(@__DIR__,"solve_parent_panels.jl"))
length(ARGS)==2 || error("Usage: square_collocation_control.jl SOURCE NEW_OUTPUT")
source,output=abspath.(ARGS)
ispath(output) && error("Existing output preserved")
mkpath(output)
baseline=run_parent(source,joinpath(output,"baseline");return_diagnostics=true)
body=baseline.body; nq=length(baseline.gamma); n=body.ncells
cfg=TOML.parsefile(joinpath(source,"case.toml"));speed=cfg["speed_mps"]
direction=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])]
wake=repeat(direction,1,body.nsheddings)
tn=pnl.calc_normals(body);tc=pnl.calc_controlpoints(body,tn)
pn=baseline.normals;pc=baseline.centers
@assert maximum(abs.(tn[:,1:2:end]-tn[:,2:2:end]))<1e-8
ids=unique(round.(Int,range(1,n;length=min(512,n))))
rms(a)=sqrt(sum(abs2,a)/length(a))
function velocity_at(points)
    u=zeros(size(points));pnl.Uind!(body,points,u)
    return u
end
distances=(0.,.001,.01,.03,.1,.3)
fixed=[tc[:,ids]+d*.49784*tn[:,ids] for d in distances]
reference=[velocity_at(points) for points in fixed]
records=Dict{String,Any}[]
diagnostics=get(ENV,"WINGCAD_CONDITION_AUDIT","0")=="1"
# All five runs use full, square LU: no symmetry reduction or least squares.
for (name,fraction,which) in (("center",0.,1),("toward_first",.5,1),
                            ("first_triangle",1.,1),("toward_second",.5,2),
                            ("second_triangle",1.,2))
    points=pc+fraction*(tc[:,which:2:end]-pc)
    A=zeros(nq,nq)
    println("Assembling square control ",name,": ",nq," unknowns");flush(stdout)
    for first in 1:128:nq
        rows=first:min(first+127,nq)
        G=zeros(length(rows),n)
        pnl._G_U!(body,G,points[:,rows],pn[:,rows],wake,wake)
        A[rows,:].=G[:,1:2:end]+G[:,2:2:end]
    end
    rhs=-vec(transpose(speed*direction)*pn)
    extra=Dict{String,Any}()
    if diagnostics
        println("Measuring full matrix condition and backward error: ",name);flush(stdout)
        # Exact dense 1-norm condition, not inferred from residuals or pivots.
        extra["condition_1norm"]=cond(A,1)
        factors=lu(A)
        checkgamma=factors\rhs
        extra["relative_backward_error"]=norm(A*checkgamma-rhs,Inf)/
            (opnorm(A,Inf)*norm(checkgamma,Inf)+norm(rhs,Inf))
        # Deterministic tiny RHS perturbation: measures response, not a worst-case bound.
        perturb=1e-8*max(norm(rhs,Inf),1.) .* sin.(collect(1:nq))
        changed=factors\(rhs+perturb)
        extra["rhs_relative_perturbation"]=norm(perturb)/norm(rhs)
        extra["gamma_relative_change"]=norm(changed-checkgamma)/norm(checkgamma)
        extra["observed_amplification"]=extra["gamma_relative_change"]/extra["rhs_relative_perturbation"]
        factors=nothing;GC.gc()
    end
    gamma=zeros(nq);solve_memory_bounded!(gamma,A,rhs);A=nothing;GC.gc()
    body.strength[:,1].=repeat(gamma;inner=2)
    own=vec(sum((velocity_at(points).+speed*direction).*pn;dims=1))
    @assert maximum(abs.(own))<1e-8*speed "Direct full collocation residual failed"
    replay=maximum(abs.(gamma-baseline.gamma))
    if name=="center"; @assert replay<1e-8 "Full center solve differs from baseline";end
    triangle_residual=vec(sum((velocity_at(tc).+speed*direction).*tn;dims=1))
    center_residual=vec(sum((velocity_at(pc).+speed*direction).*pn;dims=1))
    if diagnostics
        # All triangle locations, not only the 512 visualization probes.
        writedlm(joinpath(output,name*"_triangle_residuals.csv"),
            hcat(collect(1:n),transpose(tc),triangle_residual),',')
        worst=sortperm(abs.(triangle_residual);rev=true)[1:min(20,n)]
        extra["worst_triangle_ids"]=worst
    end
    distance_rows=Dict{String,Any}[]
    for (j,d) in enumerate(distances)
        difference=velocity_at(fixed[j])-reference[j]
        push!(distance_rows,Dict("distance_over_chord"=>d,"rms_components_mps"=>rms(difference),
            "max_component_mps"=>maximum(abs.(difference))))
    end
    writedlm(joinpath(output,name*"_gamma.csv"),gamma,',')
    writedlm(joinpath(output,name*"_points.csv"),transpose(points),',')
    record=Dict("name"=>name,"own_residual_max_mps"=>maximum(abs.(own)),
        "triangle_residual_rms_mps"=>rms(triangle_residual),
        "triangle_residual_max_mps"=>maximum(abs.(triangle_residual)),
        "center_residual_rms_mps"=>rms(center_residual),
        "gamma_max_difference"=>replay,"distances"=>distance_rows)
    merge!(record,extra)
    push!(records,record)
    open(joinpath(output,"square_control.toml"),"w") do io
        TOML.print(io,Dict("complete"=>length(records)==5,"records"=>records,
            "unknowns"=>nq,"triangles"=>n,"source"=>source,
            "note"=>"Fixed geometry, grouped unknowns, normals, wake, kernel and full square LU. Only collocation positions change. No pressure reconstruction, no CL/CD, no convergence claim."))
    end
    println(record);flush(stdout)
end
