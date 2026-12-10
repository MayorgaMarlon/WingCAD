# Frozen CAD mesh and solved strengths; isolate gradient, then TE pressure treatment.
include(joinpath(@__DIR__,"solve_ordered.jl"))
using SHA
length(ARGS)==2 || error("Usage: isolate_native_reconstruction.jl SOURCE NEW_OUTPUT")
source,output=abspath.(ARGS);ispath(output) && error("Existing output preserved");mkpath(output)
for file in ("case.toml","nodes_L.csv","nodes_R.csv");cp(joinpath(source,file),joinpath(output,file));end
body,baseline=run_ordered(output)
field(name)=reduce(hcat,pnl.get_field(body,name)["field_data"])
native_gradient=copy(field("Ugradmu"))
native_velocity=copy(field("U"));native_cp=vec(copy(field("Cp")));native_force=copy(field("F"))
principal=pnl.calcfield_U(body,body;addfield=false)
@assert maximum(abs.(native_velocity-principal-native_gradient))<1e-10
strengths=[copy(h.strength) for h in body.bodies]
normals=pnl.calc_normals(body)
areas=Float64[];pairs=Tuple{Int,Int}[];offset=0
for half in body.bodies
    for i in 1:half.ncells
        ids=pnl.gt.get_cell(half.grid,i)
        a,b,c=[pnl.gt.get_node(half.grid,j) for j in ids]
        push!(areas,norm(cross(b-a,c-a))/2)
    end
    for edge in eachcol(half.shedding);push!(pairs,(offset+edge[1],offset+edge[4]));end
    global offset+=half.ncells
    least_squares_gradient!(half)
end
ls_gradient=hcat([reduce(hcat,pnl.get_field(h,"Ugradmu")["field_data"]) for h in body.bodies]...)
@assert all(h.strength==g for (h,g) in zip(body.bodies,strengths))
cfg=TOML.parsefile(joinpath(source,"case.toml"));speed=cfg["speed_mps"]
direction=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])];lift=cross(direction,[0.,1.,0.])
q=.5*cfg["density_kg_m3"]*speed^2;qS=q*cfg["sref_m2"]
# Right native half has reversed winding and negative CPoffset.
outward=hcat([sign(h.CPoffset)*pnl.calc_normals(h) for h in body.bodies]...)
rows=Dict{String,Any}[]
function save_result(name,cp,force)
    push!(rows,Dict("case"=>name,"CL"=>dot(vec(sum(force;dims=2)),lift)/qS,
        "CD"=>dot(vec(sum(force;dims=2)),direction)/qS,"Cp_min"=>minimum(cp),"Cp_max"=>maximum(cp)))
    writedlm(joinpath(output,name*"_cp.csv"),cp,',')
    writedlm(joinpath(output,name*"_force.csv"),transpose(force),',')
end
save_result("native_saved",native_cp,native_force)
for (name,gradient) in (("native",native_gradient),("ls",ls_gradient))
    u=principal+gradient;raw=vec(1 .-sum(abs2,u;dims=1)/speed^2)
    paired=copy(raw)
    for (a,b) in pairs;paired[a]=paired[b]=(raw[a]+raw[b])/2;end
    for (suffix,cp) in (("raw",raw),("paired",paired))
        force=-q.*outward.*transpose(cp.*areas)
        save_result(name*"_"*suffix,cp,force)
    end
    writedlm(joinpath(output,name*"_velocity.csv"),transpose(u),',')
end
@assert abs(rows[1]["CL"]-baseline["CL"])<1e-10 && abs(rows[1]["CD"]-baseline["CD_inviscid"])<1e-10
open(joinpath(output,"reconstruction_control.toml"),"w") do io
    TOML.print(io,Dict("complete"=>true,"cases"=>rows,"panels"=>body.ncells,
        "gradient_max_difference_mps"=>maximum(abs.(ls_gradient-native_gradient)),
        "source_hashes"=>Dict(f=>bytes2hex(sha256(read(joinpath(source,f)))) for f in ("case.toml","nodes_L.csv","nodes_R.csv")),
        "scope"=>"Fixed CAD native split mesh, strengths, wake and principal field. Native/LS gradients compared with identical raw or paired pressure and area integration. Native saved includes its separate native pressure/force corrections. Does not isolate root connectivity or grouped unknowns."))
end
println(rows)
