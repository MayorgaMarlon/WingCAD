# Exact same structured triangles; staged changes are diagnostics, not independent solutions.
include(joinpath(@__DIR__,"solve_parent_panels.jl"))
length(ARGS)>=2 || error("Usage: compare_native_parent_stages.jl SOURCE NEW_OUTPUT [LEVEL ...]")
base,out=abspath.(ARGS[1:2]);ispath(out) && error("Preserve existing results");mkpath(out)
for level in (length(ARGS)>2 ? ARGS[3:end] : ["coarse","medium"])
    original=joinpath(base,level);root=joinpath(out,level);mkpath(root)
    source=joinpath(root,"native");mkpath(source)
    cfg=TOML.parsefile(joinpath(original,"case.toml"))
    @assert cfg["connected_root"] && !cfg["closed_tips"]
    cfg["pressure_reconstruction"]="legacy_flowpanel";cfg["triangulation"]="structured"
    open(joinpath(source,"case.toml"),"w") do io;TOML.print(io,cfg);end
    cp(joinpath(original,"nodes_C.csv"),joinpath(source,"nodes_C.csv"))
    native,coeff=run_ordered(source);t=only(native.bodies)
    cells=transpose(hcat([collect(pnl.gt.get_cell(t.grid,i)) for i in 1:t.ncells]...))
    writedlm(joinpath(source,"cells_C.csv"),cells,',')
    parent=run_parent(source,joinpath(root,"parent");return_diagnostics=true);p=parent.body
    @assert all(pnl.gt.get_node(t.grid,i)==pnl.gt.get_node(p.grid,i) for i in 1:t.nnodes)
    @assert all(collect(pnl.gt.get_cell(p.grid,i))==cells[i,:] for i in 1:t.ncells)
    normal=pnl.calc_normals(t);@assert normal==pnl.calc_normals(p)
    @assert Set(Tuple(c) for c in eachcol(t.shedding))==Set(Tuple(c) for c in eachcol(p.shedding))
    speed=cfg["speed_mps"];rho=cfg["density_kg_m3"];q=0.5*rho*speed^2
    direction=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])];lift=cross(direction,[0.,1.,0.])
    for b in (t,p),name in ("Da","Db")
        @assert all(norm(d-direction)<1e-12 for d in pnl.get_field(b,name)["field_data"])
    end
    field(name)=copy(reduce(hcat,pnl.get_field(t,name)["field_data"]))
    nativegrad=field("Ugradmu");nativecp=vec(field("Cp"));nativeforce=field("F")
    nativegamma=copy(t.strength[:,1]);targets=pnl.calc_controlpoints(t,normal)
    areas=pnl.calc_areas(t);rows=Dict{String,Any}[]
    function evaluate(body,points)
        u=zeros(size(points));pnl.Uind!(body,points,u);return u.+speed*direction
    end
    tri_principal=evaluate(t,targets);parent_at_tri=evaluate(p,targets)
    @assert maximum(abs.(tri_principal+nativegrad-field("U")))<1e-7 "Direct native velocity replay must match saved field"
    tri_at_parent=evaluate(t,parent.centers)
    for (name,data) in (("native_gamma",nativegamma),("parent_gamma_expanded",p.strength[:,1]),
                        ("native_principal_at_parent",transpose(tri_at_parent)),("parent_principal_at_parent",transpose(parent.principal)),
                        ("native_principal_at_tri",transpose(tri_principal)),("parent_principal_at_tri",transpose(parent_at_tri)),
                        ("principal_direct",transpose(parent.principal)),("gradient_direct",transpose(parent.grad)))
        dest=name in ("principal_direct","gradient_direct") ? joinpath(root,"parent",name*".csv") : joinpath(root,name*".csv")
        writedlm(dest,data,',')
    end
    function stage(label,principal,gradient; native_pressure=false)
        velocity=principal+gradient;raw=vec(1 .-sum(abs2,velocity;dims=1)/speed^2);pressure=copy(raw)
        if native_pressure
            pressure.=nativecp;force=nativeforce
        else
            for e in eachcol(t.shedding);a,b=e[1],e[4];pressure[a]=pressure[b]=(raw[a]+raw[b])/2;end
            force=-q.*normal.*permutedims(pressure.*areas)
        end
        residual=vec(sum(principal.*normal;dims=1))
        r=Dict("stage"=>label,"CL"=>dot(vec(sum(force;dims=2)),lift)/(q*cfg["sref_m2"]),
            "CD"=>dot(vec(sum(force;dims=2)),direction)/(q*cfg["sref_m2"]),
            "normal_rms"=>sqrt(sum(abs2,residual)/length(residual)),"Cp_min"=>minimum(pressure),"Cp_max"=>maximum(pressure))
        push!(rows,r);folder=joinpath(root,label);mkpath(folder)
        for (name,data) in (("principal",transpose(principal)),("gradient",transpose(gradient)),("cp",pressure),("cp_raw",raw),("force",transpose(force)))
            writedlm(joinpath(folder,name*".csv"),data,',')
        end
        println(level," ",r);flush(stdout)
        return r
    end
    a=stage("A_native",tri_principal,nativegrad;native_pressure=true)
    @assert abs(a["CL"]-coeff["CL"])<1e-10 && abs(a["CD"]-coeff["CD_inviscid"])<1e-10
    stage("B_common_TE_force",tri_principal,nativegrad)
    least_squares_gradient!(t);tri_ls=field("Ugradmu")
    stage("C_triangle_LS",tri_principal,tri_ls)
    t.strength[:,1].=p.strength[:,1];least_squares_gradient!(t);parent_tri_ls=field("Ugradmu")
    stage("D_parent_strength_triangle_targets",parent_at_tri,parent_tri_ls)
    # Deliberate diagnostic hybrid to isolate evaluation location with fixed gradient.
    stage("E_parent_targets_triangle_gradient",repeat(parent.principal;inner=(1,2)),parent_tri_ls)
    # Parent Cp correction applies to both constituent triangles of each paired parent.
    grad=repeat(parent.grad;inner=(1,2));u=repeat(parent.principal;inner=(1,2))
    stage("F_parent_gradient_common_TE",u,grad)
    pressure=repeat(parent.cp;inner=2);force=-q.*normal.*permutedims(pressure.*areas)
    folder=joinpath(root,"G_parent_linear");mkpath(folder)
    for (name,data) in (("principal",transpose(u)),("gradient",transpose(grad)),("cp",pressure),("force",transpose(force)))
        writedlm(joinpath(folder,name*".csv"),data,',')
    end
    push!(rows,Dict("stage"=>"G_parent_linear","CL"=>dot(vec(sum(force;dims=2)),lift)/(q*cfg["sref_m2"]),
        "CD"=>dot(vec(sum(force;dims=2)),direction)/(q*cfg["sref_m2"]),"normal_rms"=>sqrt(sum(abs2,sum(u.*normal;dims=1))/t.ncells),"Cp_min"=>minimum(pressure),"Cp_max"=>maximum(pressure)))
    open(joinpath(root,"stages.toml"),"w") do io
        TOML.print(io,Dict("complete"=>true,"same_nodes_cells_normals_oriented_wake"=>true,"stages"=>rows,
            "triangles"=>t.ncells,"source"=>source,"conditions"=>cfg,
            "source_hashes"=>Dict(f=>bytes2hex(sha256(read(joinpath(source,f)))) for f in ("case.toml","nodes_C.csv","cells_C.csv")),
            "scope"=>"Ordered diagnostic decomposition. E is deliberately mixed sampling, not a valid alternative solver. F changes gradient; G changes parent TE averaging. Not a convergence test."))
    end
    GC.gc()
end
