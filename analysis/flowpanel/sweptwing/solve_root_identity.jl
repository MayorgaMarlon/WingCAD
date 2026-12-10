# Re-solve identical CAD triangles with split or welded root vertex identities.
include(joinpath(@__DIR__,"solve_ordered.jl"))
using SHA
length(ARGS)>=2 || error("Usage: solve_root_identity.jl NEW_OUTPUT PREPARED_CASE...")
output=abspath(ARGS[1]);ispath(output) && error("Existing output preserved");mkpath(output)
allrecords=Dict{String,Any}[]
for folder in abspath.(ARGS[2:end])
    cfg=TOML.parsefile(joinpath(folder,"case.toml"));name=basename(folder)
    speed=cfg["speed_mps"];rho=cfg["density_kg_m3"]
    direction=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])];lift=cross(direction,[0.,1.,0.])
    previous=nothing;results=Dict{String,Any}[]
    for variant in ("disconnected","welded")
        nodes=permutedims(readdlm(joinpath(folder,"nodes_$(variant).csv"),',',Float64))
        cells=readdlm(joinpath(folder,"cells_$(variant).csv"),',',Int)
        geometry=hcat([vec(nodes[:,c]) for c in eachrow(cells)]...)
        edges=Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
        for (i,c) in enumerate(eachrow(cells)),ia in 1:3
            ib=ia%3+1;a,b=c[ia],c[ib]
            if maximum(abs.(nodes[1,[a,b]].-abs.(nodes[2,[a,b]]).-.49784))<1e-9
                push!(get!(edges,minmax(a,b),NTuple{3,Int}[]),(i,ia,ib))
            end
        end
        shedding=zeros(Int,6,length(edges))
        for (j,pair) in enumerate(values(edges))
            @assert length(pair)==2
            upper,lower=sort(pair;by=p->sum(nodes[3,cells[p[1],:]]),rev=true)
            shedding[:,j].=(upper[1],upper[3],upper[2],lower[1],lower[3],lower[2])
        end
        mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(v)) for v in eachcol(nodes)],
            [Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
        body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;CPoffset=1e-14,check_mesh=false)
        normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
        @assert all(normals[3,:].*centers[3,:].>0)
        wake=repeat(direction,1,body.nsheddings)
        println("Solving ",name," ",variant," ",body.ncells," triangles");flush(stdout)
        pnl.solve(body,repeat(speed*direction,1,body.ncells),wake,wake;solver=solve_memory_bounded!)
        principal=copy(pnl.calcfield_U(body,body))
        residual=maximum(abs.(sum(principal.*normals;dims=1)));@assert residual<1e-8*speed
        least_squares_gradient!(body)
        gradient=reduce(hcat,pnl.get_field(body,"Ugradmu")["field_data"])
        pnl.addfields(body,"Ugradmu","U");cp=topology_pressure!(body,speed)
        pnl.calcfield_F(body,speed,rho;correct_kuttacondition=false)
        force=reduce(hcat,pnl.get_field(body,"F")["field_data"])
        qS=.5*rho*speed^2*2.4892*.49784
        row=Dict{String,Any}("case"=>name,"variant"=>variant,"triangles"=>body.ncells,
            "CL"=>dot(vec(sum(force;dims=2)),lift)/qS,"CD"=>dot(vec(sum(force;dims=2)),direction)/qS,
            "normal_residual_max_mps"=>residual)
        if previous!==nothing
            @assert maximum(abs.(geometry-previous.geometry))<1e-12
            @assert maximum(abs.(normals-previous.normals))<1e-10
            @assert Set(Tuple(e) for e in eachcol(shedding))==previous.wake_pairs
            row["gamma_max_difference"]=maximum(abs.(body.strength-previous.gamma))
            row["principal_max_difference_mps"]=maximum(abs.(principal-previous.principal))
            row["gradient_max_difference_mps"]=maximum(abs.(gradient-previous.gradient))
            row["Cp_max_difference"]=maximum(abs.(cp-previous.cp))
            row["linear_field_identity_passed"]=row["gamma_max_difference"]<1e-7 && row["principal_max_difference_mps"]<1e-7
            eta=2abs.(centers[2,:])/2.4892
            for (region,mask) in (("root",eta.<.1),("outside_root",eta.>=.1))
                df=vec(sum(force[:,mask]-previous.force[:,mask];dims=2))
                row[region*"_delta_CL"]=dot(df,lift)/qS;row[region*"_delta_CD"]=dot(df,direction)/qS
            end
        else
            previous=(;geometry=copy(geometry),normals=copy(normals),gamma=copy(body.strength),principal=copy(principal),gradient=copy(gradient),cp=copy(cp),force=copy(force),wake_pairs=Set(Tuple(e) for e in eachcol(shedding)))
        end
        dest=joinpath(output,name,variant);mkpath(dest)
        for (field,data) in (("gamma",body.strength),("principal",transpose(principal)),("gradient",transpose(gradient)),("Cp",cp),("force",transpose(force)))
            writedlm(joinpath(dest,field*".csv"),data,',')
        end
        push!(results,row);println(row);flush(stdout);GC.gc()
    end
    append!(allrecords,results)
    open(joinpath(output,"audit.toml"),"w") do io
        TOML.print(io,Dict("complete"=>length(allrecords)==2*(length(ARGS)-1),"cases"=>allrecords,
            "scope"=>"Same CAD triangles and winding, same triangular unknowns and collocation, same wake and LS gradient algorithm with paired TE pressure. Root node identities alone change, which changes reconstruction adjacency. Both halves always aerodynamically coupled. No grouped unknowns or symmetry reduction."))
    end
end
