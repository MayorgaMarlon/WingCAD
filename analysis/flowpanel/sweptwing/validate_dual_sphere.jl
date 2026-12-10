# Same closed-parent equations as validate_parent_sphere.jl; externally prepared planar mesh.
include(joinpath(@__DIR__, "solve_parent_panels.jl"))
area_centers="--area-centers" in ARGS
filter!(a->a!="--area-centers",ARGS)
length(ARGS)>=2 || error("Usage: validate_dual_sphere.jl MESHES NEW_OUTPUT [LEVEL ...]")
base,root=abspath.(ARGS[1:2]);ispath(root) && error("Existing output preserved");mkpath(root)
for m in (length(ARGS)>2 ? parse.(Int,ARGS[3:end]) : [0,1,2])
    input=joinpath(base,"m$m")
    nodes=permutedims(readdlm(joinpath(input,"nodes_C.csv"),',',Float64))
    ct=readdlm(joinpath(input,"cells_C.csv"),',',Int)
    cells=[collect(c) for c in eachrow(ct)];vertices=collect(eachcol(nodes))
    nq=div(length(cells),2);n=0
    mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(v)) for v in vertices],[Meshes.connect(Tuple(c),Meshes.Triangle) for c in cells])
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),zeros(Int,6,0);CPoffset=1e-14,check_mesh=false)
    tn=pnl.calc_normals(body);normals=tn[:,1:2:end]
    @assert maximum(abs.(normals-tn[:,2:2:end]))<1e-10
    centers=hcat([sum(nodes[:,unique(vcat(cells[2i-1],cells[2i]))];dims=2)[:,1]/4 for i in 1:nq]...)
    @assert all(vec(sum(normals.*centers;dims=1)).>0)
    area=[norm(cross(nodes[:,c[2]]-nodes[:,c[1]],nodes[:,c[3]]-nodes[:,c[1]]))/2 for c in cells]
    qa=area[1:2:end]+area[2:2:end]
    if area_centers
        tc=hcat([sum(nodes[:,c];dims=2)[:,1]/3 for c in cells]...)
        centers=(tc[:,1:2:end].*transpose(area[1:2:end])+tc[:,2:2:end].*transpose(area[2:2:end]))./transpose(qa)
    end
    G=zeros(nq,2nq);pnl._G_U!(body,G,centers,normals,zeros(3,0),zeros(3,0))
    A=G[:,1:2:end]+G[:,2:2:end];G=nothing
    # A closed doublet layer has a constant-strength gauge: impose area mean zero.
    augmented=[A ones(nq);transpose(qa) 0.]
    solution=augmented\vcat(-vec(normals[1,:]),0.)
    gamma=solution[1:nq];body.strength[:,1].=repeat(gamma;inner=2)
    pnl._solvedflag(body,true)
    for f in ("Da","Db");pnl.add_field(body,f,"vector",Vector{Float64}[],"system");end
    principal=zeros(3,nq);pnl.Uind!(body,centers,principal);principal .+= [1.,0.,0.]
    residual=maximum(abs.(sum(principal.*normals;dims=1)))
    @assert residual<1e-7
    owners=Dict{Tuple{Int,Int},Vector{Int}}()
    for (i,c) in enumerate(cells),k in 1:3
        push!(get!(owners,minmax(c[k],c[k%3+1]),Int[]),cld(i,2))
    end
    @assert all(length(v)==2 for v in values(owners))
    adj=[Set{Int}() for _ in 1:nq]
    for (a,b) in values(owners);a==b && continue;push!(adj[a],b);push!(adj[b],a);end
    grad=zeros(3,nq)
    for i in 1:nq
        seen=Set([i]);front=Set([i])
        for ring in 1:2
            next=Set(j for k in front for j in adj[k] if !(j in seen) && dot(normals[:,j],normals[:,i])>.5)
            union!(seen,next);front=next
        end
        ids=sort!(collect(setdiff(seen,Set([i]))))
        tangent=nodes[:,cells[2i-1][2]]-nodes[:,cells[2i-1][1]];tangent/=norm(tangent)
        basis=hcat(tangent,cross(normals[:,i],tangent))
        delta=transpose(centers[:,ids].-centers[:,i]);design=delta*basis
        scale=sqrt.(sum(abs2,design;dims=1)/length(ids));weights=1 ./sqrt.(sum(abs2,delta;dims=2))
        slope=((design./scale).*weights)\((gamma[ids].-gamma[i]).*vec(weights))
        grad[:,i]=-.5*basis*(slope./vec(scale))
    end
    velocity=principal+grad;cp=vec(1 .-sum(abs2,velocity;dims=1))
    cf=-vec(sum(normals.*transpose(cp.*qa);dims=2))/pi
    source=joinpath(root,"m$m","mesh");out=joinpath(root,"m$m","solved");mkpath(source);mkpath(out)
    cfg=Dict("validation_surface"=>"sphere","contour_intervals"=>n,"speed_mps"=>1.,"aoa_deg"=>0.,"sref_m2"=>Float64(pi),"collocation_rule"=>(area_centers ? "area_centroid" : "vertex_average"))
    open(joinpath(source,"case.toml"),"w") do io;TOML.print(io,cfg);end
    writedlm(joinpath(source,"nodes_C.csv"),transpose(nodes),',');writedlm(joinpath(source,"cells_C.csv"),ct,',')
    for (name,data) in (("centers",transpose(centers)),("gamma",gamma),("velocity",transpose(velocity)),("principal_direct",transpose(principal)),("cp_raw",cp),("normals",transpose(normals)))
        writedlm(joinpath(out,name*".csv"),data,',')
    end
    open(joinpath(out,"audit.toml"),"w") do io
        TOML.print(io,Dict("complete"=>true,"source"=>source,"CL"=>cf[3],"CD"=>cf[1],"normal_residual"=>residual,
        "gauge_multiplier"=>solution[end],"source_hashes"=>Dict(f=>bytes2hex(sha256(read(joinpath(source,f)))) for f in ("case.toml","nodes_C.csv","cells_C.csv"))))
    end
    println("Sphere m=",m," parents=",nq," residual=",residual);flush(stdout);GC.gc()
end
