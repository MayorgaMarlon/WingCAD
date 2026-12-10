# Replay saved solutions; no new solves, no pressure reconstruction or smoothing.
include(joinpath(@__DIR__,"solve_ordered.jl"))
using SHA, Random
length(ARGS)>=2 || error("Usage: check_parent_boundary_refinement.jl NEW_OUTPUT SAVED_RUN...")
output=abspath(ARGS[1]);ispath(output) && error("Existing output preserved");mkpath(output)
records=Dict{String,Any}[]
for folder in abspath.(ARGS[2:end])
    audit=TOML.parsefile(joinpath(folder,"audit.toml"));@assert audit["complete"]
    source=audit["source"];cfg=TOML.parsefile(joinpath(source,"case.toml"))
    for (file,hash) in get(audit,"source_hashes",Dict())
        @assert bytes2hex(sha256(read(joinpath(source,file))))==hash "Source changed"
    end
    nodes=permutedims(readdlm(joinpath(source,"nodes_C.csv"),',',Float64))
    cells=readdlm(joinpath(source,"cells_C.csv"),',',Int);n=size(cells,1);nq=n÷2
    grid=pnl.gt.GridTriangleSurface(Meshes.SimpleMesh([Meshes.Point(Tuple(v)) for v in eachcol(nodes)],
        [Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)]))
    nc=cfg["contour_intervals"]
    pairs=Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
    for i in 1:n,k in 1:3
        a,b=cells[i,k],cells[i,k%3+1]
        if (a-1)%nc==0 && (b-1)%nc==0
            push!(get!(pairs,minmax(a,b),NTuple{3,Int}[]),(i,k,k%3+1))
        end
    end
    shedding=zeros(Int,6,length(pairs))
    for (j,key) in enumerate(sort!(collect(keys(pairs))))
        @assert length(pairs[key])==2
        upper,lower=sort(pairs[key];by=p->sum(nodes[3,cells[p[1],:]]),rev=true)
        shedding[:,j].=(upper[1],upper[3],upper[2],lower[1],lower[3],lower[2])
    end
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(grid,shedding;CPoffset=1e-14,check_mesh=false)
    gamma=vec(readdlm(joinpath(folder,"gamma.csv"),',',Float64));@assert length(gamma)==nq
    body.strength[:,1].=repeat(gamma;inner=2);pnl._solvedflag(body,true)
    direction=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])];speed=cfg["speed_mps"]
    @assert speed==30. && cfg["aoa_deg"]==4.2
    wake=repeat(direction,1,body.nsheddings)
    for f in ("Da","Db");pnl.add_field(body,f,"vector",collect(eachcol(wake)),"system");end
    tn=pnl.calc_normals(body);tc=pnl.calc_controlpoints(body,tn)
    centers=permutedims(readdlm(joinpath(folder,"centers.csv"),',',Float64))
    # Uniform random parent sample, reproducible, independent of pressure/residual.
    selected=sort!(randperm(MersenneTwister(20261028),nq)[1:min(1024,nq)])
    tids=sort!(vcat(2selected.-1,2selected))
    computed=hcat([vec(sum(nodes[:,unique(vcat(cells[2q-1,:],cells[2q,:]))];dims=2))/4 for q in selected]...)
    @assert maximum(abs.(computed-centers[:,selected]))<1e-12
    println("Checking ",basename(folder),": ",n," triangles, ",length(tids)," independent targets");flush(stdout)
    u=zeros(3,length(selected));pnl.Uind!(body,centers[:,selected],u)
    own=vec(sum((u.+speed*direction).*tn[:,2selected.-1];dims=1))
    @assert maximum(abs.(own))<1e-8*speed "Saved field replay failed"
    replay_difference=0.
    reconstruction_root=get(ENV,"WINGCAD_RECONSTRUCTION_REPLAY", "")
    if !isempty(reconstruction_root)
        recovered=permutedims(readdlm(joinpath(reconstruction_root,basename(folder),"principal.csv"),',',Float64))
        replay_difference=maximum(abs.(recovered[:,selected]-(u.+speed*direction)))
        @assert replay_difference<1e-8 "Recovered principal field does not match independent kernel evaluation"
    end
    independent=zeros(3,length(tids));pnl.Uind!(body,tc[:,tids],independent)
    residual=vec(sum((independent.+speed*direction).*tn[:,tids];dims=1))
    areas=[norm(cross(nodes[:,cells[i,2]]-nodes[:,cells[i,1]],nodes[:,cells[i,3]]-nodes[:,cells[i,1]]))/2 for i in tids]
    xc=(tc[1,tids]-abs.(tc[2,tids]))/.49784;eta=abs.(2tc[2,tids]/2.4892)
    regions=Dict("all"=>trues(length(tids)),"leading_edge"=>xc.<.05,"trailing_edge"=>xc.>.95,
        "root"=>eta.<.1,"tip"=>eta.>.9,"interior"=>(xc.>=.05).&(xc.<=.95).&(eta.>=.1).&(eta.<=.9))
    stats=Dict{String,Any}()
    fixed_folder=get(ENV,"WINGCAD_FIXED_RAYS", "")
    if !isempty(fixed_folder)
        for i in 0:5
            file=joinpath(fixed_folder,"targets_$(i).csv")
            points=permutedims(readdlm(file,',',Float64))
            induced=zeros(size(points));pnl.Uind!(body,points,induced)
            writedlm(joinpath(output,basename(folder)*"_fixed_$(i).csv"),transpose(induced),',')
            # Save the actual coordinates used, identical for every mesh.
            targetcopy=joinpath(output,"targets_$(i).csv")
            if !isfile(targetcopy);cp(file,targetcopy);end
            @assert read(file)==read(targetcopy)
        end
    end
    for (region,mask) in regions
        @assert any(mask)
        stats[region]=Dict("count"=>sum(mask),"rms_mps"=>sqrt(sum(abs2,residual[mask])/sum(mask)),
            "area_weighted_rms_mps"=>sqrt(sum(areas[mask].*residual[mask].^2)/sum(areas[mask])),
            "max_mps"=>maximum(abs.(residual[mask])))
    end
    writedlm(joinpath(output,basename(folder)*"_samples.csv"),hcat(tids,transpose(tc[:,tids]),xc,eta,areas,residual),',')
    push!(records,Dict("case"=>basename(folder),"triangles"=>n,"regions"=>stats,
        "replay_residual_max_mps"=>maximum(abs.(own)),"CL"=>audit["CL"],"CD"=>audit["CD"],
        "principal_reconstruction_checked"=>!isempty(reconstruction_root),
        "principal_reconstruction_sample_max_difference_mps"=>replay_difference,
        "gamma_sha256"=>bytes2hex(sha256(read(joinpath(folder,"gamma.csv"))))))
    open(joinpath(output,"boundary_refinement.toml"),"w") do io
        TOML.print(io,Dict("complete"=>length(records)==length(ARGS)-1,"records"=>records,
            "note"=>"Uniform random sample of 1024 parents per mesh; both triangle centers tested. Targets follow each mesh, not fixed physical positions. Area-weighted estimates and sampled maxima, not full-surface maxima. Same saved center-collocation method; no new CL/CD."))
    end
    println(stats["all"]);flush(stdout);GC.gc()
end
