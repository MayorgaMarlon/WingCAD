include(joinpath(@__DIR__,"solve_parent_panels.jl"))
length(ARGS) in (2,3) || error("Usage: evaluate_sphere_exact_strength.jl SOURCE NEW_OUTPUT [--offsets]")
offsets=length(ARGS)==3
offsets && @assert ARGS[3]=="--offsets"
base,out=abspath.(ARGS[1:2]);ispath(out) && error("Existing output preserved");mkpath(out)
for m in (8,16,24)
    folder=joinpath(base,"m$m","solved");audit=TOML.parsefile(joinpath(folder,"audit.toml"));source=audit["source"]
    for (f,h) in audit["source_hashes"];@assert bytes2hex(sha256(read(joinpath(source,f))))==h;end
    nodes=permutedims(readdlm(joinpath(source,"nodes_C.csv"),',',Float64));cells=readdlm(joinpath(source,"cells_C.csv"),',',Int)
    centers=permutedims(readdlm(joinpath(folder,"centers.csv"),',',Float64))
    normals=permutedims(readdlm(joinpath(folder,"normals.csv"),',',Float64))
    gamma=vec(readdlm(joinpath(folder,"gamma.csv"),',',Float64))
    mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(v)) for v in eachcol(nodes)],[Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),zeros(Int,6,0);CPoffset=1e-14,check_mesh=false)
    @assert maximum(abs.(pnl.calc_normals(body)[:,1:2:end]-normals))<1e-12
    pnl._solvedflag(body,true)
    for f in ("Da","Db");pnl.add_field(body,f,"vector",Vector{Float64}[],"system");end
    radial=centers./sqrt.(sum(abs2,centers;dims=1))
    areas=[norm(cross(nodes[:,c[2]]-nodes[:,c[1]],nodes[:,c[3]]-nodes[:,c[1]]))/2 for c in eachrow(cells)]
    qa=areas[1:2:end]+areas[2:2:end]
    exact=-1.5*vec(radial[1,:]);exact .-= dot(exact,qa)/sum(qa)
    target=joinpath(out,"m$m");mkpath(target)
    for (name,g) in (("solved",gamma),("analytic",exact))
        body.strength[:,1].=repeat(g;inner=2)
        principal=zeros(size(centers));pnl.Uind!(body,centers,principal);principal .+= [1.,0.,0.]
        if name=="solved"
            original=permutedims(readdlm(joinpath(folder,"principal_direct.csv"),',',Float64))
            @assert maximum(abs.(principal-original))<1e-10
        end
        writedlm(joinpath(target,name*"_principal.csv"),transpose(principal),',')
        if offsets
            for fraction in (.25,.5,1.)
                displacement=normals.*transpose(fraction*sqrt.(qa))
                plus=zeros(size(centers));minus=zeros(size(centers))
                pnl.Uind!(body,centers+displacement,plus)
                pnl.Uind!(body,centers-displacement,minus)
                average=(plus+minus)/2 .+ [1.,0.,0.]
                writedlm(joinpath(target,name*"_offset_"*string(fraction)*".csv"),transpose(average),',')
            end
        end
    end
    writedlm(joinpath(target,"analytic_gamma.csv"),exact,',')
    open(joinpath(target,"audit.toml"),"w") do io
        TOML.print(io,Dict("complete"=>true,"source"=>folder,"source_hashes"=>audit["source_hashes"],"formula"=>"gamma=-1.5*rhat_x, area-zero gauge; same constant paired panels and same parent-center targets"))
    end
    println("Completed same-target strength control m=",m);flush(stdout)
end
