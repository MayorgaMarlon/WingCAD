# Isolated root-neighbour experiment. Disconnected identity is a hard gate.
using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
import Meshes
length(ARGS)>=1 || error("Usage: replay_root_control.jl DIRECTORY [CASE ...]")
base=abspath(ARGS[1]);names=length(ARGS)>1 ? ARGS[2:end] : sort(readdir(base))
for name in names
    folder=joinpath(base,name);isfile(joinpath(folder,"case.toml")) || continue
    cfg=TOML.parsefile(joinpath(folder,"case.toml"));speed=cfg["speed_mps"];rho=cfg["density_kg_m3"]
    gamma=vec(readdlm(joinpath(folder,"gamma.csv"),',',Float64))
    principal=permutedims(readdlm(joinpath(folder,"principal.csv"),',',Float64))
    expected=permutedims(readdlm(joinpath(folder,"gradient.csv"),',',Float64))
    groups=readdlm(joinpath(folder,"groups.csv"),',',Int)
    previous_normals=zeros(3,0)
    for variant in ("disconnected","welded")
        output=joinpath(folder,variant);ispath(output) && error("Existing results preserved: $output");mkpath(output)
        nodes=permutedims(readdlm(joinpath(folder,"nodes_$(variant).csv"),',',Float64))
        cells=readdlm(joinpath(folder,"cells_$(variant).csv"),',',Int)
        edges=Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
        for (i,cell) in enumerate(eachrow(cells)),ia in 1:3
            ib=ia%3+1;a,b=cell[ia],cell[ib]
            if maximum(abs.(nodes[1,[a,b]].-abs.(nodes[2,[a,b]]).-.49784))<1e-9
                push!(get!(edges,minmax(a,b),NTuple{3,Int}[]),(i,ia,ib))
            end
        end
        @assert length(edges)==2*cfg["span_intervals"]
        shedding=zeros(Int,6,length(edges))
        for (j,pair) in enumerate(values(edges))
            @assert length(pair)==2
            upper,lower=sort(pair;by=p->sum(nodes[3,n] for n in cells[p[1],:]),rev=true)
            shedding[:,j].=(upper[1],upper[3],upper[2],lower[1],lower[3],lower[2])
        end
        mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(p)) for p in eachcol(nodes)],
            [Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
        body=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(mesh),shedding;CPoffset=1e-14)
        body.strength[:,1].=gamma;pnl._solvedflag(body,true)
        normals=pnl.calc_normals(body)
        if variant=="disconnected";previous_normals=copy(normals)
        else;@assert maximum(abs.(normals-previous_normals))<1e-10;end
        grad=pnl.calcfield_Ugradmu(body;force_cellTE=false,addfield=false)
        cellgrad=pnl.calcfield_Ugradmu_cell(body;addfield=false)
        for i in unique(vec(groups));grad[:,i].=cellgrad[:,i];end
        error=maximum(abs.(grad-expected))
        if variant=="disconnected";@assert error<1e-7 "Disconnected reconstruction must reproduce saved native gradient";end
        velocity=principal+grad;cp=vec(1 .-sum(abs2,velocity;dims=1)./speed^2)
        for group in eachrow(groups);cp[group].=sum(cp[group])/length(group);end
        areas=pnl.calc_areas(body);forces=(-.5*rho*speed^2) .* normals .* permutedims(cp.*areas)
        if variant=="disconnected"
            @assert maximum(abs.(cp-vec(readdlm(joinpath(folder,"Cp.csv"),',',Float64))))<1e-8
            @assert maximum(abs.(forces-permutedims(readdlm(joinpath(folder,"F.csv"),',',Float64))))<1e-8
        end
        alpha=deg2rad(cfg["aoa_deg"]);direction=[cos(alpha),0.,sin(alpha)];lift=cross(direction,[0.,1.,0.])
        force=vec(sum(forces;dims=2));qS=.5*rho*speed^2*2.4892*.49784
        result=merge(cfg,Dict("CL"=>dot(force,lift)/qS,"CD_inviscid"=>dot(force,direction)/qS,
            "Cp_min"=>minimum(cp),"Cp_max"=>maximum(cp),"variant"=>variant,"gradient_difference_from_native"=>error))
        pnl.add_field(body,"Cp","scalar",cp,"cell");pnl.add_field(body,"F","vector",eachcol(forces),"cell")
        pnl.add_field(body,"Ugradmu","vector",eachcol(grad),"cell")
        pnl.save(body,"wing";path=output,out_wake=false)
        open(joinpath(output,"coefficients.toml"),"w") do io;TOML.print(io,result);end
        println(name," ",variant," CL=",result["CL"]," CD=",result["CD_inviscid"]," Cpmin=",minimum(cp));flush(stdout)
    end
end
