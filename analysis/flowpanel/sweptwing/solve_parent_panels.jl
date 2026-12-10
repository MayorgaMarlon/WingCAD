# Experimental constant-strength parent panels, independent CAD geometry.
# Adjacent triangle pairs are a single unknown, not averaged solved strengths.
include(joinpath(@__DIR__, "solve_ordered.jl"))
using SHA
solver_source_sha256=bytes2hex(sha256(read(@__FILE__)))

function validate_parent_kernel()
    nodes=[-1. 1. 1. -1.;-1. -1. 1. 1.;0. 0. 0. 0.]
    targets=[0. 0. .2;0. 0. .3;0. .01 .2]
    square=zeros(3,3)
    pnl.U_vortexring(nodes,[1,2,3,4],1.,targets,square;offset=0.,cutoff=1e-14)
    @assert norm(square[:,1]-[0.,0.,sqrt(2)/pi])<1e-12
    maxerror=0.
    for triangles in (([1,2,3],[1,3,4]),([1,2,4],[2,3,4]))
        u=zeros(3,3)
        for tri in triangles
            pnl.U_vortexring(nodes,tri,1.,targets,u;offset=0.,cutoff=1e-14)
        end
        maxerror=max(maxerror,maximum(abs.(u-square)))
    end
    @assert maxerror<1e-12 "Internal diagonal must cancel for equal strengths"
    return maxerror
end
kernel_error=validate_parent_kernel()

function run_parent(source, output; zero_aoa=false, return_diagnostics=false)
    ispath(output) && error("Existing results preserved: $output")
    config=TOML.parsefile(joinpath(source,"case.toml"))
    nodes=permutedims(readdlm(joinpath(source,"nodes_C.csv"),',',Float64))
    cells=readdlm(joinpath(source,"cells_C.csv"),',',Int)
    n=size(cells,1); nq=n÷2
    @assert iseven(n)
    mesh=Meshes.SimpleMesh([Meshes.Point(Tuple(v)) for v in eachcol(nodes)],
                          [Meshes.connect(Tuple(c),Meshes.Triangle) for c in eachrow(cells)])
    grid=pnl.gt.GridTriangleSurface(mesh)
    quads=[unique(vcat(cells[2q-1,:],cells[2q,:])) for q in 1:nq]
    @assert all(length(q)==4 for q in quads)
    edgeowners=Dict{Tuple{Int,Int},Vector{Tuple{Int,Int,Int}}}()
    for i in 1:n, k in 1:3
        a,b=cells[i,k],cells[i,k%3+1]
        push!(get!(edgeowners,minmax(a,b),Tuple{Int,Int,Int}[]),(i,k,k%3+1))
    end
    @assert all(length(v)<=2 for v in values(edgeowners)) "Non-manifold edge"
    nc=config["contour_intervals"]
    @assert count(v->length(v)==1,values(edgeowners))==2*nc "Expected two open tip contours"
    te=[v for (edge,v) in edgeowners if all((i-1)%nc==0 for i in edge)]
    shedding=zeros(Int,6,length(te))
    for (j,pair) in enumerate(te)
        @assert length(pair)==2
        upper,lower=sort(pair;by=p->sum(nodes[3,cells[p[1],:]]),rev=true)
        shedding[:,j].=(upper[1],upper[3],upper[2],lower[1],lower[3],lower[2])
    end
    # Closed-surface winding is not an orientation test for this open wing.
    # Validate its topology explicitly above and outward normals below.
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(grid,shedding;CPoffset=1e-14,check_mesh=false)
    tn=pnl.calc_normals(body)
    centers=hcat([vec(sum(nodes[:,q];dims=2))/4 for q in quads]...)
    normals=tn[:,1:2:end]
    @assert maximum(abs.(normals-tn[:,2:2:end]))<1e-8 "Parent must be planar"
    @assert all(normals[3,:].*centers[3,:].>0) "Inward parent normals"
    # Exact left/right symmetry for this zero-sideslip Weber benchmark.
    nr=nq÷2
    @assert iseven(nq)
    reflection=[1.,-1.,1.]
    @assert all(centers[2,1:nr].<0) && all(centers[2,nr+1:end].>0)
    right_lookup=Dict(Tuple(round.(centers[:,i];digits=10))=>i for i in nr+1:nq)
    @assert length(right_lookup)==nr
    right_ids=[get(right_lookup,Tuple(round.(centers[:,i].*reflection;digits=10)),0) for i in 1:nr]
    @assert all(right_ids.>nr) && length(unique(right_ids))==nr "Reflected parent correspondence missing or ambiguous"
    @assert maximum(abs.(centers[:,right_ids]-centers[:,1:nr].*reflection))<1e-10
    @assert maximum(abs.(normals[:,right_ids]-normals[:,1:nr].*reflection))<1e-8
    speed=config["speed_mps"];alpha=zero_aoa ? 0. : config["aoa_deg"]
    direction=[cosd(alpha),0.,sind(alpha)];wake=repeat(direction,1,body.nsheddings)
    # Assemble in target blocks: retain only the reduced matrix in memory.
    println("Assembling ",nr," symmetric unknowns for ",nq," parent panels from ",source);flush(stdout)
    matrix=zeros(nr,nr)
    progress_time=time()
    for first in 1:128:nr
        ids=first:min(first+127,nr)
        G=zeros(length(ids),n)
        pnl._G_U!(body,G,centers[:,ids],normals[:,ids],wake,wake)
        for q in 1:nr
            r=right_ids[q]
            matrix[ids,q].=view(G,:,2q-1).+view(G,:,2q).+view(G,:,2r-1).+view(G,:,2r)
        end
        if time()-progress_time>=30
            println("Assembled ",last(ids)," / ",nr," rows");flush(stdout)
            progress_time=time()
        end
    end
    GC.gc()
    println("Solving ",nr," symmetric unknowns");flush(stdout)
    rhs=-vec(transpose(speed*direction)*normals[:,1:nr])
    reduced=zeros(nr);solve_memory_bounded!(reduced,matrix,rhs);matrix=nothing;GC.gc()
    println("Linear solve complete; evaluating parent-center velocities");flush(stdout)
    gamma=zeros(nq);gamma[1:nr].=reduced;gamma[right_ids].=reduced
    body.strength[:,1].=repeat(gamma;inner=2)
    pnl._solvedflag(body,true)
    for field in ("Da","Db")
        pnl.add_field(body,field,"vector",collect(eachcol(wake)),"system")
    end
    half_induced=zeros(3,nr);pnl.Uind!(body,centers[:,1:nr],half_induced)
    induced=zeros(3,nq);induced[:,1:nr].=half_induced;induced[:,right_ids].=half_induced.*reflection
    checkids=unique(round.(Int,range(nr+1,nq;length=min(64,nr))))
    checkvelocity=zeros(3,length(checkids));pnl.Uind!(body,centers[:,checkids],checkvelocity)
    symmetry_error=maximum(abs.(checkvelocity-induced[:,checkids]))
    @assert symmetry_error<1e-8 "Reflected velocity must match direct evaluation"
    principal=induced.+speed*direction
    residual=maximum(abs.(sum(principal.*normals;dims=1)))
    @assert residual<1e-8*speed
    adjacent=[Set{Int}() for _ in 1:nq]
    for (edge,owners) in edgeowners
        length(owners)==2 || continue
        all((i-1)%nc==0 for i in edge) && continue
        a,b=cld(owners[1][1],2),cld(owners[2][1],2)
        a==b && continue
        push!(adjacent[a],b);push!(adjacent[b],a)
    end
    grad=zeros(3,nq);maxcondition=0.
    for i in 1:nq
        seen=Set([i]);front=Set([i])
        for ring in 1:2
            next=Set(j for k in front for j in adjacent[k] if !(j in seen) && dot(normals[:,j],normals[:,i])>.5)
            union!(seen,next);front=next
        end
        neighbors=sort!(collect(setdiff(seen,Set([i]))))
        tangent=nodes[:,cells[2i-1,2]]-nodes[:,cells[2i-1,1]];tangent/=norm(tangent)
        basis=hcat(tangent,cross(normals[:,i],tangent))
        delta=centers[:,neighbors].-centers[:,i];design=transpose(delta)*basis
        scale=sqrt.(sum(abs2,design;dims=1)./length(neighbors))
        weights=1 ./vec(sqrt.(sum(abs2,delta;dims=1)))
        A=(design./scale).*weights;sv=svdvals(A)
        @assert minimum(sv)>maximum(sv)*1e-12
        maxcondition=max(maxcondition,sv[1]/sv[end])
        slope=(A\((gamma[neighbors].-gamma[i]).*weights))./vec(scale)
        grad[:,i].=-.5*basis*slope
    end
    velocity=principal+grad;cp=vec(1 .-sum(abs2,velocity;dims=1)/speed^2)
    raw=copy(cp)
    for (pi,ia,ib,pj,ja,jb) in eachcol(shedding)
        a,b=cld(pi,2),cld(pj,2);cp[a]=cp[b]=(raw[a]+raw[b])/2
    end
    areas=[norm(cross(nodes[:,c[2]]-nodes[:,c[1]],nodes[:,c[3]]-nodes[:,c[1]]))/2 for c in eachrow(cells)]
    qa=areas[1:2:end]+areas[2:2:end]
    coefficient=-vec(sum(normals.*permutedims(cp.*qa);dims=2))/config["sref_m2"]
    lift=cross(direction,[0.,1.,0.])
    mkpath(output)
    for (name,data) in (("cp",cp),("cp_raw",raw),("gamma",gamma),("centers",transpose(centers)),("velocity",transpose(velocity)))
        writedlm(joinpath(output,name*".csv"),data,',')
    end
    open(joinpath(output,"audit.toml"),"w") do io
        TOML.print(io,Dict("source"=>abspath(source),"triangles"=>n,"unknowns"=>nq,
          "solved_unknowns"=>nr,"exact_span_symmetry"=>true,
          "reflection_pairing"=>"Geometric parent-center correspondence, verified by normals",
          "direct_reflection_velocity_error"=>symmetry_error,
          "CL"=>dot(coefficient,lift),"CD"=>dot(coefficient,direction),
          "normal_residual"=>residual,"gradient_condition"=>maxcondition,
          "speed_mps"=>speed,"aoa_deg"=>alpha,
          "flowpanel_version"=>string(pkgversion(pnl)),"solver_source_sha256"=>solver_source_sha256,
          "square_kernel_identity_error"=>kernel_error,
          "source_hashes"=>Dict(f=>bytes2hex(sha256(read(joinpath(source,f)))) for f in ("case.toml","nodes_C.csv","cells_C.csv")),
          "Cp_min"=>minimum(cp),"Cp_max"=>maximum(cp),"complete"=>true,
          "method"=>"One solved strength per planar parent; center collocation; two-ring LS gradient; paired TE pressure"))
    end
    println(output," CL=",dot(coefficient,lift)," CD=",dot(coefficient,direction));flush(stdout)
    if return_diagnostics
        return (;body, centers, normals, principal, grad, velocity, cp, raw, gamma)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    zero_aoa=!isempty(ARGS) && first(ARGS)=="--zero-aoa"
    zero_aoa && popfirst!(ARGS)
    iseven(length(ARGS)) && length(ARGS)>0 || error("Usage: solve_parent_panels.jl [--zero-aoa] SOURCE OUTPUT [SOURCE OUTPUT ...]")
    for k in 1:2:length(ARGS)
        run_parent(abspath(ARGS[k]),abspath(ARGS[k+1]);zero_aoa=zero_aoa);GC.gc()
    end
end
