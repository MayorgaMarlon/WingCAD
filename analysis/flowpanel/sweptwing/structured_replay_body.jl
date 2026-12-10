# Rebuild exactly the saved structured half-wing; no solve or GUI initialization.
function structured_replay_body(folder,side,nc,ns,offset)
    nodes=permutedims(readdlm(joinpath(folder,"nodes_$(side).csv"),',',Float64))
    grid=pnl.gt.Grid([0.,0.,0.],[1.,1.,0.],[nc,ns,0],1);grid.nodes.=nodes
    tri=pnl.gt.GridTriangleSurface(grid,1)
    cells=readdlm(joinpath(folder,"cells_$(side).csv"),',',Int)
    @assert all(collect(pnl.gt.get_cell(tri,i))==cells[i,:] for i in 1:tri.ncells)
    edges=Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
    for ci in 1:tri.ncells
        cell=pnl.gt.get_cell(tri,ci)
        for ia in 1:3
            ib=ia%3+1;a,b=cell[ia],cell[ib]
            if (a-1)%nc==0 && (b-1)%nc==0
                push!(get!(edges,minmax(a,b),NTuple{3,Int}[]),(ci,ia,ib))
            end
        end
    end
    shedding=zeros(Int,6,ns)
    for j in 1:ns
        pair=edges[(1+(j-1)*nc,1+j*nc)];@assert length(pair)==2
        upper,lower=sort(pair;by=p->sum(nodes[3,n] for n in pnl.gt.get_cell(tri,p[1])),rev=true)
        shedding[:,j].=(upper[1],upper[3],upper[2],lower[1],lower[3],lower[2])
    end
    body=pnl.RigidWakeBody{pnl.VortexRing,1}(tri,shedding;CPoffset=offset)
    body.strength[:,1].=vec(readdlm(joinpath(folder,"gamma_$(side).csv"),',',Float64))
    pnl._solvedflag(body,true)
    return body
end
