# Geometry-only tangent consistency correction; experimental, never a Cp fit.
include(joinpath(@__DIR__,"..","topology_gradient.jl"))
function tangent_consistent_gradient(body; condition_limit=100.)
    gamma=copy(body.strength[:,1])
    normals=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normals)
    native=pnl.calcfield_Ugradmu(body;addfield=false)
    body.strength[:,1].=1.
    unit=pnl.calcfield_Ugradmu(body;addfield=false)
    response=zeros(3,3,body.ncells)
    for axis in 1:3
        body.strength[:,1].=centers[axis,:]
        response[:,axis,:].=pnl.calcfield_Ugradmu(body;addfield=false)-unit.*permutedims(centers[axis,:])
    end
    body.strength[:,1].=gamma
    least_squares_gradient!(body)
    fallback=hcat(pnl.get_field(body,"Ugradmu")["field_data"]...)
    corrected=similar(native);fallback_count=0;maxcondition=0.
    for i in 1:body.ncells
        cell=pnl.gt.get_cell(body.grid,i)
        tangent=pnl.gt.get_node(body.grid,cell[2])-pnl.gt.get_node(body.grid,cell[1]);tangent/=norm(tangent)
        basis=hcat(tangent,cross(normals[:,i],tangent))
        matrix=basis'*response[:,:,i]*basis
        singular=svdvals(matrix)
        condition=singular[1]/max(singular[2],eps())
        if singular[2]<1e-8 || condition>condition_limit
            corrected[:,i].=fallback[:,i];fallback_count+=1
        else
            maxcondition=max(maxcondition,condition)
            corrected[:,i].=-.5*sign(body.CPoffset).*basis*(matrix\(basis'*(native[:,i]-gamma[i]*unit[:,i])))
        end
    end
    @assert all(isfinite,corrected)
    return corrected,Dict("fallback_cells"=>fallback_count,"condition_limit"=>condition_limit,
                          "maximum_retained_condition"=>maxcondition)
end
