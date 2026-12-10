using LinearAlgebra,DelimitedFiles,TOML
import FLOWPanel as pnl
include(joinpath(@__DIR__,"structured_replay_body.jl"))
base=abspath(ARGS[1])
for name in ("c24_s24","c36_s24","c54_s24","c36_s16","c36_s36")
    folder=joinpath(base,name);cfg=TOML.parsefile(joinpath(folder,"case.toml"))
    isfile(joinpath(folder,"analytic.toml")) && error("Preserve completed output")
    bodies=[];rows=Dict{String,Any}[]
    for (side,offset) in (("L",1e-14),("R",-1e-14))
        body=structured_replay_body(folder,side,cfg["contour_intervals"],cfg["span_intervals"],offset)
        gamma=copy(body.strength[:,1]);normal=pnl.calc_normals(body);centers=pnl.calc_controlpoints(body,normal);areas=pnl.calc_areas(body)
        native=pnl.calcfield_Ugradmu(body;addfield=false)
        saved=permutedims(readdlm(joinpath(folder,"gradient_$side.csv"),',',Float64))
        @assert maximum(abs.(native-saved))<1e-7
        phase=centers[1,:]./0.49784 .+ 0.37 .*centers[2,:]./2.4892
        body.strength[:,1].=sin.(phase)
        measured=pnl.calcfield_Ugradmu(body;addfield=false)
        direction=[1/0.49784,0.37/2.4892,0.]
        exact=-0.5*sign(offset).*(direction.-normal.*sum(normal.*direction;dims=1)).*permutedims(cos.(phase))
        err=vec(sum(abs2,measured-exact;dims=1));eta=2 .*abs.(centers[2,:])./2.4892;xc=(centers[1,:].-abs.(centers[2,:]))./0.49784
        for (region,m) in (("leading",(.1 .<eta).&(eta.<.9).&(xc.<.05)),("middle",(.1 .<eta).&(eta.<.9).&(.05 .<=xc).&(xc.<.95)))
            push!(rows,Dict("case"=>name,"side"=>side,"region"=>region,"RMS"=>sqrt(sum(areas[m].*err[m])/sum(areas[m])),"maximum"=>sqrt(maximum(err[m]))))
        end
        body.strength[:,1].=gamma
        d=[cosd(4.2),0.,sind(4.2)]
        for field in ("Da","Db");pnl.add_field(body,field,"vector",collect(eachcol(repeat(d,1,body.nsheddings))),"system");end
        push!(bodies,body)
    end
    for k in 0:4
        targets=permutedims(readdlm(joinpath(base,"targets_$k.csv"),',',Float64));u=zeros(size(targets))
        for body in bodies;pnl.Uind!(body,targets,u);end
        @assert all(isfinite,u)
        writedlm(joinpath(folder,"velocity_$k.csv"),permutedims(u),',')
    end
    open(joinpath(folder,"analytic.toml"),"w") do io;TOML.print(io,Dict("rows"=>rows,"complete"=>true));end
    println(name," complete");flush(stdout)
end
