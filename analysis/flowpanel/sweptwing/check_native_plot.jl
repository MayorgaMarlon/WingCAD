# Native slicefield extraction from a saved reference; no solve or GUI.
import FLOWPanel as pnl
using DelimitedFiles, TOML
using LinearAlgebra
folder=abspath(only(ARGS))
cfg=TOML.parsefile(joinpath(folder,"coefficients.toml"))
grid=pnl.gt.Grid([0.,0.,0.],[1.,1.,0.],[cfg["contour_intervals"],cfg["span_intervals"],0],1)
grid.nodes .= permutedims(readdlm(joinpath(folder,"nodes_R.csv"),',',Float64))
tri=pnl.gt.GridTriangleSurface(grid,1)
body=pnl.RigidWakeBody{pnl.VortexRing,1}(tri,zeros(Int,6,0);CPoffset=-1e-14)
pnl.add_field(body,"Cp","scalar",vec(readdlm(joinpath(folder,"cp_R.csv"),',',Float64)),"cell")
points=pnl._calc_controlpoints(body,pnl._calc_normals(body))
rows=Matrix{Float64}[]
delta_rows=Matrix{Float64}[]
for eta in unique([.041,.163,.245,.510,0.,.04,.08,.16,.24,.65,.9,.95])
    p,cp=pnl.slicefield(body,points,"Cp",eta*cfg["bref_m"]/2,[0.,1.,0.],false)
    x=(p[1,:].-minimum(p[1,:]))/(cfg["bref_m"]/5)
    push!(rows,hcat(fill(eta,length(cp)),x,cp,2 .* p[2,:]./cfg["bref_m"]))
    np=length(cp)÷2
    push!(delta_rows,hcat(fill(eta,np),[(x[i]+x[end-i+1])/2 for i in 1:np],
        [cp[end-i+1]-cp[i] for i in 1:np]))
    println("eta=",eta," min plotted Cp=",minimum(cp)," actual eta=",sum(2 .*p[2,:]./cfg["bref_m"])/length(cp))
end
writedlm(joinpath(folder,"native_pressure.csv"),reduce(vcat,rows),',')
writedlm(joinpath(folder,"native_delta_pressure.csv"),reduce(vcat,delta_rows),',')
loads=Matrix{Float64}[]
d=[cosd(cfg["aoa_deg"]),0.,sind(cfg["aoa_deg"])];l=cross(d,[0.,1.,0.])
q=0.5*cfg["density_kg_m3"]*cfg["speed_mps"]^2
for (side,offset) in (("L",1e-14),("R",-1e-14))
    g=pnl.gt.Grid([0.,0.,0.],[1.,1.,0.],[cfg["contour_intervals"],cfg["span_intervals"],0],1)
    g.nodes .= permutedims(readdlm(joinpath(folder,"nodes_"*side*".csv"),',',Float64))
    h=pnl.RigidWakeBody{pnl.VortexRing,1}(pnl.gt.GridTriangleSurface(g,1),zeros(Int,6,0);CPoffset=offset)
    f=permutedims(readdlm(joinpath(folder,"force_"*side*".csv"),',',Float64))
    pnl.add_field(h,"F","vector",collect(eachcol(f)),"cell")
    fs,y=pnl.calcfield_sectionalforce(h)
    lds=pnl.decompose(fs,l,d)/(q*cfg["bref_m"]/5)
    push!(loads,hcat(2 .*y./cfg["bref_m"],permutedims(lds)))
end
writedlm(joinpath(folder,"native_loading.csv"),reduce(vcat,loads),',')
