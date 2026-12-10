# Independent directional gate for the previously promising parent reconstruction.
include(joinpath(@__DIR__,"solve_parent_panels.jl"))
base=abspath(ARGS[1]);out=abspath(ARGS[2])
names=length(ARGS)>2 ? ARGS[3:end] : ["c24_s24","c36_s24","c54_s24","c36_s16","c36_s36"]
for name in names
    source=isfile(joinpath(base,name,"case.toml")) ? joinpath(base,name) : (name=="c36_s24" ? joinpath(base,"uniform_span_arc","medium") : joinpath(base,"uniform_span_cross",name))
    result=run_parent(source,joinpath(out,name);return_diagnostics=true)
    # Direct solver diagnostic prevents an unverified subtraction-based recovery.
    writedlm(joinpath(out,name,"principal_direct.csv"),transpose(result.principal),',')
    writedlm(joinpath(out,name,"gradient_direct.csv"),transpose(result.grad),',')
    GC.gc()
end
