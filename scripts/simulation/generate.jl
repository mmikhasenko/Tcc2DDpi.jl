include("setup.jl")
include("FastSim.jl")

function main(args)
    n = isempty(args) ? 10000 : parse(Int, args[1])
    out = resolve_stem(length(args)>1 ? args[2] : "nominal")
    config = length(args)>2 ? abspath(args[3]) : CONFIG
    FastSim.generate(n, TOML.parsefile(config), out)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
