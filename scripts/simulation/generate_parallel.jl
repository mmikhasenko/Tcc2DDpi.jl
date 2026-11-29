include("setup.jl")
include("FastSim.jl")
using LinearAlgebra, Dates

function main(args)
    n=isempty(args) ? 1000000 : parse(Int,args[1])
    stem=resolve_stem(length(args)>1 ? args[2] : "nominal_m4")
    cfg=TOML.parsefile(length(args)>2 ? abspath(args[3]) : joinpath(@__DIR__,"wide_mass.toml"))
    chunksize=length(args)>3 ? parse(Int,args[4]) : 100000
    n>0 && chunksize>0 || error("Counts must be positive")
    (isfile(stem*".bin") || isfile(stem*".json")) && error("Output exists: $stem")
    BLAS.set_num_threads(1)
    start=time()
    setup=FastSim.prepare(cfg)
    println("Prepared ",length(setup.em)," mass nodes in ",round(time()-start;digits=2)," s");flush(stdout)
    parts=stem*"_parts"; ispath(parts) && error("Batch directory already exists: $parts")
    mkpath(parts); count=cld(n,chunksize)
    metadata=Vector{Any}(undef,count)
    Threads.@threads for i in 1:count
        localcfg=deepcopy(cfg);localcfg["seed"]=cfg["seed"]+i-1
        offset=(i-1)*chunksize; size=min(chunksize,n-offset)
        metadata[i]=FastSim.generate(size,localcfg,joinpath(parts,"part_$i");prepared=setup,event_offset=offset)
        println("BATCH ",i,"/",count," complete; elapsed ",round(time()-start;digits=1)," s");flush(stdout)
    end
    # Batches have independently seeded RNG streams and global event IDs; concatenate in index order.
    schema=metadata[1]["branches"]
    all(m->m["branches"]==schema,metadata) || error("Batch schemas differ")
    partial=stem*".bin.partial";mkpath(dirname(stem))
    open(partial,"w") do output
        buffer=Vector{UInt8}(undef,8*1024^2)
        for i in 1:count
            open(joinpath(parts,"part_$i.bin"),"r") do input
                while !eof(input)
                    bytes=readbytes!(input,buffer,length(buffer));write(output,@view buffer[1:bytes])
                end
            end
        end
    end
    filesize(partial)==8*n*length(schema) || error("Merged stream size mismatch")
    meta=deepcopy(metadata[1]);meta["events"]=n;meta["config"]=cfg
    sumw=sum(m["weight_mean"]*m["events"] for m in metadata)
    sumw2=sum((m["weight_mean"]*m["events"])^2/m["effective_events"] for m in metadata)
    meta["weight_mean"]=sumw/n;meta["effective_events"]=sumw^2/sumw2
    for key in ["max_conservation_GeV","max_mass_shell_GeV","max_fit_constraint_GeV"]
        meta[key]=maximum(m[key] for m in metadata)
    end
    meta["min_cov_eigenvalue"]=minimum(m["min_cov_eigenvalue"] for m in metadata)
    meta["fit_failures"]=sum(m["fit_failures"] for m in metadata)
    meta["batch_size"]=chunksize;meta["batch_seeds"]=[m["config"]["seed"] for m in metadata]
    meta["threads"]=Threads.nthreads();meta["generation_seconds"]=time()-start
    meta["generated_mass_max_GeV"]=FastSim.e2m(cfg["e_max"])
    mv(partial,stem*".bin")
    open(stem*".json","w") do io;JSON.print(io,meta,2);end
    rm(parts;recursive=true)
    println("COMPLETE: ",n," events; effective N ",round(meta["effective_events"]),"; ",round(meta["generation_seconds"];digits=1)," s");flush(stdout)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
