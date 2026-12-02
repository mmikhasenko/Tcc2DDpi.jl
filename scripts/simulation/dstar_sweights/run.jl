"""Rebuild the study from unchanged input ROOT samples. Set PYTHON to the prepared environment."""
const HERE=@__DIR__
const OUT=normpath(joinpath(HERE,"../../../results/simulation/dstar_sweights"))
mkpath(OUT)
python=get(ENV,"PYTHON","python3")
input_dir=isempty(ARGS) ? joinpath(homedir(),"cernbox/tmp") : only(ARGS)
julia=Base.julia_cmd()
function stage(name,command)
    println("Running ",name);flush(stdout)
    open(joinpath(OUT,name*".log"),"w") do io
        run(pipeline(command;stdout=io,stderr=io))
    end
end
stage("prepare",`$python $(joinpath(HERE,"prepare.py")) --input-dir $input_dir`)
stage("analysis",`$julia --project=$HERE $(joinpath(HERE,"analyze.jl"))`)
stage("package_checks",`$julia --project=$HERE $(joinpath(HERE,"package_checks.jl"))`)
stage("plot",`$julia --project=$HERE $(joinpath(HERE,"plot.jl"))`)
stage("export",`$python $(joinpath(HERE,"export_root.py"))`)
stage("artifact_validation",`$python $(joinpath(HERE,"validate_artifacts.py"))`)
stage("report_stage",`$python $(joinpath(HERE,"report.py"))`)
stage("package",`$python $(joinpath(HERE,"package.py"))`)
println("Report: ",joinpath(OUT,"report.pdf"))
