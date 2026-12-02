include("setup.jl")
using Dates, Printf, SHA, Tar

# Numeric values are rounded for presentation; source JSON remains exact.
function write_summary(path, analysis, meta, label)
    esc(s)=replace(string(s), '_' => "\\_", '%' => "\\%", '&' => "\\&", '#' => "\\#")
    open(path, "w") do io
        println(io, raw"\clearpage\section{Build provenance and numerical summary}")
        println(
            io,
            "Report built on ",
            Dates.format(today(), "d U yyyy"),
            " using Julia ",
            VERSION,
            " and XeLaTeX.",
        )
        println(
            io,
            "\\par Dataset: \\texttt{",
            esc(label),
            "}. The report preserves the reference numerical results and labels the later studies separately. This table identifies the input used for this build summary.",
        )
        @printf(
            io,
            "\\par Events: %d. Effective events: %.0f. Mean event weight: %.5f.\n",
            analysis["events"],
            analysis["effective_events"],
            analysis["weight_mean"]
        )
        println(io, raw"\begin{center}\begin{tabular}{lrrr}\toprule")
        println(io, raw"Selection & Efficiency (\%) & Residual mean (MeV) & RMS (MeV) \\\midrule")
        order=[
            "nominal",
            "bach_pt_300",
            "bach_pt_500",
            "bach_p_3",
            "D_pt_2",
            "eta_2.5_4.5",
            "production_soft",
            "production_hard",
        ]
        display_names=Dict(
            "nominal" => "Nominal",
            "bach_pt_300" => "Bachelor pT above 300 MeV",
            "bach_pt_500" => "Bachelor pT above 500 MeV",
            "bach_p_3" => "Bachelor momentum above 3 GeV",
            "D_pt_2" => "D transverse momentum above 2 GeV",
            "eta_2.5_4.5" => "Narrower track acceptance",
            "production_soft" => "Softer production spectrum",
            "production_hard" => "Harder production spectrum",
        )
        for name in order
            d=analysis["variants"][name];
            r=d["residual_MeV"]
            @printf(
                io,
                "%s & %.3f & %.4f & %.4f \\\\\n",
                esc(display_names[name]),
                100d["efficiency"],
                r["mean"],
                r["rms"]
            )
        end
        println(io, raw"\bottomrule\end{tabular}\end{center}")
        cfg=meta["config"]
        @printf(
            io,
            "\\par Seed: %d. Threshold-offset interval: \$[%.1f,%.1f]\$ MeV; grid: %.3f MeV; model offset: %.4f MeV.\n",
            cfg["seed"],
            cfg["e_min"],
            cfg["e_max"],
            cfg["e_step"],
            cfg["delta_m0"]
        )
        println(io, raw"\par The generated mass measure is $dM$. No $2M$ reweighting is applied.")
        println(
            io,
            raw"\par Complete configuration and exact summary values accompany the PDF as JSON files in its source bundle.",
        )
    end
end

function main(args)
    reference=joinpath(@__DIR__, "reference")
    if isempty(args)
        meta_path=joinpath(reference, "nominal.json")
        analysis_path=joinpath(reference, "nominal_analysis.json")
        label="reference nominal sample (25 November 2026)"
    else
        stem=resolve_stem(args[1]);
        meta_path=stem*".json";
        analysis_path=stem*"_analysis.json"
        label=basename(stem)*" (current run; reference study above is historical)"
    end
    latex=get(ENV, "XELATEX", "xelatex")
    isnothing(Sys.which(latex)) &&
        error("XeLaTeX not found. Install a TeX distribution or set XELATEX to its executable.")
    out=joinpath(RESULTS, "report");
    mkpath(out)
    cache=joinpath(CACHE, "report");
    mkpath(cache)
    work=mktempdir(cache; cleanup = false)
    try
        cp(
            joinpath(@__DIR__, "report/scientific_report.tex"),
            joinpath(work, "scientific_report.tex"),
        )
        cp(joinpath(FIGURES, "reference"), joinpath(work, "figures"))
        cp(reference, joinpath(work, "reference"))
        cp(meta_path, joinpath(work, "sample.json"));
        cp(analysis_path, joinpath(work, "analysis.json"))
        write_summary(
            joinpath(work, "run_summary.tex"),
            JSON.parsefile(analysis_path),
            JSON.parsefile(meta_path),
            label,
        )
        open(joinpath(work, "build.log"), "w") do log
            for _ = 1:2
                run(
                    pipeline(
                        Cmd(
                            `$latex -interaction=nonstopmode -halt-on-error scientific_report.tex`;
                            dir = work,
                        ),
                        stdout = log,
                        stderr = log,
                    ),
                )
            end
        end
        log=read(joinpath(work, "scientific_report.log"), String)
        occursin("Missing character:", log) &&
            error("Missing glyph in report; inspect compilation log")
        occursin("Overfull ", log) &&
            error("Report contains an overflowing box; inspect compilation log")
        for file in [
            "scientific_report.pdf",
            "scientific_report.tex",
            "run_summary.tex",
            "sample.json",
            "analysis.json",
        ]
            cp(joinpath(work, file), joinpath(out, file); force = true)
        end
        isdir(joinpath(out, "figures")) && rm(joinpath(out, "figures"); recursive = true)
        cp(joinpath(work, "figures"), joinpath(out, "figures"))
        # Tar is a Julia standard library; no external archiver is required.
        bundle=mktempdir(cache)
        try
            for file in [
                "scientific_report.tex",
                "run_summary.tex",
                "sample.json",
                "analysis.json",
                "figures",
                "reference",
            ]
                cp(joinpath(work, file), joinpath(bundle, file))
            end
            write(
                joinpath(bundle, "BUILD.txt"),
                "Run xelatex scientific_report.tex twice from this directory.\n",
            )
            Tar.create(bundle, joinpath(out, "report_sources.tar"))
        finally
            rm(bundle; recursive = true)
        end
        println("Report: ", joinpath(out, "scientific_report.pdf"))
    finally
        # Keep compiler logs for diagnosis, all under the ignored cache directory.
        println("Compiler work directory: ", work)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
