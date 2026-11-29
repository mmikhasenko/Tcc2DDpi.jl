function generate(N, cfg, out; model = DEFAULT_MODEL, cache = DEFAULT_CACHE, overwrite = false, prepared=nothing, event_offset=0)
    N > 0 || throw(ArgumentError("Event count must be positive"))
    if !overwrite && (isfile(out*".bin") || isfile(out*".json"))
        error("Output already exists: $out. Choose a new name or explicitly set overwrite=true.")
    end
    setup=isnothing(prepared) ? prepare(cfg;model,cache) : prepared
    generate_events(N,cfg,out,setup,event_offset)
end

function generate_events(N,cfg,out,setup,event_offset)
    rng=MersenneTwister(cfg["seed"])
    em=setup.em;ints=setup.intensity;cdf=setup.cdf
    mkpath(dirname(out))
    header=String[];
    vals=Float64[]
    add(name, v)=begin
        push!(header, name);
        push!(vals, Float64(v));
    end
    function four(prefix, v)
        for (k, x) in zip(("px", "py", "pz", "E"), v)
            ;
            add(prefix*"_"*k, x);
        end
    end
    maxcons=0.0;
    maxshell=0.0;
    maxfit=0.0;
    mincov=Inf;
    fail=0;
    sumw=0.0;
    sumw2=0.0
    open(out*".bin", "w") do io
        for event = 1:N
            empty!(header);
            empty!(vals)
            i=searchsortedfirst(cdf, rand(rng));
            u=rand(rng);
            a=ints[i];
            b=ints[i+1]-a
            z=u*(a+b/2);
            fraction=2z/(a+sqrt(max(0.0, a*a+2b*z)))
            e=em[i]+fraction*setup.widths[i];
            M=e2m(e)
            rho=ρ_thr(setup.channel, e)
            D1, D2, bach, w, s, t=dalitz(rng, M, setup.channel.channel, rho)
            maxcons=max(maxcons, maximum(abs.(D1+D2+bach-V4(0, 0, 0, M))))
            parent, pT, y, phi, prod_pdf=production(rng, M, cfg["production"]);
            beta=p3(parent)/parent[4]
            D1=boostto(D1, parent, M);
            D2=boostto(D2, parent, M);
            bach=boostto(bach, parent, M)
            k1, pi1=twobody(rng, D1, MK, MPI);
            k2, pi2=twobody(rng, D2, MK, MPI)
            truth=(k1, pi1, k2, pi2, bach)
            rec=map(j->smear(rng, truth[j], CHARGES[j], MASSES[j], cfg["resolution"]), 1:5)
            meas=map(x->x[1], rec);
            cov=map(x->x[2], rec)
            f1=fit(meas[1], meas[2], cov[1], cov[2]);
            f2=fit(meas[3], meas[4], cov[3], cov[4])
            fitted=(f1[1], f1[2], f2[1], f2[2], meas[5]);
            dm1=meas[1]+meas[2];
            dm2=meas[3]+meas[4]
            df1=f1[1]+f1[2];
            df2=f2[1]+f2[2];
            raw=dm1+dm2+meas[5];
            constrained=df1+df2+meas[5]
            good=f1[3]&&f2[3];
            fail+=!good;
            maxfit=max(maxfit, f1[6], f2[6]);
            sumw+=w;
            sumw2+=w*w
            for (name, value) in (
                ("event", event+event_offset),
                ("weight", w),
                ("M_true", M),
                ("e_true", e),
                ("parent_pt", pT),
                ("parent_y", y),
                ("parent_phi", phi),
                ("production_pdf", prod_pdf),
                ("s12", s),
                ("s13", t),
                ("M_raw", mass(raw)),
                ("M_fit", mass(constrained)),
                ("D1_M_raw", mass(dm1)),
                ("D2_M_raw", mass(dm2)),
                ("D1_M_fit", mass(df1)),
                ("D2_M_fit", mass(df2)),
                ("D1pi_M_true", sqrt(s)),
                ("D2pi_M_true", sqrt(t)),
                ("D1pi_M_fit", mass(df1+meas[5])),
                ("D2pi_M_fit", mass(df2+meas[5])),
                ("M_bach_only", mass(D1+D2+meas[5])),
                ("M_D_only", mass(df1+df2+bach)),
                ("fit_ok", good),
                ("chi2_1", f1[4]),
                ("chi2_2", f2[4]),
                ("iterations1", f1[5]),
                ("iterations2", f2[5]),
                ("D1_pt", pt(df1)),
                ("D2_pt", pt(df2)),
            )
                add(name, value)
            end
            for (name, v) in (
                ("parent_true", parent),
                ("D1_true", D1),
                ("D2_true", D2),
                ("D1_raw", dm1),
                ("D2_raw", dm2),
                ("D1_fit", df1),
                ("D2_fit", df2),
            )
                ;
                four(name, v);
            end
            for j = 1:5
                name=NAMES[j];
                four(name*"_true", truth[j]);
                four(name*"_raw", meas[j]);
                four(name*"_fit", fitted[j])
                add(name*"_cov_regularization", rec[j][6]);
                add(name*"_p", norm(p3(meas[j])));
                add(name*"_pt", pt(meas[j]));
                add(name*"_eta", eta(meas[j]))
                for a = 1:3
                    add(name*"_u$(a)", rec[j][4][a]);
                    add(name*"_sigma_u$(a)", rec[j][5][a]);
                    add(name*"_pull$(a)", rec[j][3][a])
                    for b = a:3
                        ;
                        add(name*"_cov$(a)$(b)", cov[j][a, b]);
                    end
                end
                mincov=min(mincov, eigmin(Symmetric(cov[j])));
                maxshell=max(maxshell, abs(mass(truth[j])-MASSES[j]))
            end
            maxcons=max(maxcons, maximum(abs.(sum(truth)-parent)))
            cuts=cfg["cuts"]
            accept=all(cuts["eta_min"]<eta(v)<cuts["eta_max"] for v in meas)
            tracks=all(
                norm(p3(meas[j]))>cuts["track_p"] && pt(meas[j])>cuts["track_pt"] for j = 1:4
            )
            bachelor=norm(p3(meas[5]))>cuts["bachelor_p"] && pt(meas[5])>cuts["bachelor_pt"]
            ds=pt(df1)>cuts["d_pt"] && pt(df2)>cuts["d_pt"]
            dpi=min(mass(df1+meas[5]), mass(df2+meas[5]))<mDˣ⁺+cuts["dpi_excess"]
            window=abs(mass(dm1)-MD)<cuts["d_mass_window"] &&
                   abs(mass(dm2)-MD)<cuts["d_mass_window"]
            for (name, b) in (
                ("pass_acceptance", accept),
                ("pass_tracks", tracks),
                ("pass_bachelor", bachelor),
                ("pass_D", ds),
                ("pass_mass", window),
                ("pass_Dpi", dpi),
                ("pass_nominal", accept&&tracks&&bachelor&&ds&&window&&dpi&&good),
            )
                ;
                add(name, b);
            end
            write(io, htol.(reinterpret(UInt64, vals)))
            if event%10000==0
                println("generated ", event+event_offset, "; batch effective N ", round(sumw^2/sumw2));flush(stdout)
            end
        end
    end
    meta=Dict(
        "branches"=>header,
        "events"=>N,
        "config"=>cfg,
        "max_conservation_GeV"=>maxcons,
        "max_mass_shell_GeV"=>maxshell,
        "max_fit_constraint_GeV"=>maxfit,
        "min_cov_eigenvalue"=>mincov,
        "fit_failures"=>fail,
        "weight_mean"=>sumw/N,
        "effective_events"=>sumw^2/sumw2,
        "format"=>"row-major little-endian float64",
        "model_sha256"=>setup.model_sha256,
        "mass_measure"=>"dM",
        "schema_version"=>1,
        "julia_version"=>string(VERSION),
    )
    open(out*".json", "w") do io
        ;
        JSON.print(io, meta, 2);
    end
    @assert maxcons<1e-6 && maxshell<1e-6 && mincov>0 && maxfit<1e-7 && fail==0
    println("Completed $N events; fit failures=$fail, maximum constraint residual=$maxfit GeV")
    meta
end
