obj2nt(d::DˣD) = (; type = "DˣD", ms = d.ms, R = obj2nt(d.R))

# Historical photon records omit the Tcc magnetic couplings.
function photon_defaults(x)
    startswith(x.type, "γDD") || return x
    return merge((μ12 = μ₊, μ13 = μ₀), x)
end

"""
    constructchannel(record::NamedTuple)

Restore a Tcc channel, including single-resonance DˣD and historical photon records.
"""
function constructchannel(x::NamedTuple)
    if first(split(x.type, '{')) == "DˣD"
        ms = (m1 = x.ms.m1, m2 = x.ms.m2, m3 = x.ms.m3)
        return DˣD(ms, xDDPhaseSpace.constructlineshape(x.R))
    end
    return xDDPhaseSpace.constructchannel(photon_defaults(x))
end

"""
    restoregrid(record)

Read a Tcc phase-space grid. Unversioned `cutoff` records use MeV offsets
from the D⁰D*⁺ threshold. Versioned grids and `m_cutoff` records use GeV.
"""
function restoregrid(record)
    x = d2nt(record)
    if !hasproperty(x, :schema_version)
        x = merge(x, (channel = photon_defaults(x.channel),))
        if !hasproperty(x, :m_cutoff)
            hasproperty(x, :mass_unit) && throw(ArgumentError("ambiguous unversioned grid units"))
            x = merge(x, (schema_version = 1, mass_unit = "GeV", type = "interpolated",
                cutoff = e2m(x.cutoff), knots = e2m.(x.knots)))
        end
    end
    if first(split(x.channel.type, '{')) == "DˣD"
        if hasproperty(x, :schema_version)
            x.schema_version == 1 && x.mass_unit == "GeV" && x.type == "interpolated" ||
                throw(ArgumentError("unsupported DˣD grid format"))
        end
        cutoff = hasproperty(x, :m_cutoff) ? x.m_cutoff : x.cutoff
        itr = interpolate((x.knots,), x.coefs, Gridded(Linear()))
        return interpolated(constructchannel(x.channel), cutoff, x.cutoffratio, itr)
    end
    return interpolated(x)
end
