module X2DDpi

using QuadGK
using Cuba
using Interpolations
using Optim
using ThreeBodyDecays
using Measurements
using JSON
using Parameters
using RecipesBase
using LaTeXStrings
import xDDPhaseSpace
using xDDPhaseSpace: AbstractxDD, πDD, BW, BW_norm, BW_Swave, ZeroBW, Jᴵ, Jᴵᴵ, WithThrE
using xDDPhaseSpace: interpolated, dispersive, discontinuity, branch_points, masses
using xDDPhaseSpace: λ, A, B, C, s23, mapdalitz, mapdalitzmethod
import xDDPhaseSpace: γDD, e2m, pole_position, obj2nt
import xDDPhaseSpace: decay_matrix_element_squared, integrand_mapped_thr, ρ_thr, ρ_tb

export mγ
export mπ⁰, mπ⁺
export mD⁰, mD⁺
export mDˣ⁺, ΓDˣ⁺
export mDˣ⁰, ΓDˣ⁰
export thr_D⁰Dˣ⁺
# 
export μDˣ⁺D⁰, Eᵦˣ⁺, Dx_pole_const_width
# 
export e2m, m2e
export WithThrE
export fm_times_mev
# 
export ΔNLL_90CL, ΔNLL_95CL, ΔNLL_68CL
# 
export tophysicsunits
# 
export k3b, kNR
include("constants.jl")
include("math.jl")

# Reexport xDDPhaseSpace functionality
export AbstractxDD, ρ_thr, ρ_tb, masses, interpolated, dispersive
export πDD, branch_points, discontinuity, constructchannel, restoregrid
export BW, BW_norm, BW_Swave, ZeroBW, PWaveBW
include("pwave.jl")
export λ
export Jᴵ, Jᴵᴵ

# model 1: main
export γDD
include("mainmodel-gamma.jl")

# model 2: single channel
export DˣD
include("singlechannel.jl")

include("serialization.jl")

export Amplitude
export pole_position, charged_pole_mass
export intensity
export denominator_I, denominator_II
export NonRelBW
include("denominator.jl")

export projecttocos23
export projectto1, projectto3
include("projections.jl")


# serilization
# export obj2nt
# 
export writejson, readjson
export writetoml, readtoml
export transformdictrecursively!
export ifstringgivemeasurement
export ifmeasurementgivestring
export d2nt
include("io.jl")


export dalitzplot
export dpdzspectum, dzdzspectum
export dzdzpipspectum
include("plotrecipes.jl")


export circleintegral
export cauchyintegral, cauchyintegral′
export cauchyintegral′′, cauchyintegral′′′
export highertermexpansion
export effectiverangeexpansion
export ComplexBranchPointExpansion
export CircularIntegral, CircularSum
include("cauchyintegrals.jl")


export ere, hte
export EffectiveRangeFit
include("fiteffectiverange.jl")


export RegressionResult
export linear_regression
export effective_range_scan
export linear_regression_in_sqrt_ϵf
export effective_range_extrapolation
include("extrapolation.jl")

end