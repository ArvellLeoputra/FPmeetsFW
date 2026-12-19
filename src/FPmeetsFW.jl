module FPmeetsFW

using JuMP
using SCIP
using FrankWolfe
using LinearAlgebra: norm
using Random
using Printf
using Dates
using JSON
import MathOptInterface
const MOI = MathOptInterface

include("structures.jl")
include("constants.jl")

include("utils/config.jl")
include("utils/stats.jl")
include("utils/display.jl")

include("scip/setup.jl")
include("scip/queries.jl")
include("scip/submit.jl")

include("fw/lmoMOI.jl")
include("fw/lmoLPI.jl")
include("fw/linesearch.jl")
include("fw/diagnostics.jl")
include("fw/driver.jl")

include("heur/pump.jl")
include("heur/lock.jl")
include("heur/fpfw.jl")
include("heur/runner.jl")

export loadConfig, runInstance

end