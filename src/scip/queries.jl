# Read-only queries on SCIP's current LP and on candidate solutions.

# Collect the LP columns, rows and index lists the heuristic works with
function getLPInfo(scip::Ptr{SCIP.SCIP_})
    ncols = SCIP.SCIPgetNLPCols(scip)
    nrows = SCIP.SCIPgetNLPRows(scip)
    colsPtr = SCIP.SCIPgetLPCols(scip)
    rowsPtr = SCIP.SCIPgetLPRows(scip)

    lpCols = copy(unsafe_wrap(Vector{Ptr{SCIP.SCIP_COL}}, colsPtr, ncols))
    lpRows = copy(unsafe_wrap(Vector{Ptr{SCIP.SCIP_ROW}}, rowsPtr, nrows))
    colDict = Dict(lpCols[k] => k for k in 1:ncols)

    binIdx = Int[]
    gIntIdx = Int[]
    objCoeffs = zeros(SCIP.SCIP_Real, ncols)
    initSol = zeros(SCIP.SCIP_Real, ncols)

    for j in 1:ncols
        var = SCIP.SCIPcolGetVar(lpCols[j])
        objCoeffs[j] = SCIP.SCIPvarGetObj(var)

        # Skip fixed variables in the index lists
        isFixed = SCIP.SCIPvarGetLbLocal(var) == SCIP.SCIPvarGetUbLocal(var)
        if !isFixed
            if SCIP.SCIPvarGetType(var) == SCIP.SCIP_VARTYPE_BINARY
                push!(binIdx, j)
            elseif SCIP.SCIPvarGetType(var) == SCIP.SCIP_VARTYPE_INTEGER
                push!(gIntIdx, j)
            end
        end

        initSol[j] = SCIP.SCIPcolGetPrimsol(lpCols[j])
    end

    binSet = Set(binIdx)
    intIdx = [binIdx; gIntIdx]
    objScale = sqrt(sum(abs2, objCoeffs))

    return LPInfo(; lpCols, lpRows, objCoeffs, objScale, colDict, binIdx, binSet, gIntIdx, intIdx, ncols, nrows, initSol)
end

# Objective value of sol in the original problem space
function origObjective(scip::Ptr{SCIP.SCIP_}, objCoeffs::Vector{Float64}, sol::Vector{Float64})
    transObj = sum(sol[j] * objCoeffs[j] for j in eachindex(objCoeffs))
    return SCIP.SCIPretransformObj(scip, transObj)
end

# Whether v is integral within SCIP's tolerance
function isVarInteger(scip::Ptr{SCIP.SCIP_}, v::Float64)
    return SCIP.SCIPisEQ(scip, v, round(v)) == SCIP.TRUE
end

# Number of integer variables with a fractional value in x
function countFracVars(scip::Ptr{SCIP.SCIP_}, intIdx::Vector{Int}, x::Vector{Float64})
    cnt = 0
    for i in intIdx
        if !isVarInteger(scip, x[i])
            cnt += 1
        end
    end
    return cnt
end

# Check whether sol satisfies the bounds and rows of the LP
function isSolutionLPFeasible(
    scip::Ptr{SCIP.SCIP_},
    lpCols::Vector{Ptr{SCIP.SCIP_COL}},
    lpRows::Vector{Ptr{SCIP.SCIP_ROW}},
    sol::Vector{Float64},
    colDict::Dict{Ptr{SCIP.SCIP_COL}, Int},
)::Bool
    # Check bounds
    for j in 1:length(lpCols)
        var = SCIP.SCIPcolGetVar(lpCols[j])
        lb = SCIP.SCIPvarGetLbLocal(var)
        ub = SCIP.SCIPvarGetUbLocal(var)

        if SCIP.SCIPisFeasLT(scip, sol[j], lb) == SCIP.TRUE || SCIP.SCIPisFeasGT(scip, sol[j], ub) == SCIP.TRUE
            return false
        end
    end

    inf = SCIP.SCIPinfinity(scip)

    # Constraint check using rows
    for row in lpRows
        nnonz = SCIP.SCIProwGetNNonz(row)
        nonzCols = unsafe_wrap(Vector{Ptr{SCIP.SCIP_COL}}, SCIP.SCIProwGetCols(row), nnonz)
        nonzVals = unsafe_wrap(Vector{SCIP.SCIP_Real}, SCIP.SCIProwGetVals(row), nnonz)

        activity = 0.0
        for k in 1:nnonz
            activity += nonzVals[k] * sol[colDict[nonzCols[k]]]
        end

        constant = SCIP.SCIProwGetConstant(row)
        lhs = SCIP.SCIProwGetLhs(row) - constant
        rhs = SCIP.SCIProwGetRhs(row) - constant

        belowLhs = lhs > -inf && SCIP.SCIPisFeasLT(scip, activity, lhs) == SCIP.TRUE
        aboveRhs = rhs < inf && SCIP.SCIPisFeasGT(scip, activity, rhs) == SCIP.TRUE

        if belowLhs || aboveRhs
            return false
        end
    end

    return true
end

# Check whether all integer variables of sol are integral
function isSolutionIntegral(scip::Ptr{SCIP.SCIP_}, sol::Vector{Float64}, intIdx::Vector{Int})
    return countFracVars(scip, intIdx, sol) == 0
end
