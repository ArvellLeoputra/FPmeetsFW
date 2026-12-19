# LMO on SCIP's LP interface (lmoWarmStart = true): warm-started basis and bound locking.

# Build the LMO's polytope once per stage, with a placeholder objective
function buildLPILMO(
    scip::Ptr{SCIP.SCIP_},
    lpCols::Vector{Ptr{SCIP.SCIP_COL}},
    lpRows::Vector{Ptr{SCIP.SCIP_ROW}},
    colDict::Dict{Ptr{SCIP.SCIP_COL}, Int},
    gIntIdx::Vector{Int},
    norm::Symbol,
    ncols::Int32,
    nrows::Int32,
    verbose::Int
)
    lpiPtr = Ref{Ptr{SCIP.SCIP_LPI}}(C_NULL)
    msghdlr = SCIP.SCIPgetMessagehdlr(scip)
    SCIP.@SCIP_CALL SCIP.SCIPlpiCreate(lpiPtr, msghdlr, "lmo", SCIP.SCIP_OBJSEN_MINIMIZE)
    lpi = lpiPtr[]

    obj = zeros(Cdouble, ncols)
    lb = zeros(Cdouble, ncols)
    ub = zeros(Cdouble, ncols)
    inf = SCIP.SCIPlpiInfinity(lpi)

    # Copy the variable bounds
    for j in 1:ncols
        col = lpCols[j]
        var = SCIP.SCIPcolGetVar(col)
        lb[j] = max(SCIP.SCIPvarGetLbLocal(var), -inf)
        ub[j] = min(SCIP.SCIPvarGetUbLocal(var), inf)
    end

    SCIP.@SCIP_CALL SCIP.SCIPlpiAddCols(
        lpi,
        Cint(ncols),
        obj,
        lb,
        ub,
        C_NULL,
        Cint(0),
        C_NULL,
        C_NULL,
        C_NULL
    )

    lhsVec = Float64[]
    rhsVec = Float64[]
    begVec = Cint[]
    nonzIdx = Cint[]
    nonzVals = Float64[]
    offset = Cint(0)

    # Copy the rows in sparse format
    for i in 1:nrows
        row = lpRows[i]
        constant = SCIP.SCIProwGetConstant(row)
        lhs = SCIP.SCIProwGetLhs(row) - constant
        rhs = SCIP.SCIProwGetRhs(row) - constant
        push!(lhsVec, max(lhs, -inf))
        push!(rhsVec, min(rhs, inf))
        push!(begVec, offset)

        nnonz = SCIP.SCIProwGetNNonz(row)
        if nnonz > 0
            rowCols = unsafe_wrap(Vector{Ptr{SCIP.SCIP_COL}}, SCIP.SCIProwGetCols(row), nnonz)
            rowVals = unsafe_wrap(Vector{SCIP.SCIP_Real}, SCIP.SCIProwGetVals(row), nnonz)
            for k in 1:nnonz
                push!(nonzIdx, Cint(colDict[rowCols[k]] - 1))
                push!(nonzVals, rowVals[k])
            end
            offset += nnonz
        end
    end

    SCIP.@SCIP_CALL SCIP.SCIPlpiAddRows(
        lpi,
        nrows,
        lhsVec,
        rhsVec,
        C_NULL,
        offset,
        begVec,
        nonzIdx,
        nonzVals
    )

    # Add auxiliary block columns for manhattan norm
    if norm == :manhattan
        nGInt = length(gIntIdx)
        auxObj = ones(Cdouble, nGInt)
        auxLb = zeros(Cdouble, nGInt)
        auxUb = fill(inf, nGInt)

        SCIP.@SCIP_CALL SCIP.SCIPlpiAddCols(
            lpi,
            Cint(nGInt),
            auxObj,
            auxLb,
            auxUb,
            C_NULL,
            Cint(0),
            C_NULL,
            C_NULL,
            C_NULL
        )

        auxLhs = Float64[]
        auxRhs = Float64[]
        auxBeg = Cint[]
        auxNonzIdx = Cint[]
        auxNonzVals = Float64[]
        auxOffset = Cint(0)

        for (k, i) in enumerate(gIntIdx)
            auxCol = Cint(ncols + k - 1)  # 0-based: aux columns follow the original ncols
            xCol = Cint(i - 1)

            # Row 1: aux_k - x_i >= -xRound_i, i.e. aux_k >= x_i - xRound_i (sides set in LPIupdateRounding!)
            push!(auxLhs, 0.0)
            push!(auxRhs, inf)
            push!(auxBeg, auxOffset)
            push!(auxNonzIdx, auxCol)
            push!(auxNonzVals, 1.0)
            push!(auxNonzIdx, xCol)
            push!(auxNonzVals, -1.0)
            auxOffset += 2

            # Row 2: aux_k + x_i >= xRound_i, i.e. aux_k >= xRound_i - x_i
            push!(auxLhs, 0.0)
            push!(auxRhs, inf)
            push!(auxBeg, auxOffset)
            push!(auxNonzIdx, auxCol)
            push!(auxNonzVals, 1.0)
            push!(auxNonzIdx, xCol)
            push!(auxNonzVals, 1.0)
            auxOffset += 2
        end

        # Add the auxiliary rows to the LPI
        SCIP.@SCIP_CALL SCIP.SCIPlpiAddRows(
            lpi,
            Cint(2 * nGInt),
            auxLhs,
            auxRhs,
            C_NULL,
            auxOffset,
            auxBeg,
            auxNonzIdx,
            auxNonzVals
        )
    else
        nGInt = 0
    end

    nlmoCols = ncols + nGInt
    nlmoRows = nrows + 2 * nGInt

    ncolsRef = Ref{Cint}(0)
    nrowsRef = Ref{Cint}(0)
    SCIP.@SCIP_CALL SCIP.SCIPlpiGetNCols(lpi, ncolsRef)
    SCIP.@SCIP_CALL SCIP.SCIPlpiGetNRows(lpi, nrowsRef)
    @assert ncolsRef[] == nlmoCols "LPI ncols $(ncolsRef[]) != LMO ncols $nlmoCols"
    @assert nrowsRef[] == nlmoRows "LPI nrows $(nrowsRef[]) != LMO nrows $nlmoRows"

    if verbose > 1
        printstyled("[LMO] ", color=:magenta)
        @printf("ncols=%d (orig=%d aux=%d) nrows=%d (orig=%d aux=%d)\n",
            nlmoCols, ncols, nGInt, nlmoRows, nrows, 2 * nGInt)
    end

    return LPILMO(;
        lpi,
        ncols=nlmoCols,
        nrows=nlmoRows,
        colIdx=Cint.(0:(nlmoCols - 1)),
        origNrows=nrows,
        origLb=lb,
        origUb=ub,
        deadline=Ref(Inf),
        simplexIters=Ref(0),
        fallbackCstat=Ref(Cint[]),
        fallbackRstat=Ref(Cint[])
    )
end

# Update the aux rows' sides for a new xRound
function LPIupdateRounding!(
    lmo::LPILMO,
    gIntIdx::Vector{Int},
    xRound::Vector{Float64}
)
    nAuxRows = 2 * length(gIntIdx)
    ind = Cint.(lmo.origNrows:(lmo.origNrows + nAuxRows - 1))
    lhs = Float64[]
    rhs = Float64[]
    inf = SCIP.SCIPlpiInfinity(lmo.lpi)

    for i in gIntIdx
        push!(lhs, -xRound[i])
        push!(rhs, inf)
        push!(lhs, xRound[i])
        push!(rhs, inf)
    end

    SCIP.@SCIP_CALL SCIP.SCIPlpiChgSides(lmo.lpi, Cint(nAuxRows), ind, lhs, rhs)
end

# Lock variables to a fixed value (lb=ub=values[k]) in the LMO's LPI
function LPIlockVars!(lmo::LPILMO, colIdxs::Vector{Int}, values::Vector{Float64})
    ind = Cint.(colIdxs .- 1)  # adjust to 0-based indexing for SCIP's C interface
    SCIP.@SCIP_CALL SCIP.SCIPlpiChgBounds(lmo.lpi, Cint(length(colIdxs)), ind, values, values)
end

# Restore the original bounds of locked variables
function LPIunlockVars!(lmo::LPILMO, colIdxs::Vector{Int})
    ind = Cint.(colIdxs .- 1)
    lb = [lmo.origLb[i] for i in colIdxs]
    ub = [lmo.origUb[i] for i in colIdxs]
    SCIP.@SCIP_CALL SCIP.SCIPlpiChgBounds(lmo.lpi, Cint(length(colIdxs)), ind, lb, ub)
end

# Check the LMO's feasibility after locking variables
function LPIcheckFeasible!(lmo::LPILMO)::Bool
    # at least 1 ms, since 0 would mean no limit
    lpTimeLeft = min(DEF_SCIP_TIME_LIMIT, max(1e-3, lmo.deadline[] - time()))
    SCIP.@SCIP_CALL SCIP.SCIPlpiSetRealpar(lmo.lpi, SCIP.SCIP_LPPAR_LPTILIM, lpTimeLeft)

    # retcode checked by hand, so SCIP_LPERROR becomes a catchable error instead of a crash
    retcode = SCIP.SCIPlpiSolveDual(lmo.lpi)
    if retcode == SCIP.SCIP_LPERROR
        throw(LMOSolverError())
    elseif retcode != SCIP.SCIP_OKAY
        error("SCIP LPI solve yielded SCIP code $retcode")
    end

    if SCIP.SCIPlpiIsTimelimExc(lmo.lpi) == SCIP.TRUE
        throw(LMODeadlineExceeded())
    end

    simplexIter = Ref{Cint}(0)
    SCIP.@SCIP_CALL SCIP.SCIPlpiGetIterations(lmo.lpi, simplexIter)
    lmo.simplexIters[] += simplexIter[]

    return SCIP.SCIPlpiIsPrimalFeasible(lmo.lpi) == SCIP.TRUE
end

# Read a basis from any given LPI
function LPIgetBase(lpi::Ptr{SCIP.SCIP_LPI}, ncols::Int32, nrows::Int32)
    cstat = zeros(Cint, ncols)
    rstat = zeros(Cint, nrows)
    SCIP.@SCIP_CALL SCIP.SCIPlpiGetBase(lpi, cstat, rstat)
    return cstat, rstat
end

# Read the LMO's own current basis
function LPIgetLMOBase(lmo::LPILMO)
    return LPIgetBase(lmo.lpi, lmo.ncols, lmo.nrows)
end

# Read the basis of SCIP's own LP
function LPIgetSCIPBase(scip::Ptr{SCIP.SCIP_}, ncols::Int32, nrows::Int32)
    lpiPtr = Ref{Ptr{SCIP.SCIP_LPI}}(C_NULL)
    SCIP.@SCIP_CALL SCIP.SCIPgetLPI(scip, lpiPtr)
    lpi = lpiPtr[]

    @assert SCIP.SCIPlpiIsOptimal(lpi) == SCIP.TRUE "LPI is not optimal"

    return LPIgetBase(lpi, ncols, nrows)
end

# Set the LMO's basis
function LPIsetBase(lmo::LPILMO, cstat::Vector{Cint}, rstat::Vector{Cint})
    SCIP.@SCIP_CALL SCIP.SCIPlpiSetBase(lmo.lpi, cstat, rstat)
end

# Initialize the LMO basis from SCIP's LP basis
function LPIinitBase(scip::Ptr{SCIP.SCIP_}, lmo::LPILMO, ncols::Int32, nrows::Int32)
    cstatOrig, rstatOrig = LPIgetSCIPBase(scip, ncols, nrows)
    LPIinitBaseFrom(lmo, cstatOrig, rstatOrig, ncols, nrows)
end

# Initialize LMO basis from a given basis, using only its first ncols/nrows (the original LP part).
# Any manhattan aux block is padded as aux columns at lower bound and aux rows basic.
function LPIinitBaseFrom(lmo::LPILMO, cstatSrc::Vector{Cint}, rstatSrc::Vector{Cint}, ncols::Int32, nrows::Int32)
    cstat = zeros(Cint, lmo.ncols)
    cstat[1:ncols] .= @view cstatSrc[1:ncols]
    rstat = ones(Cint, lmo.nrows)
    rstat[1:nrows] .= @view rstatSrc[1:nrows]
    LPIsetBase(lmo, cstat, rstat)

    # Keep this basis to fall back to if locking makes the LMO infeasible
    lmo.fallbackCstat[] = cstat
    lmo.fallbackRstat[] = rstat
end

# One LP solve for the given direction, called in every FW iteration
function FrankWolfe.compute_extreme_point(lmo::LPILMO, direction::AbstractVector; kwargs...)
    SCIP.@SCIP_CALL SCIP.SCIPlpiChgObj(
        lmo.lpi,
        Cint(lmo.ncols),
        lmo.colIdx,
        Vector{Cdouble}(direction)
    )

    # at least 1 ms, since 0 would mean no limit
    lpTimeLeft = min(DEF_SCIP_TIME_LIMIT, max(1e-3, lmo.deadline[] - time()))
    SCIP.@SCIP_CALL SCIP.SCIPlpiSetRealpar(lmo.lpi, SCIP.SCIP_LPPAR_LPTILIM, lpTimeLeft)

    # retcode checked by hand, so SCIP_LPERROR becomes a catchable error instead of a crash
    retcode = SCIP.SCIPlpiSolveDual(lmo.lpi)
    if retcode == SCIP.SCIP_LPERROR
        throw(LMOSolverError())
    elseif retcode != SCIP.SCIP_OKAY
        error("SCIP LPI solve yielded SCIP code $retcode")
    end

    if SCIP.SCIPlpiIsTimelimExc(lmo.lpi) == SCIP.TRUE
        throw(LMODeadlineExceeded())
    end

    simplexIter = Ref{Cint}(0)
    SCIP.@SCIP_CALL SCIP.SCIPlpiGetIterations(lmo.lpi, simplexIter)
    lmo.simplexIters[] += simplexIter[]

    if SCIP.SCIPlpiIsPrimalFeasible(lmo.lpi) == SCIP.TRUE
        solVector = zeros(SCIP.SCIP_Real, lmo.ncols)
        SCIP.@SCIP_CALL SCIP.SCIPlpiGetSol(
            lmo.lpi,
            C_NULL,
            solVector,
            C_NULL,
            C_NULL,
            C_NULL
        )
        return solVector
    else
        throw(LMOPrimalInfeasible())
    end
end
