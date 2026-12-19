# Fallback when xRound is not feasible:
# fix the integers to xRound and solve the LP for the continuous ones.
# The dive LP has no time argument, so limits/time is lowered to remainingTime and restored afterwards.
function diveSolve(
    scip::Ptr{SCIP.SCIP_},
    lpCols::Vector{Ptr{SCIP.SCIP_COL}},
    intIdx::Vector{Int},
    xRound::Vector{Float64},
    ncols::Int32,
    remainingTime::Float64
)::Tuple{Bool, Vector{Float64}}
    # temporarily save the current SCIP time limit
    prevTimeLimit = Ref{SCIP.SCIP_Real}(0.0)
    SCIP.@SCIP_CALL SCIP.SCIPgetRealParam(scip, "limits/time", prevTimeLimit)

    SCIP.@SCIP_CALL SCIP.SCIPstartDive(scip)
    try
        SCIP.@SCIP_CALL SCIP.SCIPsetRealParam(scip, "limits/time", SCIP.SCIPgetSolvingTime(scip) + max(1e-3, remainingTime))

        # Fix integer variables to their rounded values
        for i in intIdx
            var = SCIP.SCIPcolGetVar(lpCols[i])
            SCIP.@SCIP_CALL SCIP.SCIPchgVarLbDive(scip, var, xRound[i])
            SCIP.@SCIP_CALL SCIP.SCIPchgVarUbDive(scip, var, xRound[i])
        end

        lperror = Ref{SCIP.SCIP_Bool}(SCIP.FALSE)
        cutoff  = Ref{SCIP.SCIP_Bool}(SCIP.FALSE)

        SCIP.@SCIP_CALL SCIP.SCIPsolveDiveLP(scip, -1, lperror, cutoff)

        if lperror[] == SCIP.TRUE || cutoff[] == SCIP.TRUE
            return false, Float64[]
        end

        if SCIP.SCIPgetLPSolstat(scip) == SCIP.SCIP_LPSOLSTAT_OPTIMAL
            sol = [SCIP.SCIPcolGetPrimsol(lpCols[j]) for j in 1:ncols]
            return true, sol
        else
            return false, Float64[]
        end
    finally
        SCIP.@SCIP_CALL SCIP.SCIPendDive(scip)
        # restore the SCIP time limit
        SCIP.@SCIP_CALL SCIP.SCIPsetRealParam(scip, "limits/time", prevTimeLimit[])
    end
end

# Submit a solution to SCIP, returning true if accepted, false otherwise
function submitSolution(
    scip::Ptr{SCIP.SCIP_},
    heurPtr::Ptr{SCIP.SCIP_HEUR},
    lpCols::Vector{Ptr{SCIP.SCIP_COL}},
    sol::Vector{Float64},
    ncols::Int32
)
    solPtr = Ref{Ptr{SCIP.SCIP_SOL}}()
    SCIP.@SCIP_CALL SCIP.SCIPcreateSol(scip, solPtr, heurPtr)
    scipSol = solPtr[]

    for j in 1:ncols
        col = lpCols[j]
        var = SCIP.SCIPcolGetVar(col)
        SCIP.@SCIP_CALL SCIP.SCIPsetSolVal(scip, scipSol, var, sol[j])
    end

    stored = Ref{SCIP.SCIP_Bool}()
    SCIP.@SCIP_CALL SCIP.SCIPtrySol(scip, scipSol, SCIP.FALSE, SCIP.FALSE, SCIP.TRUE, SCIP.TRUE, SCIP.TRUE, stored)

    # SCIPtrySol stores a copy, so our solution is freed in both cases
    SCIP.@SCIP_CALL SCIP.SCIPfreeSol(scip, solPtr)
    return stored[] == SCIP.TRUE
end
