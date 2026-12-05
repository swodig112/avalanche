module optlib
using Optimization
using Optim
using OptimizationOptimJL
using Interpolations

include("avalib.jl")
av = Avalanche

BATCHSIZE = 1_000_000
REFR      = 1.01
REFN      = 1500
HISTSIZE  = 30

cached_sample_avalanche = av.make_cached_negbin_avalanche_sampler(BATCHSIZE, HISTSIZE, (x,y) -> (x,y))
ref_bin_centers, ref_pdf   = cached_sample_avalanche(REFN, REFR)

function convert_xy_with_τD(x, y, τ, D, N)
    return [x ./ N^D, y .* x.^τ]
end

function error_from_reference(x, N)
    # println(x)
    R, τ, D = x
    # R = x[1]
    # τ, D, N = N
    bin_centers, pdf = cached_sample_avalanche(N, R)
    x1, y1 = convert_xy_with_τD(ref_bin_centers, ref_pdf, τ, D, REFN)
    x2, y2 = convert_xy_with_τD(bin_centers, pdf, τ, D, N)
    
    x1log = log.(x1)
    y1log = log.(y1)
    x2log = log.(x2)
    y2log = log.(y2)

    itp1 = interpolate((x1log, ), y1log, Gridded(Linear()))
    itp2 = interpolate((x2log, ), y2log, Gridded(Linear()))
    rmin = max(x1log[1], x2log[1])
    rmax = min(x1log[end], x2log[end])
    
    err = [(itp1(x) - itp2(x))^2 for x in range(rmin, rmax, HISTSIZE)]
    return sum(err)
end

function callback(state, loss)
    println(
        "iter = $(state.iter), ",
        "error = $(loss), ",
        "x = $(state.u)"
    )
    return false
end

function error_for_R(r, p)
    τ, D, N = p
    return error_from_reference([r[1], τ, D], N)
end

function fit_Rs(Ns, τ, D;
                R0s = fill(1.05, length(Ns)),
                RLB = 1.0,
                RUB = 1.15,
                maxiters = 100)

    Rs = Float64[]
    errors = Float64[]
    optf = OptimizationFunction(error_for_R)

    for i=eachindex(Ns)
        prob = OptimizationProblem(
            optf,
            [R0s[i]],
            (τ, D, Ns[i]);
            lb = [RLB],
            ub = [RUB]
        )

        sol = solve(
            prob,
            Optim.SAMIN();
            maxiters = maxiters
        )

        R = sol.u[1]

        push!(Rs, R)
        push!(errors, error_from_reference([R, τ, D], Ns[i]))
    end

    return Rs, errors
end

function profiled_error(τD, p)
    Ns, R0s, inner_maxiters = p
    τ, D = τD

    _, errors = fit_Rs(
        Ns, τ, D;
        R0s = R0s,
        maxiters = inner_maxiters
    )

    return sum(errors)
end

function opt_tau_D(Ns;
                   R0s = fill(1.05, length(Ns)),
                   x0 = [1.5, 1.0],
                   lb = [0.0, 0.0],
                   ub = [2.0, 2.0],
                   maxiters = 100,
                   inner_maxiters = 100)
    p = (Ns, R0s, inner_maxiters)
    optf = OptimizationFunction(profiled_error)
    prob = OptimizationProblem(
        optf,
        x0,
        p;
        lb = lb,
        ub = ub
    )

    sol = solve(
        prob,
        Optim.SAMIN();
        maxiters = maxiters,
        callback = callback
    )

    τ, D = sol.u

    # Recalculate optimal R values
    Rs, errors = fit_Rs(
        Ns, τ, D;
        R0s = R0s,
        maxiters = inner_maxiters
    )

    return (
        solution = sol,
        τ = τ,
        D = D,
        Rs = Rs,
        individual_errors = errors,
        total_error = sum(errors)
    )
end

function opt()
    x0 = [1.05, 1.5, 1.0]
    optf = OptimizationFunction(error_from_reference)
    prob = OptimizationProblem(
        optf, x0, 200;
        lb = [1.0, 0.0, 0.0],
        ub = [1.15, 2.0, 2.0]
    )
    solve(
        prob,
        Optim.SAMIN();
        maxiters = 100,
        callback = callback
    )
end
end
