module GPUWCET

export Kernel, compute_time, memory_time, interference_conservative,
       interference_workconserving, wcet_analytical, simulate_kernel,
       sweep_and_plot

using StatsBase
using Distributions
using Plots

struct Kernel
    B::Int      # blocks
    T::Int      # threads per block (unused in simple timing)
    C::Float64  # worst-case compute time per thread/block
    M::Float64  # memory access cost multiplier (per-access)
end

# Analytical components
compute_time(k::Kernel, S::Int) = ceil(k.B / S) * k.C
memory_time(k::Kernel, L::Float64) = k.M * L

function interference_conservative(k::Kernel)
    # Fully pessimistic: every other block can delay by worst-case compute
    return max(0, (k.B - 1)) * k.C
end

function interference_workconserving(k::Kernel, alpha::Float64)
    # contention factor alpha in [0,1+]; models fraction of time lost due to contention
    return alpha * k.B * k.C
end

function wcet_analytical(k::Kernel, S::Int, L::Float64; model::Symbol = :conservative, alpha::Float64=0.1)
    tcomp = compute_time(k, S)
    tmem = memory_time(k, L)
    tint = model == :conservative ? interference_conservative(k) : interference_workconserving(k, alpha)
    return tcomp + tmem + tint
end

# Simple deterministic discrete-event simulator
function simulate_kernel(k::Kernel, S::Int; L::Float64=100.0, alpha::Float64=0.1, policy::Symbol=:round_robin, priority_fraction::Float64=0.2)
    # SM end times
    SM_end = zeros(Float64, S)
    B = k.B

    # generate simple priorities: 1 = high, 0 = low
    n_high = floor(Int, B * priority_fraction)
    priorities = vcat(ones(Int, n_high), zeros(Int, max(0, B - n_high)))

    if policy == :static
        # assign blocks in round-robin to SMs as a static mapping
        assignments = [Int[] for _=1:S]
        for b in 1:B
            push!(assignments[mod1(b,S)], b)
        end
        # simulate each SM processing its queue sequentially
        for s in 1:S
            t = 0.0
            for blk in assignments[s]
                concurrency = count(x->x > t, SM_end) + 1
                L_eff = L * (1 + alpha * (concurrency - 1))
                exec = k.C + k.M * L_eff
                t += exec
                SM_end[s] = t
            end
        end

    elseif policy == :round_robin
        # earliest-free dynamic: assign each block to earliest free SM
        for blk in 1:B
            idx = findmin(SM_end)[2]
            start = SM_end[idx]
            concurrency = count(x->x > start, SM_end) + 1
            L_eff = L * (1 + alpha * (concurrency - 1))
            exec = k.C + k.M * L_eff
            SM_end[idx] = start + exec
        end

    elseif policy == :priority_nonpreemptive
        # schedule all high-priority blocks first, then low-priority; each assigned to earliest free SM
        order = sortperm(priorities, rev=true)
        for blk in order
            idx = findmin(SM_end)[2]
            start = SM_end[idx]
            concurrency = count(x->x > start, SM_end) + 1
            L_eff = L * (1 + alpha * (concurrency - 1))
            exec = k.C + k.M * L_eff
            SM_end[idx] = start + exec
        end

    elseif policy == :priority_preemptive
        # Simple preemptive priority scheduler (zero-cost preemption).
        # Use an event-driven loop: at each event, assign highest-priority ready blocks to free SMs.
        # tasks as (id, priority)
        tasks = [(b, priorities[b]) for b in 1:B]

        current_time = 0.0
        # track which tasks are running on which SMs: (taskid, endtime)
        running = fill((0, 0.0), S)

        # while tasks remain
        while !isempty(tasks) || any(r->r[1] != 0, running)
            # assign ready tasks to free SMs according to priority
            free_idxs = findall(r -> r[1] == 0, running)
            if !isempty(free_idxs) && !isempty(tasks)
                # pick highest-priority tasks
                sort!(tasks, by = x->(-x[2], x[1]))
                for idx in free_idxs
                    if isempty(tasks)
                        break
                    end
                    t = popfirst!(tasks)
                    t_id = t[1]
                    # compute concurrency at start
                    concurrency = count(r -> r[1] != 0 && r[2] > current_time, running) + 1
                    L_eff = L * (1 + alpha * (concurrency - 1))
                    exec = k.C + k.M * L_eff
                    running[idx] = (t_id, current_time + exec)
                end
            end

            # find next completion time
            next_times = [r[2] for r in running if r[1] != 0]
            if isempty(next_times)
                # nothing is running but there are tasks -> advance time to 0 (shouldn't happen)
                current_time += 0.0
            else
                next_t = minimum(next_times)
                # advance time and free completed SMs
                current_time = next_t
                for sidx in 1:S
                    if running[sidx][1] != 0 && running[sidx][2] <= current_time + 1e-12
                        # task completed
                        running[sidx] = (0, 0.0)
                    end
                end
            end
        end

        # final completion time is the latest end in running (we advanced current_time)
        return current_time

    else
        error("Unknown policy: $policy")
    end

    return maximum(SM_end)
end

function sweep_and_plot(;B_range=1:200, S_list=[1,2,4,8], L=100.0, alpha_list=[0.0,0.1,0.5], policy=:round_robin, outdir="outputs", logscale::Bool=false, palette=[:blue, :orange, :green])
    mkpath(outdir)

    results = Dict()
    for alpha in alpha_list
        data = []
        for S in S_list
            obs = Float64[]
            an_cons = Float64[]
            an_wc = Float64[]
            for B in B_range
                k = Kernel(B, 1, 1.0, 0.01)
                push!(obs, simulate_kernel(k, S; L=L, alpha=alpha, policy=policy))
                push!(an_cons, wcet_analytical(k, S, L; model=:conservative, alpha=alpha))
                push!(an_wc, wcet_analytical(k, S, L; model=:workconserving, alpha=alpha))
            end
            push!(data, (S=S, observed=obs, analytical_cons=an_cons, analytical_wc=an_wc))
        end
        results[alpha] = data
    end

    # Plot example: for each alpha and S
    for (alpha, data) in results
        for entry in data
            S = entry.S
            # nice plotting styles
            colors = palette
            p = plot(B_range, entry.observed;
                     label = "Observed (S=$S)", lw=2.5, color=colors[1])
            plot!(p, B_range, entry.analytical_cons; label = "Analytical (conservative)", lw=2, ls=:dash, color=colors[2])
            plot!(p, B_range, entry.analytical_wc; label = "Analytical (work-conserving)", lw=2, ls=:dot, color=colors[3])
            xlabel!(p, "Blocks (B)")
            ylabel!(p, "Execution time (arbitrary units)")
            title!(p, "WCET vs Observed — α=$(alpha) — S=$(S)")
            plot!(p, legend = :topright, grid = true)
            if logscale
                plot!(p, yscale = :log10)
            end
            savefig(p, joinpath(outdir, "wcet_alpha_$(alpha)_S_$(S).png"))

            # pessimism (conservative)
            pess_cons = (entry.analytical_cons .- entry.observed) ./ entry.observed
            p2 = plot(B_range, pess_cons;
                      label = "Pessimism (conservative)", lw=2.5, color=colors[2])
            xlabel!(p2, "Blocks (B)")
            ylabel!(p2, "Pessimism = (T_WCET - T_obs) / T_obs")
            title!(p2, "Pessimism vs B — α=$(alpha) — S=$(S)")
            plot!(p2, legend = :topright, grid = true)
            if logscale
                plot!(p2, yscale = :log10)
            end
            savefig(p2, joinpath(outdir, "pess_alpha_$(alpha)_S_$(S).png"))
        end
    end

    return results
end

end # module
