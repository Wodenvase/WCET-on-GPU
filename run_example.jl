using Pkg
Pkg.activate(@__DIR__)
# Install required packages by name to avoid UUID mismatches in Project.toml
Pkg.add(["Plots", "Distributions", "StatsBase"])

include("src/GPUWCET.jl")
using .GPUWCET

println("Running parameter sweep example...")

results = GPUWCET.sweep_and_plot(B_range=1:300, S_list=[1,2,4,8,16], L=100.0, alpha_list=[0.0,0.05,0.2], policy=:round_robin, outdir="outputs")

println("Done. Plots saved to outputs/ . Sample files:")
files = readdir("outputs")
for f in files[1:min(length(files), 10)]
	println(f)
end
