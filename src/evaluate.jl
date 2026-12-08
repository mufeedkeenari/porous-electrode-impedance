using DelimitedFiles

include("PorousImpedance.jl")
using .PorousImpedance

length(ARGS) == 2 || error("usage: julia evaluate.jl frequency_grid.tsv SHELLS")
grid = readdlm(ARGS[1], '\t', Float64)
size(grid, 2) == 2 || error("grid requires concentration and angular frequency columns")
shells = parse(Int, ARGS[2])
result = Matrix{Float64}(undef, size(grid, 1), 2)
for concentration in unique(grid[:, 1])
    rows = findall(==(concentration), grid[:, 1])
    z = impedance(grid[rows, 2], concentration; shells)
    result[rows, 1] = real.(z)
    result[rows, 2] = -imag.(z)
end
writedlm(stdout, result, '\t')
