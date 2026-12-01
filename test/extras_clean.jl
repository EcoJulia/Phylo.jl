# SPDX-License-Identifier: BSD-2-Clause

# Run every `clean_*.jl` hygiene check: the formatter and the metadata
# crosswalk. Each rewrites the checkout and then requires it to be clean. To run
# them alone, go through `Pkg.test`, which provides the `test` target's Git,
# JuliaFormatter and ResearchSoftwareMetadata:
#
#     julia --project -e 'using Pkg; Pkg.test(test_args = ["extras_clean"])'

module ExtrasClean

using Test

# Run when named in `test_args`, as CI's metadata job does, and on any local
# run. A CI runner reaching this file in a full run skips it.
const ASKED_FOR = any(a -> occursin("extras_clean", a), ARGS)

if ASKED_FOR || !haskey(ENV, "RUNNER_OS")
    cleanbase = filter(str -> occursin(r"^clean_.*\.jl$", str),
                       readdir(@__DIR__))

    @testset for fn in cleanbase
        println("    * Verifying $fn ...")
        include(joinpath(@__DIR__, fn))
    end
else
    @info "Skipping the hygiene checks on a CI runner: the metadata job runs them."
end

end
