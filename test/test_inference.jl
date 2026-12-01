# SPDX-License-Identifier: BSD-2-Clause

module TestInference

# Environment variable to avoid boring R package builds
mustCrossvalidate = haskey(ENV, "JULIA_MUST_CROSSVALIDATE") &&
                    ENV["JULIA_MUST_CROSSVALIDATE"] == "1"

# Only run R on unix or when R is installed because JULIA_MUST_CROSSVALIDATE is set to 1
global skipR = !(mustCrossvalidate || Sys.isunix())
try
    skipR && error("Not on unix...")
    using RCall
    global skipR = false
catch
    global skipR = true
end

# With no R found, RCall's first load fails but a second succeeds, so ask RCall
# where R is
skipR = skipR || isempty(RCall.Rhome)
if skipR
    mustCrossvalidate && error("R not installed, JULIA_MUST_CROSSVALIDATE set")
    @warn "R not installed, skipping R cross-validation."
end

!skipR && include("run_inference.jl")

end
