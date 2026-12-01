# SPDX-License-Identifier: BSD-2-Clause

# Run the code that the docs build runs in `docs/src`, so that a page cannot go
# on showing code that no longer works:
#
#     julia --project -e 'using Pkg; Pkg.test(test_args = ["extras_docs"])'
#
# Documenter is not in the `test` target, so the blocks are extracted and run
# here directly. They may load only packages that the `test` target provides.
# Their results are not displayed as the docs build displays them, so a plot
# that fails only when it is drawn fails only in the docs build.

module ExtrasDocs

using Test
using Logging
using Phylo

# The fences whose code Documenter runs. `jldoctest` blocks are left to
# Documenter, which also compares their output.
const EXECUTED = ("@example", "@setup", "@repl")

# The executable code of one page, grouped as Documenter groups it: blocks that
# share a name share a module and run in order, and each unnamed block has a
# module of its own. Return `name => code` pairs in order of first appearance.
function _sandboxes(path::AbstractString)
    order = String[]
    code = Dict{String, Vector{String}}()
    anonymous = 0
    infence = false
    key = ""
    buffer = String[]
    for line in eachline(path)
        if infence
            if startswith(line, "```")
                infence = false
                push!(code[key], join(buffer, "\n"))
                empty!(buffer)
            else
                push!(buffer, line)
            end
        elseif startswith(line, "```")
            spec = split(strip(chopprefix(line, "```")), limit = 2)
            isempty(spec) && continue
            first(spec) in EXECUTED || continue
            name = length(spec) == 2 ? strip(spec[2]) : ""
            if isempty(name)
                anonymous += 1
                name = "anonymous-$anonymous"
            end
            key = name
            haskey(code, key) || (push!(order, key); code[key] = String[])
            infence = true
        end
    end
    infence && error("unterminated code fence in $path")
    return [name => join(code[name], "\n") for name in order]
end

# Run one group's code in a bare module, so that the page must load what it
# uses, and in a directory of its own, since pages write files.
function _runblock(label::AbstractString, source::AbstractString)
    sandbox = Module(Symbol("Docs_", replace(label, r"\W" => "_")))
    return mktempdir() do dir
        cd(dir) do
            return include_string(sandbox, source, label)
        end
    end
end

# Run when named in `test_args`, and on any local run. A CI runner reaching this
# file in a full run skips it, since the docs build runs the same blocks.
const ASKED_FOR = any(a -> occursin("extras_docs", a), ARGS)

if ASKED_FOR || !haskey(ENV, "RUNNER_OS")
    # GR's null workstation, so that a plot drawn with no display succeeds
    get!(ENV, "GKSwstype", "100")

    @testset "Documentation code" begin
        docsdir = pkgdir(Phylo, "docs", "src")
        pages = [relpath(joinpath(root, file), docsdir)
                 for (root, dirs, files) in walkdir(docsdir)
                 for file in files if endswith(file, ".md")]
        total = 0
        for page in pages
            sandboxes = _sandboxes(joinpath(docsdir, page))
            isempty(sandboxes) && continue
            total += length(sandboxes)
            println("    * $page - $(length(sandboxes)) block group(s) ...")
            @testset "$page" begin
                for (name, source) in sandboxes
                    label = "$page [$name]"
                    @test_logs min_level = Logging.Warn _runblock(label, source)
                end
            end
        end
        # A run that found no code to execute has checked nothing
        @test total > 0
    end
else
    @info "Skipping the documentation code on a CI runner: the docs build runs it."
end

end
