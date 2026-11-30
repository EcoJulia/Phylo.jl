# SPDX-License-Identifier: BSD-2-Clause

using Random
using Test
using Phylo
using Pkg

# Test arguments name test files to run instead of the whole suite, with or
# without the `.jl`:
#
#     julia --project -e 'using Pkg; Pkg.test(test_args = ["extras_clean"])'
requested = map(a -> endswith(a, ".jl") ? a : a * ".jl", ARGS)
for fn in requested
    isfile(fn) ||
        error("`$fn` was asked for in `test_args`, but is not a file in test/")
end

# Seed RNG to make tests reproducible
Random.seed!(1234)

if isempty(requested)
    # Identify files in test/ that are testing matching files in src/
    #  - src/Source.jl will be matched by test/test_Source.jl
    filebase = String[]
    for (root, dirs, files) in walkdir("../src")
        append!(filebase,
                map(file -> replace(file, r"(.*).jl" => s"\1"),
                    filter(file -> occursin(r".*\.jl", file), files)))
    end

    testbase = map(file -> replace(file, r"test_(.*).jl" => s"\1"),
                   filter(str -> occursin(r"^test_.*\.jl$", str), readdir()))

    # Identify tests with no matching file
    superfluous = filter(f -> f ∉ filebase, testbase)
    if length(superfluous) > 0
        println()
        @info "Potentially superfluous tests:"
        for f in superfluous
            println("    + $f.jl")
        end
        println()
    end

    # Identify files with no matching test
    notest = filter(f -> f ∉ testbase, filebase)
    if length(notest) > 0
        println()
        @info "Potentially missing tests:"
        for f in notest
            println("    - $f.jl")
        end
        println()
    end

    # Identify files in test/ that are testing matching files in ext/
    #  - ext/SourceExt.jl will be matched by test/ext_SourceExt.jl
    filebase = String[]
    for (root, dirs, files) in walkdir("../ext")
        append!(filebase,
                map(file -> replace(file, r"(.*).jl" => s"\1"),
                    filter(file -> occursin(r".*\.jl", file), files)))
    end

    extbase = map(file -> replace(file, r"ext_(.*).jl" => s"\1"),
                  filter(str -> occursin(r"^ext_.*\.jl$", str), readdir()))

    # Identify tests with no matching file
    superfluous = filter(f -> f ∉ filebase, extbase)
    if length(superfluous) > 0
        println()
        @info "Potentially superfluous extension tests:"
        for f in superfluous
            println("    + $f.jl")
        end
        println()
    end

    # Identify files with no matching test
    notest = filter(f -> f ∉ extbase, filebase)
    if length(notest) > 0
        println()
        @info "Potentially missing extension tests:"
        for f in notest
            println("    - $f.jl")
        end
        println()
    end

    @testset "Phylo.jl" begin
        @test isfile(Phylo.path("runtests.jl"))
        println()
        @info "Running tests for files:"
        for t in testbase
            println("    = $t.jl")
        end
        println()

        @info "Running tests..."
        @testset for t in testbase
            fn = "test_$t.jl"
            println("    * Testing $t.jl ...")
            include(fn)
        end

        println()
        @info "Running tests for extensions:"
        for t in extbase
            println("    = $t.jl")
        end
        println()

        @info "Running extension tests..."
        @testset for t in extbase
            fn = "ext_$t.jl"
            println("    * Testing $t.jl extension...")
            include(fn)
        end
    end

    # Identify files that are cross-validating results against other packages
    # test/pkg_Package.jl should validate results against the Package package

    pkgbase = map(file -> replace(file, r"pkg_(.*).jl$" => s"\1"),
                  filter(str -> occursin(r"^pkg_.*\.jl$", str),
                         readdir()))

    if length(pkgbase) > 0
        @info "Cross validation packages:"
        @testset begin
            for p in pkgbase
                println("    = $p")
            end
            println()

            @testset for p in pkgbase
                fn = "pkg_$p.jl"
                println("    * Validating $p.jl ...")
                include(fn)
            end
        end
    end

    # Identify files that check the package against what lies outside it, such
    # as the repository's hygiene and the code in the documentation. They are
    # reached only once the package tests pass: a failing testset throws.
    extrabase = filter(str -> occursin(r"^extras_.*\.jl$", str), readdir())

    if length(extrabase) > 0
        println()
        @info "Running extra checks:"
        for fn in extrabase
            println("    = $fn")
        end
        println()

        @testset "Extra checks" begin
            @testset for fn in extrabase
                println("    * Running $fn ...")
                include(fn)
            end
        end
    end
else
    @info "Running only the requested test files:"
    @testset "Requested" begin
        @testset for fn in requested
            println("    * Running $fn ...")
            include(fn)
        end
    end
end
