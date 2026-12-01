# SPDX-License-Identifier: BSD-2-Clause

module TestRand

using Phylo
using DataFrames
using Random
using Unitful

using Test

@testset "Nonultrametric()" begin
    # Create a 10 tip tree
    nu = Nonultrametric(10)
    @test eltype(nu) == Phylo.ReTD{OneRoot, PolytomousBranching, Float64}
    @test validate!(rand(nu))
    @test Set(getleafnames(rand(nu))) == Set(getleafnames(rand(nu)))
    # Create a tree with named tips
    species = ["Dog", "Cat", "Human"]
    t = rand(Nonultrametric(species))
    @test ntrees(t) == 1
    @test validate!(t)
    @test Set(getleafnames(t)) == Set(species)
    for n1 in getnodes(t)
        @test all(n1 ∈ getsiblings(t, n2) for n2 in getsiblings(t, n1))
    end
    for n1 in getnodenames(t)
        @test all(n1 ∈ getsiblings(t, n2) for n2 in getsiblings(t, n1))
    end

    t2 = rand(Nonultrametric{BinaryTree{OneRoot, DataFrame, Vector{Float64}}}(species))
    @test length(getnodedata(t2, species[1])) == 0
    t3 = rand(Nonultrametric{BinaryTree{OneRoot, DataFrame, Vector{String}}}(species))
    map(nodenameiter(t3)) do name
        return setnodedata!(t3, name, nodehistory(t3, name))
    end
    for name in nodenameiter(t3)
        @test all(getnodedata(t3, name) .== nodehistory(t3, name))
    end
    d = rand(BrownianTrait(t, "trait", σ² = 1.0))
    @test d ≢ t
    @test species ⊆ collect(keys(d))
    @test eltype(values(d)) ≡ typeof(1.0)
    t4 = rand!(BrownianTrait(t, "trait64", σ² = 1.0), t)
    @test t4 ≡ t
    @test typeof(getnodedata(t4, species[1])["trait64"]) ≡ typeof(1.0)
    t5 = rand!(BrownianTrait(t, "trait32", 0.0f0, σ² = 1.0f0), t)
    @test typeof(getnodedata(t5, species[1])["trait32"]) ≡ typeof(1.0f0)
    @test t5 ≡ t

    @test !renamenode!(t, species[1], species[2])
    @test all(renamenode!.(Ref(t), species, "new " .* species))
    @test Set(getleafnames(t)) == Set("new " .* species)
end

@testset "Ultrametric()" begin
    # Create a 10 tip tree
    u = Ultrametric(10)
    @test validate!(rand(u))
    @test Set(getleafnames(rand(u))) == Set(getleafnames(rand(u)))
    tree = rand(u)
    @test ntrees(tree) == 1
    heights = map(x -> getheight(tree, x), getleafnames(tree))
    @test all(h -> h ≈ heights[1], heights)
    species = ["Dog", "Cat", "Human"]
    t = rand(Ultrametric(species))
    @test validate!(t)
    @test Set(getleafnames(t)) == Set(species)

    numnodes = 50
    ul = Ultrametric{BinaryTree{OneRoot, DataFrame, Vector{Float64}}}(numnodes)
    u2 = rand(ul)
    @test eltype(ul) == BinaryTree{OneRoot, DataFrame, Vector{Float64}}
    @test length(nodefilter(isinternal, u2)) == numnodes - 2

    d = rand(BrownianTrait(t, "trait", σ² = 1.0))
    @test species ⊆ collect(keys(d))
    @test eltype(values(d)) ≡ typeof(1.0)
    t4 = rand!(BrownianTrait(t, "trait64", σ² = 1.0), t)
    @test t4 ≡ t
    @test typeof(getnodedata(t4, species[1])["trait64"]) ≡ typeof(1.0)
    t5 = rand!(BrownianTrait(t, "trait32", 0.0f0, σ² = 1.0f0), t)
    @test typeof(getnodedata(t5, species[1])["trait32"]) ≡ typeof(1.0f0)
    @test t5 ≡ t
end

@testset "TestSets" begin
    @test ntrees(rand(Ultrametric(10), 10)) == 10
    @test length(rand(Ultrametric(10), 10)) == 10
    names = ["One", "Two", "Three"]
    ts = rand(Nonultrametric(names), 20)
    @test length(ts) == 20
    @test ntrees(ts) == 20
    @test length(getleafnames(ts)) == length(names)
    @test length(getnodenames(first(gettrees(ts)))) .== length(names) * 2 - 1
end

@testset "Heights with units" begin
    # The same draws give the same tree, in the height's own unit
    for S in (Ultrametric, Nonultrametric), u in (u"yr", u"Myr")
        plain = rand(Xoshiro(7), S(20, 10.0))
        tree = rand(Xoshiro(7), S(20, 10.0u))
        heights = nodeheights(tree)
        @test eltype(heights) == typeof(1.0u)
        @test ustrip.(u, collect(heights)) ≈ collect(nodeheights(plain))
    end
    tree = rand(Ultrametric(20, 10.0u"Myr"))
    @test all(h -> h ≈ 10.0u"Myr", heightstoroot(tree))
end

@testset "Brownian traits with units" begin
    # The same trees, without units and in millions of years
    plain = rand(Xoshiro(7), Ultrametric(20, 10.0))
    myr = rand(Xoshiro(7), Ultrametric(20, 10.0u"Myr"))
    expected = rand(Xoshiro(2), BrownianTrait(plain, "t", 1.0, σ² = 0.01))
    # The same draws give the same trait in mm, on either tree
    for (tree, σ²) in ((plain, 0.01u"mm^2"), (myr, 0.01u"mm^2/Myr"))
        bm = BrownianTrait(tree, "t", 1.0u"mm", σ² = σ²)
        trait = rand(Xoshiro(2), bm)
        @test all(value -> unit(value) == u"mm", values(trait))
        @test all(name -> ustrip(u"mm", trait[name]) ≈ expected[name],
                  keys(expected))
        # rand! writes the same values into the node data
        rand!(Xoshiro(2), bm, tree)
        @test all(name -> getnodedata(tree, name, "t") == trait[name],
                  keys(trait))
    end
end
end
