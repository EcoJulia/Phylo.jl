# SPDX-License-Identifier: BSD-2-Clause

module TestMetrics

using Phylo
using DataFrames: DataFrame
using DimensionalData: DimensionalData, At, dims, lookup
using Random: Xoshiro
using Unitful
using Test

@testset "Metrics" begin
    trees = open(parsenexus, Phylo.path("H1N1.trees"))
    tree1, tree2 = trees["TREE1"], trees["TREE2"]
    species = ["H1N1_A_PUERTORICO_8_1934", "H1N1_A_BRAZIL_11_1978"]
    mrca1 = mrca(tree1, species)

    # MRCA should be the root
    @test mrca1 == getnodename(tree1, getroot(tree1))
    nodes = getnodenames(tree1)
    desc1 = getdescendants(tree1, mrca1)

    # MRCA + descendants is whole tree
    @test all(sort(nodes) .== sort(desc1 ∪ [mrca1]))
    leaves = getleafnames(tree1)
    leaves1 = sort(leaves ∩ desc1)

    # All leaves are in descendants
    @test length(leaves1) == length(leaves)

    # All leaves are the same in both trees
    mrca2 = mrca(tree2, reverse(species))
    leaves2 = sort(leaves ∩ getdescendants(tree2, mrca2))
    @test all(leaves1 .== leaves2)

    # MRCA for Sendai strains has 8 descendants, including Fukuoka
    desendais = getdescendants(tree1,
                               mrca(tree1,
                                    filter(x -> occursin("SENDAI", x),
                                           leaves)))
    @test length(desendais) == 8
    @test length(filter(x -> occursin("FUKUOKA", x), desendais)) == 1
end

# Distances summed along the route between each pair of leaves, which is how
# distances() computes them for trees without the fast path
function routedistances(tree)
    leaves = getleaves(tree)
    return [distance(tree, li, lj) for li in leaves, lj in leaves]
end

@testset "distances and vcv" begin
    trees = open(parsenexus, Phylo.path("H1N1.trees"))
    polytomy = "((A:1.0,B:2.0,C:0.5)X:1.0,(D:1.0,E:1.5)Y:2.0)R;"
    binary = "((A:1.0,B:2.0)X:1.0,((D:1.0,E:1.5)Y:2.0,F:0.25)Z:0.5)R;"
    singlechild = parsenewick("(((A:1.0,B:2.0):0.4)K:0.6,(C:1.0,D:1.5):2.0)R;")
    # The other families of rooted tree, parsed and drawn
    BT = BinaryTree{OneRoot, DataFrame, Vector{Float64}}
    families = (parsenewick(polytomy, Phylo.LTD{OneRoot, Float64}),
                parsenewick(polytomy,
                            PolytomousTree{OneRoot, DataFrame,
                                           Dict{String, Any}}),
                parsenewick(binary, BinaryRootedTree),
                parsenewick(binary,
                            BinaryTree{OneRoot, DataFrame, Dict{String, Any}}),
                rand(Ultrametric{BT}(30)), rand(Nonultrametric{BT}(30)))
    for tree in (trees["TREE1"], rand(Nonultrametric(60)), rand(Ultrametric(60)),
        parsenewick(polytomy), singlechild, families...)
        names = getnodename.(tree, getleaves(tree))
        d = distances(tree)
        V = vcv(tree)
        # Same values as summing each route, along both dimensions by leaf name
        @test d ≈ routedistances(tree)
        for A in (d, V)
            @test DimensionalData.name(dims(A)) == (:from_leaf, :to_leaf)
            @test collect(lookup(A, :from_leaf)) == names
            @test collect(lookup(A, :to_leaf)) == names
        end
        @test all(iszero, [d[i, i] for i in eachindex(names)])
        # The diagonal of vcv is the leaf heights, and distances follow from it
        h = [V[i, i] for i in eachindex(names)]
        leafheights = heightstoroot(tree)
        @test DimensionalData.name(dims(leafheights)) == (:node,)
        @test h ≈ [leafheights[At(name)] for name in names]
        @test d ≈ h .+ h' .- 2 .* V
        # Both matrices are exactly symmetric
        @test parent(d) == parent(d)'
        @test parent(V) == parent(V)'
        # Off the diagonal, vcv is the height of the most recent common ancestor
        heights = nodeheights(tree)
        @test collect(lookup(heights, :node)) ==
              getnodename.(tree, traversal(tree, preorder))
        # Each filter keeps the leaves or the internal nodes, in the same order
        allnodes = collect(lookup(heights, :node))
        for (leaves, kept) in ((true, nodeheights(tree, onlyleaves = true)),
                               (false, nodeheights(tree, noleaves = true)))
            keep = [isleaf(tree, node) == leaves for node in allnodes]
            @test collect(lookup(kept, :node)) == allnodes[keep]
            @test parent(kept) == parent(heights)[keep]
        end
        for _ in 1:20
            i, j = rand(eachindex(names)), rand(eachindex(names))
            i == j && continue
            @test V[i, j] ≈ heights[At(mrca(tree, [names[i], names[j]]))]
        end
    end

    # Without branch lengths distances() still sums routes, and vcv() refuses
    nolengths = RootedTree(["A", "B", "C"])
    n = createnode!(nolengths)
    createbranch!(nolengths, n, "A")
    createbranch!(nolengths, n, "B")
    r = createnode!(nolengths)
    createbranch!(nolengths, r, n)
    createbranch!(nolengths, r, "C")
    @test isequal(collect(distances(nolengths)), routedistances(nolengths))
    @test_throws ArgumentError vcv(nolengths)

    # Summing routes, as for a tree with many roots, still gives an exactly
    # symmetric matrix
    newick = sprint(write, rand(Xoshiro(3), Nonultrametric(50)))
    for manyroots in (parsenewick(newick, ManyRootTree),
                      parsenewick(newick, Phylo.LTD{ManyRoots, Float64}))
        routes = parent(distances(manyroots))
        @test routes == routes'
        @test routes ≈ routedistances(manyroots)
    end
end

# The same tree, with every branch length multiplied by `u`
function scaledtree(T, u)
    tree = T(["A", "B", "C", "D"])
    x = createnode!(tree)
    y = createnode!(tree)
    r = createnode!(tree)
    createbranch!(tree, x, "A", 1.0u)
    createbranch!(tree, x, "B", 2.0u)
    createbranch!(tree, y, "C", 0.5u)
    createbranch!(tree, y, "D", 1.5u)
    createbranch!(tree, r, x, 1.0u)
    createbranch!(tree, r, y, 2.0u)
    return tree
end

@testset "Branch lengths with units" begin
    families = (L -> Phylo.ReTD{OneRoot, PolytomousBranching, L},
                L -> Phylo.LTD{OneRoot, L})
    for family in families, u in (u"yr", u"Myr")
        plain = scaledtree(family(Float64), 1)
        tree = scaledtree(family(typeof(1.0u)), u)
        # Each result keeps the tree's own unit, and matches the plain tree
        for f in (distances, vcv, nodeheights, heightstoroot)
            @test eltype(f(tree)) == typeof(1.0u)
            @test ustrip.(u, collect(f(tree))) == collect(f(plain))
        end
        @test distance(tree, "A", "D") === 5.5u
        @test distance(tree, "A", "A") === 0.0u
        @test heighttoroot(tree, "D") === 3.5u
        @test getheight(tree, "D") === 3.5u
    end
end

end
