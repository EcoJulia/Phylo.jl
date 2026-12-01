# SPDX-License-Identifier: BSD-2-Clause

module TestPlots
using Test

using Phylo
using Plots
using Random
using Unitful

@testset "Plots" begin
    tree = open(parsenewick, Phylo.path("hummingbirds.tree"))
    @test length(plot(tree).subplots) == 1
    trait = map_depthfirst((val, node) -> val + randn(), 0.0, tree, Float64)
    @test plot(sort!(tree), treetype = :fan, line_z = trait,
               linecolor = :RdYlBu, linewidth = 5, showtips = false).n == 1
    @test plot(tree, markersize = 10, markercolor = :steelblue,
               markerstrokecolor = :white,
               series_annotations = text.(1:nnodes(tree), 5, :center, :center,
                                          :white),
               tipfont = (4,)).init

    @enum TemperatureTrait lowTempPref midTempPref highTempPref
    tempsampler = SymmetricDiscreteTrait(tree, TemperatureTrait, 0.4,
                                         "Temperature")
    rand!(tempsampler, tree)

    ## and plot it
    @test plot(tree, showtips = true,
               marker_group = "Temperature",
               legend = :topleft, msc = :white, treetype = :fan,
               c = [:red :blue :green]).init
end

@testset "Plots with units" begin
    # The same draws, without units and in millions of years
    plain = rand(Xoshiro(7), Ultrametric(20, 10.0))
    myr = rand(Xoshiro(7), Ultrametric(20, 10.0u"Myr"))
    seriesdata(p) = [(s[:x], s[:y]) for s in p.series_list]
    texts(p) = [(a[1], a[2], a[3].str) for a in p[1][:annotations]]
    barlabels(p) = [a[3].str
                    for a in p[1][:annotations]
                    if !startswith(a[3].str, "tip")]
    for treetype in (:dendrogram, :fan)
        # Without a scale bar, the tree in Myr draws as the plain tree does:
        # the same lines, and the same tip labels in the same places
        nobar = plot(myr, treetype = treetype, scalebar = false)
        @test isequal(seriesdata(nobar),
                      seriesdata(plot(plain, treetype = treetype)))
        @test texts(nobar) == texts(plot(plain, treetype = treetype))
        # A tree with units has a scale bar by default, labelled with its unit
        @test barlabels(plot(myr, treetype = treetype)) == ["2 Myr"]
        @test plot(myr, treetype = treetype).n == 2
        @test barlabels(plot(plain, treetype = treetype)) == String[]
        @test barlabels(plot(plain, treetype = treetype, scalebar = true)) ==
              ["2"]
    end
    # Colours from values with units, given directly or as node data
    sizes = collect(1:nnodes(myr)) .* 1.0u"mm"
    @test plot(myr, line_z = sizes).n == 2
    for (k, node) in enumerate(getnodenames(myr))
        setnodedata!(myr, node, "size", sizes[k])
    end
    @test plot(myr, line_z = "size").n == 2
end

end
